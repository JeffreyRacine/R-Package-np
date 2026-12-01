# Training profiles share their kernel weights. Deletion still removes one
# occurrence, including when its profile has other donors at zero bandwidth.
.np_pljoint_cat_profiles <- function(z, compress) {
  if (!compress)
    return(list(id = seq_len(nrow(z)), codes = .np_cat_profile_code_matrix(z)))
  keys <- .np_cat_profile_keys(as.data.frame(lapply(z, as.integer)))
  first <- !duplicated(keys)
  list(id = match(keys, keys[first]), codes = .np_cat_profile_code_matrix(z[first, , drop = FALSE]))
}

.np_pljoint_cat_cache <- function(z, rhs, need.deleted = TRUE) {
  compress <- npUseCategoricalCompress(0L, ncol(z))
  train <- .np_pljoint_cat_profiles(z, compress)
  id <- train$id
  counts <- tabulate(id, nrow(train$codes))
  sums <- if (compress) .np_cat_profile_rowsum(rhs, id, length(counts)) else rhs
  # A prefix plus a suffix avoids subtracting a dominant observation from
  # its own group total. Skip singleton groups, whose deleted sum is zero.
  if (need.deleted) {
    within <- matrix(0, nrow(rhs), ncol(rhs))
    repeated <- which(counts[id] > 1L)
    for (idx in split(repeated, id[repeated])) {
      left <- idx[-length(idx)]
      right <- idx[-1L]
      for (j in seq_len(ncol(rhs))) {
        within[right, j] <- cumsum(rhs[left, j])
        within[left, j] <- within[left, j] + rev(cumsum(rev(rhs[right, j])))
      }
    }
  }
  function(b, folds = NULL, ez = NULL) {
    deleted <- !is.null(folds)
    query <- if (is.null(ez)) train else .np_pljoint_cat_profiles(ez, compress)
    ids <- if (deleted) id[folds] else query$id
    groups <- unique(ids)
    index <- match(ids, groups)
    den <- self <- numeric(length(groups))
    numerator <- matrix(0, length(groups), ncol(rhs))
    # Bound the pairwise workspace even when every observation is distinct.
    blocks <- .np_pljoint_blocks(length(groups), max(1L, floor(2^18 / length(counts))))
    for (block in blocks) {
      g <- groups[block]
      # The absolute donor-mass cutoff uses normalized kernel units.
      w <- .np_regression_cat_profile_kernel_matrix(
        query$codes[g, , drop = FALSE], train$codes, z, b, normalize.unordered = TRUE, external = !is.null(ez))
      if (deleted) {
        diagonal <- cbind(seq_along(g), g)
        self[block] <- w[diagonal]
        w[diagonal] <- 0
      }
      # Store donors contiguously. Each target then uses the same donor
      # reduction regardless of heartbeat partitions or MPI ownership.
      w <- t(w)
      mass <- colSums(w * counts)
      if (deleted) mass <- mass + self[block] * (counts[g] - 1L)
      den[block] <- mass
      mass[!is.finite(mass) | mass <= .Machine$double.xmin] <- NA_real_
      w <- sweep(w, 2L, mass, "/")
      for (j in seq_len(ncol(sums)))
        numerator[block, j] <- colSums(w * sums[, j])
      if (deleted) self[block] <- ifelse(counts[g] > 1L, self[block] / mass, 0)
    }
    empty <- !is.finite(den) | den <= .Machine$double.xmin
    if (deleted && any(empty)) .np_pljoint_invalid("zero effective mass in a deleted row")
    out <- numerator[index, , drop = FALSE]
    if (deleted) {
      out <- out + self[index] * within[folds, , drop = FALSE]
      attr(out, "ridge.used") <- numeric(length(folds))
    } else if (any(empty)) attr(out, ".np.empty.rows") <- empty[index]
    out
  }
}
