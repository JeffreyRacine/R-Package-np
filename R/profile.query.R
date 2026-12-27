# Keys are compared within one validated evaluation frame. Never change
# the training observations, deletion identities or their multiplicities.
.np_profile_query <- function(n, continuous, ..., eligible) {
  if (!eligible || continuous < 1L || n < 4L ||
      !.np_profile_enabled()) return(NULL)
  columns <- do.call(c, lapply(list(...), unclass))
  if (!length(columns) || as.double(n)*length(columns)>1048576 ||
      (continuous < length(columns) &&
       !npStrictLogicalOption("np.categorical.compress",TRUE))) return(NULL)
  part <- .np_exact_profiles(columns, n %/% 2L)
  if (is.list(part)) part
}

.np_profile_gather <- function(x, map) {
  if (is.null(x) || !length(x)) return(x)
  k <- map$id
  if (!is.null(dim(x))) {
    stopifnot(NROW(x)==map$G)
    if (length(dim(x)) == 3L) return(x[k,,,drop=FALSE])
    stopifnot(length(dim(x)) == 2L)
    return(x[k,,drop=FALSE])
  }
  stopifnot(length(x)%%map$G == 0L)
  if (length(x)==map$G) x[k] else
    as.vector(matrix(x,map$G)[k,,drop=FALSE])
}

.np_profile_hat <- function(H, map) {
  stopifnot(is.matrix(H),nrow(H)==map$G)
  value <- H[map$id,,drop=FALSE]
  for (name in c("ridge.used",".np.empty.rows",".np.empty.base.rows")) {
    v <- attr(H,name,exact=TRUE)
    if (!is.null(v)) attr(value,name) <- .np_profile_gather(v,map)
  }
  value
}

.np_profile_report <- function(x, map, n, role = "Evaluation") {
  if (is.null(map)) return(x)
  .np_profile_store(x, .np_profile_stat(role, n, map$G, TRUE))
}

# Keep every donor and its original index. Only external repeated targets
# are exchangeable for NN radii. A conditional key includes the response.
.np_profile_query_type <- function(type, training) {
  identical(type, "fixed") ||
    (!training && type %in% c("generalized_nn", "adaptive_nn"))
}

.np_profile_density <- function(result, map, conditional, density) {
  if (is.null(map)) return(result)
  fields <- if (conditional) c("condens","conderr","congrad","congerr") else c("dens","derr")
  for (name in fields) {
    x <- result[[name]]
    if (length(x)) result[[name]] <- .np_profile_gather(x,map)
  }
  for (name in c(".np.empty.rows",".np.empty.base.rows")) {
    x <- attr(result,name,exact=TRUE)
    if (length(x)) attr(result,name) <- .np_profile_gather(x,map)
  }
  # The raw likelihood includes every evaluation row, even duplicates.
  if (density && !is.na(result[["log_likelihood"]]))
    result[["log_likelihood"]] <- .Call("C_np_profile_likelihood",result[[if (conditional) "condens" else "dens", exact = TRUE]],PACKAGE="npRmpi")
  result
}

.np_profile_sums <- function(out, map, ntrain, block.size, operators) {
  restore <- function(value, width, blocks) {
    stopifnot(width > 0L, blocks > 0L, length(value) == width*map$G*blocks)
    dim(value) <- c(width,map$G,blocks)
    as.vector(value[,map$id,,drop=FALSE])
  }
  # C_np_kernelsum and C_np_kernelsum_power12 have different carriers.
  for (field in c("ksum", "ksum.power2", "kernel.weights", "p.ksum", "p.kernel.weights")) {
    value <- out[[field, exact = TRUE]]
    if (!length(value)) next
    width <- if (field %in% c("kernel.weights", "p.kernel.weights")) ntrain else block.size
    blocks <- if (field %in% c("p.ksum", "p.kernel.weights")) operators else 1L
    out[[field]] <- restore(value, width, blocks)
  }
  out
}

.np_profile_quantiles <- function(values, map, gradients) {
  take <- function(x) {
    if (is.null(x)) return(NULL)
    out <- .np_profile_gather(x, map)
    for (key in c("npqreg.clamp",".np.empty.rows",".np.empty.base.rows")) {
      field <- attr(x,key,exact=TRUE)
      if (!is.null(field)) attr(out,key) <- .np_profile_gather(field, map)
    }
    out
  }
  for (name in c("yq","yqerr",if (gradients) c("yqgrad","yqgerr")))
    if (!is.null(values[[name]])) values[[name]] <- take(values[[name]])
  values
}

# Keep ordinary columns and factor identities. A classed numeric variable
# can define its own representation. Use the coordinate already supplied
# to the kernel. Arguments stay lazy until grouping is requested.
.np_fit_columns <- function(frame, coordinates) {
  columns <- unclass(frame)
  for (j in seq_along(columns)) {
    x <- columns[[j]]
    if (is.object(x) && !is.factor(x))
      columns[[j]] <- coordinates[, j]
  }
  columns
}

# With a NULL limit only a completed all-distinct scan returns "limit".
.np_fit_partition <- function(columns, fit, role) {
  part <- .np_exact_profiles(columns, NULL)
  if (is.list(part) || identical(part, "limit")) return(part)
  n <- if (length(columns)) length(columns[[1L]]) else 0L
  stop(sprintf(paste0("%s: np.profile.compress=TRUE cannot partition %d %s rows (%s). ",
                      "Check the numeric and factor coordinates or set ",
                      "np.profile.compress=FALSE to request full evaluation."),
               fit, n, role, part), call. = FALSE)
}

# A fixed kernel value depends only on the coordinates, not the weight
# or multiplicity of the observation. Keep the existing sum in case order.
.np_ordered_fit <- function(bws, opt, conditional = FALSE) {
  if (opt$int_do_tree != DO_TREE_NO || opt$BANDWIDTH_den_extern != BW_FIXED)
    return(FALSE)
  if (conditional) {
    opt$num_xcon > 0L && opt$num_ycon > 0L &&
      !(opt$num_xuno || opt$num_xord || opt$num_yuno || opt$num_yord) &&
      identical(bws$cxkertype, "gaussian") && bws$cxkerorder == 2L &&
      identical(bws$cykertype, "gaussian") && bws$cykerorder == 2L &&
      identical(bws$cxkerbound, "none") && identical(bws$cykerbound, "none")
  } else {
    opt$num_con > 0L && !(opt$num_uno || opt$num_ord) &&
      identical(bws$ckertype, "gaussian") && bws$ckerorder == 2L &&
      identical(bws$ckerbound, "none")
  }
}

.np_marginal_rows <- function(bws, opt, training, evaluation, original) {
  if (!.np_ordered_fit(bws, opt) || !.np_profile_enabled())
    return(list(query = original))
  fit <- if (opt$densOrDist == NP_DO_DENS) "npudens" else "npudist"
  donors <- .np_fit_partition(training, fit, "donor")
  query <- if (opt$no.e) donors else .np_fit_partition(evaluation, fit, "evaluation")
  list(query = if (is.list(query)) query,
       donor = if (is.list(donors)) donors$id)
}

.np_conditional_rows <- function(bws, opt, engine, x, y, ex, ey, original) {
  if (engine != REGTYPE_LP0 || opt$gradients ||
      !.np_ordered_fit(bws, opt, conditional = TRUE) || !.np_profile_enabled())
    return(list(query = original))
  fit <- if (opt$densOrDist == NP_DO_DENS) "npcdens" else "npcdist"
  # Joint repeats imply X repeats. For a separate evaluation frame the
  # target partition is independent of both training partitions.
  den <- .np_fit_partition(x, fit, "explanatory donor")
  if (is.list(den)) {
    joint <- .np_fit_partition(c(x, y), fit, "joint donor")
    donor <- list(den$id, if (is.list(joint)) joint$id)
  } else {
    donor <- joint <- NULL
  }
  query <- if (opt$no.exy) joint else .np_fit_partition(c(ex, ey), fit, "evaluation")
  list(query = if (is.list(query)) query, donor = donor)
}

.np_fit_options <- function(opt, rows, attribute) {
  options <- as.integer(opt)
  donor <- rows[["donor", exact = TRUE]]
  if (!is.null(donor)) attr(options, attribute) <- donor
  options
}
