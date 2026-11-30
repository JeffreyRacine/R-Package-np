# Conditional linear maps for the joint fit. Stream both smoother matrices.
.np_pljoint_blocks <- function(n, width) {
  if (!n) return(list())
  split(seq_len(n), (seq_len(n) - 1L) %/% width)
}

.np_pljoint_weight_rows <- function(b, z, rows, ez = NULL, training = FALSE) {
  n <- nrow(z)
  call <- function(y, hat, at, index = NULL) {
    .npreghat_exact_lp_apply_from_regression_core(bws = b, txdat = z, exdat = at,
      y = y, basis = b$basis.engine, degree = b$degree.engine,
      bernstein.basis = b$bernstein.basis.engine, return.hat = hat,
      leave.one.out = is.null(ez), fold.rows = if (is.null(ez)) rows,
      joint.prediction = !is.null(ez), query.rows = index,
      allow.empty.rows = !is.null(ez))
  }
  at <- if (!is.null(ez)) ez[rows, , drop = FALSE]
  index <- if (training) rows
  weights <- call(matrix(0, n, 1L), TRUE, at, index)
  if (is.null(weights)) .np_pljoint_invalid("zero effective mass in a deleted row")
  # Only the fixed original-coordinate ridge fallback needs basis probes.
  # Its response solve is already batched by the native moment owner.
  fallback <- which(is.nan(weights[, 1L]))
  if (length(fallback)) {
    for (cols in .np_pljoint_blocks(n, 32L)) {
      basis <- matrix(0, n, length(cols))
      basis[cbind(cols, seq_along(cols))] <- 1
      weights[fallback, cols] <- call(basis, FALSE, at[fallback, , drop = FALSE],
                                      if (training) index[fallback])
    }
  }
  weights
}

.np_pljoint_transpose_block <- function(sm, z, inverse, folds, width) {
  result <- matrix(0, nrow(inverse), ncol(inverse))
  for (index in .np_pljoint_blocks(length(folds), width)) {
    rows <- folds[index]
    weights <- .np_pljoint_weight_rows(sm, z, rows)
    result <- result + inverse[, rows, drop = FALSE] %*% weights
  }
  result
}

.np_pljoint_coef_map <- function(object, width, design = NULL) {
  d <- object$bws$training
  sm <- object$bws$smoother
  x <- scale(toMatrix(d$x), center = TRUE, scale = FALSE)
  n <- nrow(x)
  # A and its QR must match the actual occurrence-deleted profile.
  a <- if (is.null(design)) x - .np_pljoint_apply(sm, d$z, x, folds = seq_len(n)) else design
  q <- qr(a, tol = .Machine$double.eps)
  inverse <- matrix(0, ncol(x), n)
  inverse[q$pivot, ] <- backsolve(qr.R(q), t(qr.Q(q)))
  op <- list(kind = "transpose", count = n, width = width)
  correction <- .np_pljoint_run(d$z, t(inverse), function(rows) rows(sm),
                                nn = !identical(sm$type, "fixed"), operation = op)
  map <- inverse - correction
  map <- sweep(map, 1L, rowMeans(map), "-")
  rownames(map) <- names(d$x)
  map
}

.np_pljoint_mean_rows <- function(object, map, ex, ez, rows, training, component = "mean") {
  d <- object$bws$training
  t <- .np_pljoint_weight_rows(object$bws$smoother, d$z, rows, ez, training)
  x <- scale(toMatrix(d$x), center = TRUE, scale = FALSE)
  xe <- if (component == "g") matrix(0, length(rows), ncol(x)) else
    toMatrix(adjustLevels(ex[rows, , drop = FALSE], untangle(d$x)))
  xe <- sweep(xe, 2L, attr(x, "scaled:center"), "-")
  # Prediction restores the response origin even after an anchored local ridge.
  sweep(t, 1L, (1 - rowSums(t)) / ncol(t), "+") + (xe - t %*% x) %*% map
}

# Orthogonal response differences give a Gaussian scale independent of each
# target. A nonzero nuisance contrast makes the resulting interval conservative.
.np_pljoint_scale <- function(object, map) {
  d <- object$bws$training
  z <- d$z
  category <- vapply(z, is.factor, TRUE)
  ord <- do.call(order, unname(as.list(z[c(which(category), which(!category))])))
  m <- length(ord) %/% 2L
  j <- 2L * seq_len(m)
  left <- ord[j - 1L]
  right <- ord[j]
  contrast <- function(a) (a[left, , drop = FALSE] - a[right, , drop = FALSE]) / sqrt(2)
  design <- cbind(toMatrix(d$x), as.matrix(z[!category]), t(map))
  a <- contrast(design)
  # Normalize before rank detection so changing units does not remove a slope.
  size <- .np_pljoint_col_norms(a)
  a <- a[, size > 0, drop = FALSE]
  q <- if (ncol(a)) qr(sweep(a, 2L, size[size > 0], "/"),
                        tol = max(dim(a)) * .Machine$double.eps)
  rank <- if (is.null(q)) 0L else q$rank
  df <- m - rank
  if (df < 2L) stop("joint inference requires at least two residual contrast degrees of freedom")
  basis <- if (rank) qr.Q(q)[, seq_len(rank), drop = FALSE] else matrix(0, m, 0L)
  dy <- (d$y[left] - d$y[right]) / sqrt(2)
  residual <- as.vector(dy - basis %*% crossprod(basis, dy))
  list(left = left, right = right, basis = basis, residual = residual,
       df = df, variance = sum(residual^2) / df)
}

# Compare complete selection and inference observations exactly. Candidate
# rows are first restricted by response, so disjoint responses need no sort.
.np_pljoint_shared_rows <- function(selection, data) {
  left <- which(selection$y %in% data$y)
  if (!length(left)) return(0L)
  right <- which(data$y %in% selection$y[left])
  columns <- function(d) c(list(d$y), unname(as.list(d$x)), unname(as.list(d$z)))
  keys <- Map(function(x, y) {
    if (is.factor(x)) c(as.character(x[left]), as.character(y[right]))
    else c(x[left], y[right])
  }, columns(selection), columns(data))
  ord <- do.call(order, c(keys, list(method = "radix")))
  origin <- ord <= length(left)
  last <- length(ord)
  equal <- rep(TRUE, last - 1L)
  for (key in keys)
    equal <- equal & key[ord[-last]] == key[ord[-1L]]
  group <- cumsum(c(TRUE, !equal))
  sum(group[!origin] %in% group[origin])
}

.np_pljoint_tuning_provenance <- function(bws) {
  if (!is.null(bws$search))
    stop("joint inference requires tuning independent of the inference responses", call. = FALSE)
  if (is.null(bws$selection.search))
    return(list(status = "supplied tuning", shared.rows = NA_integer_))
  sample <- bws$selection.sample
  if (is.null(sample))
    stop("joint inference on this older refit requires the original selected bandwidth and an independent inference sample", call. = FALSE)
  shared <- .np_pljoint_shared_rows(sample, bws$training)
  if (shared > 0L || identical(sample$y, bws$training$y))
    stop(sprintf("joint inference requires independent responses; %d complete inference row(s) also occur in the selection sample", shared), call. = FALSE)
  list(status = "selection on separate rows; independence required", shared.rows = shared)
}

.np_pljoint_uncertainty <- function(object, error.variance = NULL, block.size = NULL, design = NULL) {
  b <- object$bws
  provenance <- .np_pljoint_tuning_provenance(b)
  if (isTRUE(object$diagnostics$saturated) ||
      object$diagnostics$rank.without.ridge < length(object$coef) ||
      object$diagnostics$identification.ratio <= sqrt(.Machine$double.eps))
    stop("joint inference requires identified slopes and residual information", call. = FALSE)
  n <- nrow(b$training$z)
  width <- if (is.null(block.size)) max(1L, min(128L, floor(2^20 / n))) else block.size
  if (!is.null(error.variance) && (!is.numeric(error.variance) || !is.null(dim(error.variance)) ||
      !length(error.variance) %in% c(1L, n) || any(!is.finite(error.variance)) || any(error.variance < 0)))
    stop("error.variance must be finite and nonnegative, one value or one per complete training row")
  map <- .np_pljoint_coef_map(object, width, design)
  scale <- if (is.null(error.variance)) .np_pljoint_scale(object, map)
  variance <- if (is.null(scale)) rep_len(error.variance, n)
  covariance <- if (is.null(scale)) tcrossprod(sweep(map, 2L, sqrt(variance), "*")) else
    tcrossprod(map) * scale$variance
  list(map = map, variance = variance, scale = scale, covariance = covariance,
       df = if (is.null(scale)) Inf else scale$df, block.size = width,
       tuning.provenance = provenance,
       target = "fixed-design, fixed-tuning linear response target",
       variance.method = if (is.null(scale)) "supplied variances" else "common variance, Gaussian error contrasts")
}

.np_pljoint_row_uncertainty <- function(h, inference) {
  scale <- inference$scale
  if (is.null(scale))
    return(list(se = sqrt(drop((h*h) %*% inference$variance)), df = rep(Inf, nrow(h))))
  norms <- sqrt(rowSums(h*h))
  # Orthogonalize each target direction separately, keeping a row-sized tile.
  a <- t((h[, scale$left, drop = FALSE] - h[, scale$right, drop = FALSE]) / sqrt(2))
  a <- a - scale$basis %*% crossprod(scale$basis, a)
  length.a <- .np_pljoint_col_norms(a)
  active <- which(length.a > max(nrow(a), ncol(scale$basis)) * .Machine$double.eps * norms)
  df <- rep(scale$df, nrow(h))
  var <- rep(scale$variance, nrow(h))
  if (length(active)) {
    u <- sweep(a[, active, drop = FALSE], 2L, length.a[active], "/")
    centered <- scale$residual - sweep(u, 2L, drop(crossprod(u, scale$residual)), "*")
    df[active] <- df[active] - 1L
    var[active] <- colSums(centered^2) / df[active]
  }
  list(se = norms * sqrt(var), df = df)
}

.np_pljoint_uncertainty_block <- function(object, inference, ex, ez, rows, training, component = "mean") {
  se <- df <- rep(NA_real_, length(rows))
  for (idx in .np_pljoint_blocks(length(rows), inference$block.size)) {
    at <- rows[idx]
    h <- .np_pljoint_mean_rows(object, inference$map, ex, ez, at, training, component)
    supported <- which(is.finite(h[,1L]))
    if (length(supported)) {
      values <- .np_pljoint_row_uncertainty(h[supported, , drop = FALSE], inference)
      se[idx[supported]] <- values$se
      df[idx[supported]] <- values$df
    }
  }
  cbind(se = se, df = df)
}

.np_pljoint_eval_uncertainty <- function(object, inference, ex, ez, training = FALSE, component = "mean") {
  ex <- toFrame(ex)
  ez <- toFrame(ez)
  rows <- which(complete.cases(ex, ez))
  se <- df <- rep(NA_real_, nrow(ex))
  if (length(rows)) {
    b <- object$bws
    # A stored fit can also predict locally after its original pool has closed.
    if (.npRmpi_has_active_slave_pool()) {
      op <- list(kind = "uncertainty", count = length(rows), index = rows,
                 training = training, component = component, x = b$training$x,
                 ex = if (!training) ex, ez = if (!training) ez,
                 info = inference)
      values <- .np_pljoint_run(b$training$z, NULL, function(parts) parts(b$smoother),
                                nn = !identical(b$smoother$type, "fixed"), operation = op)
    } else {
      values <- .np_pljoint_uncertainty_block(object, inference, ex, ez, rows, training, component)
    }
    se[rows] <- values[, 1L]
    df[rows] <- values[, 2L]
  }
  list(se = se, df = df)
}
