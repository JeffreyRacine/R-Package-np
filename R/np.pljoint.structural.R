# Structural reference after eliminating an unrestricted mean for every
# occupied categorical cell. Selection of joint tuning does not enter this QR.
.np_pljoint_cell_reference <- function(object, error.variance) {
  .np_shape_guard(object)
  d <- object$bws$training
  if (!all(vapply(d$z, is.factor, logical(1L))))
    stop("structural intervals require categorical smoothing variables", call. = FALSE)
  if (missing(error.variance)) {
    info <- object[["inference", exact = TRUE]]
    if (identical(info$variance.method, "HC3 residual sandwich"))
      stop("structural intervals require a common Gaussian variance or known Gaussian variances", call. = FALSE)
    error.variance <- info$variance
  }
  groups <- .np_pljoint_cat_profiles(d$z, TRUE)
  id <- groups$id
  count <- tabulate(id)
  raw <- cbind(toMatrix(d$x), d$y)
  centered <- scale(raw, scale = FALSE)
  origin <- attr(centered, "scaled:center")
  cell <- .np_cat_profile_rowsum(centered, id, length(count)) / count
  within <- centered - cell[id, , drop = FALSE]
  p <- ncol(d$x)
  cols <- seq_len(p)
  q <- .np_pljoint_identified_qr(within[, cols, drop = FALSE],
    .np_pljoint_col_norms(centered[, cols, drop = FALSE]),
    .Machine$double.eps * .np_pljoint_col_norms(raw[, cols, drop = FALSE]))$qr
  y <- within[, p+1L]
  slope <- qr.coef(q, y)
  df <- Inf
  cross <- NULL
  cov <- matrix(0, p, p)
  if (is.null(error.variance) || length(error.variance) == 1L) {
    if (is.null(error.variance)) {
      df <- length(y) - length(count) - p
      if (df <= 0L) stop("structural intervals require residual degrees of freedom", call. = FALSE)
      variance <- sum(qr.resid(q, y)^2) / df
    } else {
      if (!is.numeric(error.variance) || !is.null(dim(error.variance)) ||
          !is.finite(error.variance) || error.variance < 0) stop("invalid known error.variance")
      variance <- error.variance
    }
    cov[q$pivot, q$pivot] <- chol2inv(qr.R(q)) * variance
    cell.var <- variance / count
  } else {
    if (!is.numeric(error.variance) || !is.null(dim(error.variance)) ||
        length(error.variance) != length(y) || any(!is.finite(error.variance)) || any(error.variance < 0))
      stop("supply one known nonnegative variance per complete training row", call. = FALSE)
    a <- matrix(0, p, length(y))
    a[q$pivot, ] <- backsolve(qr.R(q), t(qr.Q(q)))
    cov <- tcrossprod(sweep(a, 2L, sqrt(error.variance), "*"))
    cross <- .np_cat_profile_rowsum(t(a) * error.variance, id, length(count)) / count
    cell.var <- drop(.np_cat_profile_rowsum(error.variance, id, length(count))) / count^2
  }
  list(slope = slope, cov = cov, df = df, mean = cell[, p+1L] + origin[p+1L],
       x = sweep(cell[, cols, drop = FALSE], 2L, origin[cols], "+"), cross = cross,
       cell.var = cell.var, cells = d$z[!duplicated(id), , drop = FALSE])
}

.np_pljoint_cell_curve <- function(reference, object, at, type) {
  d <- object$bws$training
  # Match level labels before forming keys, including renumbered ordered
  # factors. An unseen cell has no saturated reference on this design.
  codes <- function(z) as.data.frame(Map(function(col, training)
    match(as.character(col), levels(training)), z, d$z))
  id <- match(.np_cat_profile_keys(codes(at$z)), .np_cat_profile_keys(codes(reference$cells)))
  ex <- if (type == "g") matrix(0, nrow(at$z), length(reference$slope)) else
    toMatrix(adjustLevels(at$x, untangle(d$x), allowNewCells = TRUE))
  delta <- ex - reference$x[id, , drop = FALSE]
  mean <- reference$mean[id] + drop(delta %*% reference$slope)
  variance <- reference$cell.var[id] + rowSums((delta %*% reference$cov) * delta)
  if (!is.null(reference$cross))
    variance <- variance + 2 * rowSums(delta * reference$cross[id, , drop = FALSE])
  list(mean = mean, se = sqrt(pmax(variance, 0)), df = reference$df)
}

# The centred interval contains the saturated-model reference interval for
# every possible joint estimate, including a response-selected estimate.
.np_pljoint_cell_interval <- function(value, center, se, df, level, family = FALSE) {
  .np_pljoint_level(level)
  half <- abs(value - center) + .np_pljoint_halfwidth(center, se, df, 1-level, family)
  cbind(lower = value - half, upper = value + half)
}
