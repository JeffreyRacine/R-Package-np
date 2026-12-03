# Conditional linear maps for the joint fit. Stream both smoother matrices.
.np_pljoint_blocks <- function(n, width) {
  if (!n) return(list())
  split(seq_len(n), (seq_len(n) - 1L) %/% width)
}

.np_pljoint_weight_rows <- function(b, z, rows, ez = NULL, training = FALSE) {
  n <- nrow(z)
  if (b$ncon == 0L) {
    at <- if (is.null(ez)) z[rows, , drop = FALSE] else
      adjustLevels(ez[rows, , drop = FALSE], b$xdati, allowNewCells = TRUE)
    w <- .np_regression_cat_profile_kernel_matrix(
      .np_cat_profile_code_matrix(at), .np_cat_profile_code_matrix(z), z, b,
      normalize.unordered = TRUE, external = !is.null(ez))
    if (is.null(ez)) w[cbind(seq_along(rows), rows)] <- 0
    mass <- rowSums(w)
    empty <- !is.finite(mass) | mass <= .Machine$double.xmin
    if (is.null(ez) && any(empty)) .np_pljoint_invalid("zero effective mass in a deleted row")
    mass[empty] <- NA_real_
    return(w / mass)
  }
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

.np_pljoint_coef_map <- function(object, width, design = NULL, q = NULL) {
  d <- object$bws$training
  sm <- object$bws$smoother
  n <- nrow(d$x)
  # A and its QR must match the actual occurrence-deleted profile.
  if (is.null(q)) {
    if (is.null(design)) {
      x <- scale(toMatrix(d$x), center = TRUE, scale = FALSE)
      design <- x - .np_pljoint_apply(sm, d$z, x, folds = seq_len(n))
    }
    q <- qr(design, tol = .Machine$double.eps)
  }
  inverse <- matrix(0, ncol(d$x), n)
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

# A recorded search used the current training responses until an explicit refit.
.np_pljoint_tuning_provenance <- function(bws) {
  if (!is.null(bws$search) || isTRUE(bws$tuning.same.sample))
    stop("joint inference requires tuning independent of the inference responses; refit on an independent sample", call. = FALSE)
  list(status = if (is.null(bws$selection.search)) "supplied tuning" else "explicit refit",
       assumption = "The caller assumes that tuning is independent of the inference responses.")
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
  robust <- identical(error.variance, "HC3")
  if (!robust && !is.null(error.variance) && (!is.numeric(error.variance) || !is.null(dim(error.variance)) ||
      !length(error.variance) %in% c(1L, n) || any(!is.finite(error.variance)) || any(error.variance < 0)))
    stop("error.variance must be finite and nonnegative, one value or one per complete training row")
  map <- .np_pljoint_coef_map(object, width, design)
  scale <- if (is.null(error.variance)) .np_pljoint_scale(object, map)
  variance <- if (robust) .np_pljoint_hc3_training(object, map, width)$residual^2 else
    if (is.null(scale)) rep_len(error.variance, n)
  covariance <- if (is.null(scale)) tcrossprod(sweep(map, 2L, sqrt(variance), "*")) else
    tcrossprod(map) * scale$variance
  list(map = map, variance = variance, scale = scale, covariance = covariance,
       df = if (is.null(scale)) Inf else scale$df, block.size = width,
       tuning.provenance = provenance,
       target = "fixed-design, fixed-tuning linear response target",
       variance.method = if (robust) "HC3 residual sandwich" else if (is.null(scale)) "supplied variances" else "common variance, Gaussian error contrasts")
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

# Bound the scale from below by a contrast independent of the displayed family.
# D has orthonormal disjoint-pair rows; the existing basis removes D[X,Z,B'].
.np_pljoint_family_scale <- function(h, scale, rows = which(!duplicated(h))) {
  norms <- vapply(seq_len(nrow(h)), function(i) norm(h[i, , drop = FALSE], "F"), 0.0)
  # At fixed z, changes in x lie in the slope space already removed.
  rows <- rows[norms[rows] > 0]
  # Each remaining row can consume one independent contrast, including
  # directions too weak to subtract accurately. This design-only bound is
  # independent of the response and of the numerical projection rank.
  df <- scale$df - length(rows)
  if (df < 2L)
    return(list(.np.plot.joint.unavailable = "the displayed grid leaves fewer than two certified independent variance contrast degrees of freedom"))
  residual <- scale$residual
  conservative <- FALSE
  if (length(rows)) {
    a <- t((h[rows, scale$left, drop = FALSE] - h[rows, scale$right, drop = FALSE]) / sqrt(2))
    a <- sweep(a - scale$basis %*% crossprod(scale$basis, a), 2L, norms[rows], "/")
    decomposition <- La.svd(a, nv = 0L)
    # Directions below the roundoff scale of the contrast Gram matrix are
    # only partially removed. A continuous weight avoids jumping between
    # two residual norms when the design changes by a rounding error.
    energy <- decomposition$d^2
    resolution <- max(dim(a)) * .Machine$double.eps * max(1, energy[1L])
    weight <- pmin(1, energy / resolution)
    basis <- decomposition$u
    residual <- residual - basis %*% (weight * crossprod(basis, residual))
    conservative <- any(weight < 1)
  }
  # Keeping unresolved directions in the numerator can only increase its
  # norm relative to projection off the entire family. The df bound above
  # still pays for those directions.
  list(.np.plot.family.se = norms * sqrt(sum(residual^2) / df), .np.plot.family.df = df,
       .np.plot.family.scale = if (conservative) "conservative residual contrast scale" else
         "orthogonal residual contrast scale")
}

# Retain one grid-by-observation factor only when the entire requested
# finite-grid calibration fits the same budget as the ordinary PL plot.
.np_pljoint_plot_factor <- function(object, ex, ez) {
  info <- object$inference
  d <- object$bws$training
  n <- nrow(d$x)
  m <- nrow(ez)
  budget <- 64 * 1024^2
  estimated <- !is.null(info$scale)
  # Account for the retained factor and work arrays for the thin SVD of D H'.
  bytes.per.cell <- if (estimated) 96 else 16
  available <- budget - bytes.per.cell * as.double(m) * n
  width <- min(info$block.size, floor(available / (64 * as.double(n))))
  if (width < 1L) {
    marginal <- .np_pljoint_eval_uncertainty(object, info, ex, ez)
    return(list(merr = marginal$se, df = marginal$df,
                .np.plot.joint.unavailable = "joint influence exceeds the plot memory budget"))
  }
  factor <- matrix(NA_real_, m, n)
  se <- rep(NA_real_, m)
  df <- rep(if (estimated) NA_real_ else Inf, m)
  sd <- if (!estimated) sqrt(info$variance)
  complete <- which(complete.cases(ex, ez))
  for (at in .np_pljoint_blocks(length(complete), width)) {
    rows <- complete[at]
    operation <- list(kind = "hat.matrix", count = length(rows), columns = n,
                      index = rows, x = d$x, ex = ex, ez = ez, training = FALSE)
    sm <- object$bws$smoother
    h <- .np_pljoint_run(d$z, t(info$map), function(parts) parts(sm),
      nn = !identical(sm$type, "fixed"), operation = operation)
    if (estimated) {
      factor[rows, ] <- h
      supported <- which(is.finite(h[, 1L]))
      if (length(supported)) {
        marginal <- .np_pljoint_row_uncertainty(h[supported, , drop = FALSE], info)
        se[rows[supported]] <- marginal$se
        df[rows[supported]] <- marginal$df
      }
    } else {
      weighted <- sweep(h, 2L, sd, "*")
      factor[rows, ] <- weighted
      se[rows] <- sqrt(rowSums(weighted * weighted))
    }
  }
  result <- list(merr = se, df = df, .np.plot.influence = factor)
  if (estimated && all(is.finite(se)))
    result <- c(result, .np_pljoint_family_scale(factor, info$scale, which(!duplicated(ez))))
  result
}
