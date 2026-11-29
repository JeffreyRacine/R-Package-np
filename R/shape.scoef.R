# Differentiate the selected coefficient p(z)' theta(z), with M(z) theta(z)
# equal to D' K(z) y. D is the fitted training tensor design and stays fixed.
.np_shape_scoef_slope <- function(object, s, x, y = NULL) {
  z <- if (is.null(s$z)) s$x else s$z
  e <- .np_shape_frame(x, names(z))
  state <- .np_shape_scoef_projection(object, s, e, if (is.null(y)) s$y else y)
  if (state$global)
    stop("coefficient slopes are unavailable for the global large-bandwidth approximation", call. = FALSE)
  bad <- which(seq_along(x) %in% state$invalid | !is.finite(state$ridge) | state$ridge != 0)
  if (length(bad))
    stop(sprintf("coefficient slope requires an unregularized full-rank local fit at z = %.16g",
                 x[bad[1L]]), call. = FALSE)

  spec <- .npscoef_canonical_spec(source = object$bws, zdat = z, where = "shape.constrain")
  dbasis <- W.lp(xdat = state$z.train, exdat = state$z.eval, degree = spec$degree.engine,
                 basis = spec$basis.engine, bernstein.basis = spec$bernstein.basis.engine,
                 gradient.vec = 1L)
  D <- state$design
  q <- ncol(state$basis.eval)
  selected <- state$index * q + seq_len(q)
  h <- as.double(.np_physical_bandwidth(state$bws))
  train <- as.double(state$z.train[, 1L])
  K <- .npscoef_npksum(bws = state$bws, txdat = state$z.train, exdat = state$z.eval,
    bandwidth.divide = TRUE, return.kernel.weights = TRUE,
    .np.internal.bandwidth.divide.weights = TRUE)$kw
  out <- if (is.null(y)) matrix(0, length(x), nrow(D)) else numeric(length(x))
  local.error <- function(at) stop(sprintf(
    "coefficient slope requires a numerically full-rank local fit at z = %.16g", at),
    call. = FALSE)
  for (i in seq_along(x)) {
    M <- state$tww[, , i]
    # Equilibrate the moment system to allow for different regressor units.
    scale <- sqrt(diag(M))
    if (any(!is.finite(scale) | scale <= 0)) local.error(x[i])
    A <- M / outer(scale, scale)
    reciprocal.condition <- rcond(A)
    if (!is.finite(reciprocal.condition) || reciprocal.condition <= .Machine$double.eps * ncol(D)) local.error(x[i])
    X <- sweep(D, 2L, scale, "/")
    k <- K[, i]
    # A common score offset cancels in an unregularized least-squares fit.
    dk <- numeric(length(k))
    keep <- k != 0
    dk[keep] <- k[keep] * ((train[keep] - train[which.max(k)]) / h) / h
    p <- dp <- numeric(ncol(D))
    p[selected] <- state$basis.eval[i, ] / scale[selected]
    dp[selected] <- dbasis[i, ] / scale[selected]
    if (is.null(y)) {
      v <- solve(A, p)
      Xv <- drop(X %*% v)
      dv <- solve(A, dp - crossprod(X, dk * Xv))
      out[i, ] <- dk * Xv + k * drop(X %*% dv)
    } else {
      theta <- solve(A, crossprod(X, k * y))
      residual <- y - drop(X %*% theta)
      dtheta <- solve(A, crossprod(X, dk * residual))
      out[i] <- sum(dp * theta) + sum(p * dtheta)
    }
  }
  out
}
