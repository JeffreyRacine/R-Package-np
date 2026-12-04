# The maximum kth-nearest distance occurs at an endpoint or at a
# midpoint where the window of k nearest distinct sites changes.
.np_bias_site_radius <- function(x, k) {
  x <- sort(unique(x))
  n <- length(x)
  if (n < k) stop("paired pilot has too few distinct sites", call.=FALSE)
  max(x[k]-x[1L], x[n]-x[n-k+1L], if (n > k) max(diff(x,lag=k))/2 else 0)
}

.np_bias_paired_setup <- function(state, target, law, band, calibration) {
  main <- state$settings$main
  p <- main[["degree"]]
  if (!identical(target, "d1") || state$d != 1L || length(state$factor.cols) ||
      !identical(main[["regtype"]], "lp") || length(p) != 1L || !p %in% 2:5 ||
      !isTRUE(main[["bernstein.basis"]]) || !identical(main$type, "fixed") ||
      !identical(main$kernel, "gaussian") || main$order != 2L ||
      !identical(state$bws[["ckerbound"]], "none") || !identical(main$basis, "glp") ||
      .np_bias_derivative_order(state, 1L) != 1L ||
      !law %in% c("gaussian", "mammen") || !identical(calibration, "absolute") ||
      !band %in% c("pointwise", "simultaneous", "bonferroni", "all"))
    return(NULL)
  p <- as.integer(p)
  h <- unname(main$bandwidth)
  if (!is.null(state$adaptation))
    return(list(reason="active adaptation"))
  # Restore physical units before comparing spacing with fitted bandwidths.
  q <- max(3L, p+1L)
  if (length(unique(state$x[[1L]])) <= q)
    return(list(reason="too few distinct sites for the finer pilot"))
  radius <- unname(state$scale) * .np_bias_site_radius(state$x[[1L]], q+1L)
  fine <- max(h, radius/2)
  if (fine >= unname(state$settings$bandwidth$p1))
    return(list(reason="spacing-adjusted bandwidth reaches the broad pilot",
                bandwidth=fine, radius=radius))
  if (is.null(state$local.inference) || !is.finite(h) || h <= 0)
    stop("paired slope inference requires the captured local variance and a positive finite bandwidth", call.=FALSE)
  b <- unname(fine/state$scale)
  list(relative=1.2, b=b, diagnostic=unname(h/state$scale), bandwidth=fine, radius=radius,
       degree=q, pilot.bws=.np_bias_regbw(state$bws, state$xcon, b, q, state$bernstein))
}

# Stack the three local moments with the ordinary final-pilot product.
# This reuses its actual training rows without building a square smoother.
.np_bias_paired_moments <- function(spec, grid) {
  u <- outer(grid[[1L]], spec$xcon[[1L]], "-") / spec$paired$diagnostic
  K <- exp(-0.5*u^2)
  # Pivot the polynomial factors before subtracting the pilot projection.
  # A dominant donor otherwise makes all three residuals nearly parallel.
  # These scaled Newton polynomials span the same quadratic moment space.
  normalize <- function(A) {
    size <- apply(abs(A), 1L, max)
    if (any(!is.finite(size)) || any(size <= 0))
      stop("paired slope residual moments are rank deficient", call.=FALSE)
    A / size
  }
  next.row <- function(A) {
    pivot <- max.col(abs(A), ties.method="first")
    normalize(A * (u - u[cbind(seq_len(nrow(u)), pivot)]))
  }
  first <- normalize(K)
  second <- next.row(first)
  rbind(first, second, next.row(second))
}

.np_bias_paired_energy <- function(spec, Z) {
  root <- sqrt(spec$variance)
  if (any(!is.finite(root)) || any(root <= 0))
    stop("paired slope diagnostic requires positive observation scales", call.=FALSE)
  # Each row annihilates constants. Center before applying the projection.
  y <- (spec$y - mean(spec$y))/root
  m <- nrow(Z) %/% 3L
  vapply(seq_len(m), function(i) {
    rows <- i + (0:2)*m
    q <- qr(t(Z[rows,,drop=FALSE])*root, tol=1e-9)
    if (q$rank != 3L)
      stop("paired slope residual moments are rank deficient", call.=FALSE)
    sum(crossprod(qr.Q(q), y)^2)
  }, numeric(1))
}

# The maximum protects both complete maps under the same draws. On the
# joint event the triangle inequality protects every convex mixture, even
# one chosen from Y. This does not eliminate residual smoothing bias.
.np_bias_paired_tile <- function(state, value) {
  J <- value$paired.rows
  s <- sqrt(drop((J^2) %*% state$variance))
  if (any(!is.finite(s)) || any(s <= 0) || any(value$se <= 0))
    stop("paired slope maps require positive finite scales", call.=FALSE)
  # Fixed diagnostic reference, independent of the requested band level.
  # This shrinkage score is not a post-selection chi-square test.
  cutoff <- stats::qchisq(.95, 3L)
  excess <- pmax(0, value$energy-cutoff)
  cost <- pmax(1, (s/value$se)^2)
  w <- excess/(excess + cutoff*cost)
  if (any(!is.finite(w)))
    stop("nonfinite paired slope weight", call.=FALSE)
  fine <- drop(J %*% state$y)
  # Restrict the new correction to the segment from A to H=(A+J)/2.
  # Studentize H directly so the common observations contribute their
  # covariance. The radius protects both endpoints of this shorter segment.
  w <- pmin(w, 0.5)
  H <- (value$W+J)/2
  sh <- sqrt(drop((H^2) %*% state$variance))
  if (any(!is.finite(sh)) || any(sh <= 0))
    stop("paired slope midpoint requires positive finite scales", call.=FALSE)
  scale <- (1-2*w)*value$se + 2*w*state$paired$relative*sh
  return(list(center=(1-w)*value$center + w*fine, scale=scale,
              W=rbind(value$W,H), se=c(value$se,sh),
              detail=data.frame(weight=w, energy=value$energy, broad=value$center,
                                fine=fine, broad.se=value$se, fine.se=s, midpoint.se=sh)))
}
