# Two-pass projection of a leave-one-out response pilot. Each donor uses the
# same jitter for both bandwidths, and the random-X term is retained.
.np_conditional_smooth_leaf <- function(task, plan) {
  at <- seq.int(task$start, length.out = task$bsz)
  if (identical(plan$phase, "normalization")) {
    lp <- -.5 * (outer(plan$x, plan$x[at], "-") / plan$hx)^2
    lp[cbind(at, seq_along(at))] <- -Inf
    offset <- apply(lp, 2L, max)
    if (any(!is.finite(offset)))
      stop("smoothed-variance has no representable leave-one-out predictor weights", call. = FALSE)
    return(cbind(offset, colSums(exp(sweep(lp, 2L, offset, "-")))))
  }
  if (identical(plan$phase, "projection")) {
    lp <- -.5 * (outer(plan$x, plan$x[at], "-") / plan$hx)^2
    lp[cbind(at, seq_along(at))] <- -Inf
    weights <- exp(lp - plan$normal[, 1L]) / plan$normal[, 2L]
    return(crossprod(weights, plan$predictors))
  }
  nx <- ncol(plan$donor) %/% 5L
  ix <- seq_len(nx)
  sd <- matrix(0, length(at), nx)
  for (j in seq_along(at)) {
    target <- plan$gy[at[j]]
    use.cdf <- target <= plan$median
    z <- outer((target - plan$y) / plan$hy, plan$nodes, "-")
    first <- pnorm(z, lower.tail = use.cdf)
    second <- pnorm(z / sqrt(2), lower.tail = use.cdf)
    f <- drop(first %*% plan$weights); g <- drop(second %*% plan$weights)
    first <- first - f; second <- second - g
    ff <- drop((first^2) %*% plan$weights)
    gg <- drop((second^2) %*% plan$weights)
    fg <- drop((first * second) %*% plan$weights)
    fbar <- drop(crossprod(plan$donor[, ix, drop=FALSE], f))
    gbar <- drop(crossprod(plan$donor[, nx + ix, drop=FALSE], g))
    df <- outer(f, fbar, "-"); dg <- outer(g, gbar, "-")
    # About the two pilot means, E[conditional variance] + design variance
    # is one second moment. Its coefficients depend only on the X weights.
    variance <- colSums(4 * plan$donor[, 2L * nx + ix, drop=FALSE] * (df^2 + ff) +
      plan$donor[, 3L * nx + ix, drop=FALSE] * (dg^2 + gg) -
      4 * plan$donor[, 4L * nx + ix, drop=FALSE] * (df * dg + fg))
    if (any(!is.finite(variance)) || any(variance <= 0))
      stop("smoothed-variance requires positive finite interior CDF uncertainty", call. = FALSE)
    sd[j, ] <- sqrt(variance)
  }
  sd
}

.np_conditional_smooth_cdf <- function(bws, x, y, ex, ey, alpha) {
  hx <- .npcdhat_physical_bandwidth(bws, "x")
  hy <- .npcdhat_physical_bandwidth(bws, "y")
  if (length(hx) != 1L || length(hy) != 1L || any(!is.finite(c(hx, hy))) || min(hx, hy) <= 0)
    stop("smoothed-variance requires positive finite physical bandwidths", call. = FALSE)
  .np_conditional_pairs_kernel_guard(bws, x, y, ex, ey, hx, hy, "smoothed CDF", wide.compact.x=TRUE)
  x <- x[[1L]]; y <- y[[1L]]; ex <- ex[[1L]]; ey <- ey[[1L]]
  gx <- unique(ex); gy <- unique(ey)
  nx <- length(gx); ny <- length(gy); n <- length(x)
  interior <- function(g, sample) {
    bounds <- quantile(sample, c(.1, .9), names = FALSE)
    all(is.finite(g) & g >= bounds[1L] & g <= bounds[2L])
  }
  if (!interior(gx, x) || !interior(gy, y))
    stop("smoothed-variance requires both coordinates between their sample deciles; use xtrim=.1 and ytrim=.1", call. = FALSE)
  tile <- 32L
  bytes <- 8 * (as.double(n) * (22 * nx + 8 * 64 + 8 * tile) + 12 * nx * ny)
  if (!is.finite(bytes) || bytes > 256 * 1024^2)
    stop("smoothed-variance exceeds the 256 MiB numerical workspace; reduce the grid explicitly", call. = FALSE)
  weights <- function(scale) {
    lp <- -.5 * (outer(x, gx, "-") / (hx * scale))^2
    top <- apply(lp, 2L, max)
    if (any(!is.finite(top))) stop("invalid fitted Gaussian conditioning weights", call. = FALSE)
    w <- exp(sweep(lp, 2L, top, "-"))
    sweep(w, 2L, colSums(w), "/")
  }
  W <- weights(1); U <- weights(sqrt(2))
  normal <- .np_conditional_smooth_map(n, tile, 2L, list(phase="normalization", x=x, hx=hx))
  donor <- .np_conditional_smooth_map(n, tile, 5L * nx,
    list(phase="projection", x=x, hx=hx, normal=normal, predictors=cbind(W, U, W^2, U^2, W*U)))
  # Golub-Welsch quadrature for a standard normal jitter at the fitted Y scale.
  rule <- matrix(0, 64L, 64L)
  k <- seq_len(63L); rule[cbind(k, k+1L)] <- sqrt(k)
  q <- eigen(rule + t(rule), symmetric=TRUE)
  median.y <- median(y)
  scales <- .np_conditional_smooth_map(ny, 1L, nx, list(phase="response", y=y, hy=hy,
    gy=gy, median=median.y, donor=donor, nodes=q$values, weights=q$vectors[1L, ]^2))
  rows <- cbind(match(ex, gx), match(ey, gy))
  first <- corrected <- matrix(0, nx, ny)
  for (j in seq_along(gy)) {
    use.cdf <- gy[j] <= median.y
    u <- (gy[j] - y) / hy
    f <- drop(crossprod(W, pnorm(u, lower.tail=use.cdf)))
    g <- drop(crossprod(U, pnorm(u / sqrt(2), lower.tail=use.cdf)))
    first[, j] <- if (use.cdf) f else 1 - f
    corrected[, j] <- if (use.cdf) 2*f-g else 1-(2*f-g)
  }
  center <- corrected[rows]; se <- scales[rows[, 2:1, drop=FALSE]]
  z <- qnorm(alpha/2, lower.tail=FALSE)
  list(center=center, original=first[rows], se=se,
    bands=list(pmzsd=cbind(lower=center-z*se, upper=center+z*se)),
    alpha=alpha, B=0L, law="gaussian", calibration="normal-sd", correction="smoothed-variance",
    critical=z, critical.units="standard deviations",
    scope="pointwise within the two empirical central deciles",
    conditioning="fitted bandwidths and evaluation coordinates held fixed",
    endpoint.construction="pointwise normal quantile times smoothed conditional and random-design SD",
    estimated.numerical.bytes=bytes, physical.bandwidth=c(x=hx,y=hy))
}

.np_conditional_smooth_local <- function(n, size, columns, plan) {
  out <- matrix(0, n, columns)
  for (i in seq.int(1L, n, by=size)) {
    count <- min(size, n-i+1L)
    out[seq.int(i, length.out=count), ] <-
      .np_conditional_smooth_leaf(list(start=i, bsz=count), plan)
  }
  out
}

.np_conditional_smooth_map <- function(n, size, columns, plan) {
  if (plan$phase != "projection")
    return(.np_conditional_smooth_local(n, size, columns, plan))
  seed.state <- .np_rng_scope_capture(uniform.only=TRUE)
  on.exit(.np_rng_scope_restore(seed.state), add=TRUE)
  label <- "Conditional CDF donor projection"
  .npRmpi_bootstrap_fanout_enabled(B=n, chunk.size=size, what=label)
  tasks <- lapply(seq.int(1L, n, by=size), function(i)
    list(start=i, bsz=min(size, n-i+1L)))
  worker <- function(task, plan) .np_conditional_smooth_leaf(task, plan)
  .npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out=columns, what=label,
    profile.where="conditional:smoothed-variance", progress.label=label,
    progress.unit="rows",
    required.bindings=list(.np_conditional_smooth_leaf=.np_conditional_smooth_leaf), plan=plan)
}
