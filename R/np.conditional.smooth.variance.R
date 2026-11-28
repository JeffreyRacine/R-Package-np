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
    projected <- crossprod(weights, plan$predictors)
    pilot <- plan$pilot
    if (is.null(pilot)) return(projected)
    integrate.donor <- if (identical(plan$kernel, "beta"))
      .np_conditional_smooth_beta_donor else .np_conditional_smooth_trunc_donor
    columns <- 5L * length(pilot$target)
    moments <- t(vapply(at, integrate.donor, numeric(columns), pilot))
    return(cbind(projected, moments))
  }
  nx <- plan$nx
  ix <- seq_len(nx)
  sd <- matrix(0, length(at), nx)
  for (j in seq_along(at)) {
    target <- plan$gy[at[j]]
    use.cdf <- target <= plan$median
    delta <- (target - plan$y) / plan$hy
    if (identical(plan$phase,"density") && !is.null(plan$beta.density)) {
      m <- .np_conditional_beta_density_moments(plan$beta.density,at[j])
      f <- m$f; g <- m$g; ff <- m$ff; gg <- m$gg; fg <- m$fg
    } else if (identical(plan$phase,"density") && !is.null(plan$response.bounds)) {
      m <- .np_conditional_trunc_density_moments(target,plan$y,plan$hy,plan$response.bounds,plan$donor.mass)
      f <- m$f; g <- m$g; ff <- m$ff; gg <- m$gg; fg <- m$fg
    } else if (identical(plan$phase, "density")) {
      z <- outer(delta, plan$nodes, "-")
      first <- dnorm(z, sd=1/sqrt(2)) / plan$hy
      second <- dnorm(z) / plan$hy
      f <- dnorm(target, plan$y, sqrt(1.5)*plan$hy)
      g <- dnorm(target, plan$y, sqrt(2)*plan$hy)
      first <- first-f; second <- second-g
      ff <- drop((first^2) %*% plan$weights)
      gg <- drop((second^2) %*% plan$weights)
      fg <- drop((first*second) %*% plan$weights)
    } else if (identical(plan$kernel, "gaussian") && !plan$bounded) {
      z <- outer(delta, plan$nodes, "-")
      first <- pnorm(z, lower.tail = use.cdf)
      second <- pnorm(z / sqrt(2), lower.tail = use.cdf)
      f <- drop(first %*% plan$weights); g <- drop(second %*% plan$weights)
      first <- first - f; second <- second - g
      ff <- drop((first^2) %*% plan$weights)
      gg <- drop((second^2) %*% plan$weights)
      fg <- drop((first * second) %*% plan$weights)
    } else if (plan$bounded) {
      index <- 5L * (nx + at[j] - 1L)
      f <- plan$donor[, index + 1L]
      g <- plan$donor[, index + 2L]
      ff <- plan$donor[, index + 3L]
      gg <- plan$donor[, index + 4L]
      fg <- plan$donor[, index + 5L]
    } else {
      moments <- .np_conditional_smooth_compact_moments(delta, plan$kernel, use.cdf)
      f <- moments$f; g <- moments$g
      ff <- moments$ff; gg <- moments$gg; fg <- moments$fg
    }
    fbar <- drop(crossprod(plan$donor[, ix, drop=FALSE], f))
    gbar <- drop(crossprod(plan$donor[, nx + ix, drop=FALSE], g))
    df <- outer(f, fbar, "-"); dg <- outer(g, gbar, "-")
    # About the two pilot means, E[conditional variance] + design variance
    # is one second moment. Its coefficients depend only on the X weights.
    variance <- colSums(4 * plan$donor[, 2L * nx + ix, drop=FALSE] * (df^2 + ff) +
      plan$donor[, 3L * nx + ix, drop=FALSE] * (dg^2 + gg) -
      4 * plan$donor[, 4L * nx + ix, drop=FALSE] * (df * dg + fg))
    if (any(!is.finite(variance)) || any(variance <= 0))
      stop(if (identical(plan$phase, "density")) "smoothed-density requires positive finite interior density uncertainty" else "smoothed-variance requires positive finite interior CDF uncertainty", call. = FALSE)
    sd[j, ] <- sqrt(variance)
  }
  sd
}

.np_conditional_smooth_cdf <- function(bws, x, y, ex, ey, alpha, pairs.draws=NULL) {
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
  if (!is.null(pairs.draws) && identical(bws$cxkerbound,"fixed") &&
      any(gx <= bws$cxkerlb | gx >= bws$cxkerub))
    stop("smoothed-variance pairs require interior targets on the known predictor support",call.=FALSE)
  if (!is.null(pairs.draws) && identical(bws$cykerbound,"fixed") &&
      any(gy <= bws$cykerlb | gy >= bws$cykerub))
    stop("smoothed-variance pairs require interior targets on the known response support", call. = FALSE)
  if (!interior(gx, x) || !interior(gy, y))
    stop("smoothed-variance requires both coordinates between their sample deciles; use xtrim=.1 and ytrim=.1", call. = FALSE)
  tile <- 32L
  bytes <- 8 * (as.double(n) * (22 * nx + 8 * 64 + 8 * tile) + 12 * nx * ny)
  if (!is.null(pairs.draws)) {
    pair.bytes <- 8*(as.double(n)*(22*(nx+as.double(ny))+3*min(512L,pairs.draws)+12*96) +
                     16*as.double(nx)*ny + 12*as.double(nx)*min(24L,pairs.draws) + 8*as.double(pairs.draws))
    bytes <- max(bytes,pair.bytes)
  }
  kernel <- bws$cykertype
  bounded <- bws$cykerbound != "none"
  if (bounded) {
    rule.size <- if (identical(kernel,"beta") && is.null(pairs.draws)) 64L else
      if (identical(kernel,"beta") || is.null(pairs.draws)) 96L else 144L
    bytes <- bytes + 8 * ny * (25 * as.double(n) + 16 * rule.size + 10 * tile)
    if (!is.null(pairs.draws))
      bytes <- bytes + 8 * (as.double(n) * (5 * nx + 10 * ny) + 10 * length(ex))
  }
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
  pilot <- NULL
  columns <- 5L * nx
  if (bounded) {
    prepare <- if (identical(kernel, "beta"))
      .np_conditional_smooth_beta_plan else .np_conditional_smooth_trunc_plan
    pilot <- prepare(y, gy, hy, c(bws$cykerlb, bws$cykerub))
    columns <- columns + 5L * ny
  }
  donor <- .np_conditional_smooth_map(n, tile, columns,
    list(phase="projection", x=x, hx=hx, normal=normal,
         predictors=cbind(W, U, W^2, U^2, W*U), pilot=pilot, kernel=kernel))
  rule.nodes <- rule.weights <- NULL
  if (identical(kernel, "gaussian") && !bounded) {
    # Golub-Welsch quadrature for a standard normal jitter at the fitted Y scale.
    rule <- matrix(0, 64L, 64L)
    k <- seq_len(63L); rule[cbind(k, k+1L)] <- sqrt(k)
    q <- eigen(rule + t(rule), symmetric=TRUE)
    rule.nodes <- q$values
    rule.weights <- q$vectors[1L, ]^2
  }
  median.y <- median(y)
  scales <- .np_conditional_smooth_map(ny, 1L, nx, list(phase="response", y=y, hy=hy,
    gy=gy, median=median.y, nx=nx, donor=donor, kernel=kernel, bounded=bounded, nodes=rule.nodes, weights=rule.weights))
  rows <- cbind(match(ex, gx), match(ey, gy))
  first <- corrected <- matrix(0, nx, ny)
  if (!is.null(pairs.draws)) tail.center <- matrix(0,nx,ny)
  for (j in seq_along(gy)) {
    use.cdf <- gy[j] <= median.y
    u <- (gy[j] - y) / hy
    if (identical(kernel, "gaussian") && !bounded) {
      f <- drop(crossprod(W, pnorm(u, lower.tail=use.cdf)))
      g <- drop(crossprod(U, pnorm(u / sqrt(2), lower.tail=use.cdf)))
    } else if (bounded) {
      if (identical(kernel, "beta")) {
        tail <- list(target=pilot$target[j], lower=pilot$lower[j])
        original <- .np_conditional_smooth_beta_values(pilot$left, tail, pilot$rate, pilot$right)
        enlarged <- .np_conditional_smooth_beta_values(pilot$left, tail, pilot$rate / 2, pilot$right)
      } else {
        original <- .np_conditional_smooth_trunc_values(y, gy[j], use.cdf, hy, pilot$bounds)
        enlarged <- .np_conditional_smooth_trunc_values(y, gy[j], use.cdf, sqrt(2)*hy, pilot$bounds)
      }
      f <- drop(crossprod(W, original))
      g <- drop(crossprod(U, enlarged))
    } else {
      z <- if (use.cdf) u else -u
      f <- drop(crossprod(W, .np_conditional_smooth_compact_cdf(z, kernel)))
      g <- drop(crossprod(U, .np_conditional_smooth_compact_cdf(z/sqrt(2), kernel)))
    }
    if (!is.null(pairs.draws)) tail.center[,j] <- 2*f-g
    first[, j] <- if (use.cdf) f else 1 - f
    corrected[, j] <- if (use.cdf) 2*f-g else 1-(2*f-g)
  }
  center <- corrected[rows]; se <- scales[rows[, 2:1, drop=FALSE]]
  if (!is.null(pairs.draws))
    return(.np_conditional_cdf_pairs_envelope(x,y,gx,gy,rows,W,U,center,tail.center[rows],
      first[rows],se,alpha,pairs.draws,bytes,hx,hy,
      response.bounds=if (bounded) c(bws$cykerlb,bws$cykerub),
      beta.pilot=if (identical(kernel,"beta")) pilot,
      beta.normal=if (identical(kernel,"beta")) normal))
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
  label <- if (isTRUE(plan$density)) "Conditional density donor projection" else "Conditional CDF donor projection"
  .npRmpi_bootstrap_fanout_enabled(B=n, chunk.size=size, what=label)
  tasks <- lapply(seq.int(1L, n, by=size), function(i)
    list(start=i, bsz=min(size, n-i+1L)))
  worker <- function(task, plan) .np_conditional_smooth_leaf(task, plan)
  .npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out=columns, what=label,
    profile.where="conditional:smoothed-variance", progress.label=label,
    progress.unit="rows",
    required.bindings=list(.np_conditional_smooth_leaf=.np_conditional_smooth_leaf), plan=plan)
}

# Exact compact-kernel integration. Breakpoints are the support crossings of
# the two fitted CDFs as the same latent response displacement varies.
.np_conditional_smooth_compact_cdf <- function(z, kernel) {
  if (identical(kernel, "epanechnikov")) return(.np_conditional_epan_cdf(z))
  if (identical(kernel, "uniform")) return(pmin(pmax((1 + z)/2, 0), 1))
  stop("unsupported compact response kernel", call. = FALSE)
}

.np_conditional_smooth_compact_moments <- function(delta, kernel, lower) {
  radius <- if (identical(kernel, "uniform")) 1 else sqrt(5)
  wide <- sqrt(2)
  clip <- function(z) pmin(pmax(z, -radius), radius)
  cuts <- cbind(-radius, clip(delta - wide*radius), clip(delta - radius),
                clip(delta + radius), clip(delta + wide*radius), radius)
  # On each segment the highest degree is eight (two cubic CDFs and a quadratic kernel).
  nodes <- c(-.906179845938664, -.538469310105683, 0, .538469310105683, .906179845938664)
  weights <- c(.236926885056189, .478628670499366, .568888888888889, .478628670499366, .236926885056189)
  mass <- first <- second <- matrix(0, length(delta), 25L)
  for (i in seq_len(5L)) {
    half <- (cuts[, i+1L] - cuts[, i])/2
    jitter <- cuts[, i] + outer(half, 1 + nodes)
    density <- if (identical(kernel, "uniform")) .5 else (.75/radius) * pmax(1 - (jitter/radius)^2, 0)
    columns <- (i-1L)*5L + seq_len(5L)
    mass[, columns] <- outer(half, weights) * density
    z <- if (lower) delta - jitter else jitter - delta
    first[, columns] <- .np_conditional_smooth_compact_cdf(z, kernel)
    second[, columns] <- .np_conditional_smooth_compact_cdf(z/wide, kernel)
  }
  f <- rowSums(mass * first)
  g <- rowSums(mass * second)
  first <- first - f
  second <- second - g
  list(f=f, g=g, ff=rowSums(mass * first^2), gg=rowSums(mass * second^2),
       fg=rowSums(mass * first * second))
}

# Both CDFs use the same latent donor. Reflect upper targets before calling
# pbeta so that small survival probabilities are evaluated directly.
.np_conditional_smooth_beta_values <- function(shape, beta, rate, complement=1-shape) {
  count <- length(shape)
  left <- matrix(shape, count, length(beta$target))
  right <- matrix(complement, count, length(beta$target))
  upper <- !beta$lower
  if (any(upper)) {
    left[, upper] <- complement
    right[, upper] <- shape
  }
  probability <- pbeta(rep(beta$target, each=count),
                       1 + left * rate, 1 + right * rate)
  matrix(probability, count, length(beta$target))
}

.np_conditional_smooth_beta_donor <- function(i, beta) {
  donor.rate <- beta[["donor.rate",exact=TRUE]]
  rate <- if (is.null(donor.rate)) beta$rate else donor.rate
  shape <- c(1 + beta$left[i] * rate, 1 + beta$right[i] * rate)
  integrate.rule <- function(order) {
    rule <- .np_udens_beta_rule(shape, order)
    first <- .np_conditional_smooth_beta_values(rule[, 1L], beta, beta$rate)
    second <- .np_conditional_smooth_beta_values(rule[, 1L], beta, beta$rate / 2)
    mass <- rule[, 2L]
    .np_conditional_smooth_paired_moments(first, second, mass)
  }
  previous <- integrate.rule(16L)
  result <- integrate.rule(32L)
  if (any(!is.finite(result)) || any(!is.finite(previous)))
    stop("nonfinite beta conditional CDF pilot moments", call.=FALSE)
  if (max(abs(result - previous)) > 5e-9) {
    previous <- result
    result <- integrate.rule(64L)
    if (!is.null(donor.rate) && all(is.finite(result)) && max(abs(result-previous)) > 5e-9) {
      previous <- result
      result <- integrate.rule(96L)
    }
    if (any(!is.finite(result)) || max(abs(result - previous)) > 5e-9)
      stop("beta conditional CDF pilot quadrature did not converge", call.=FALSE)
  }
  as.vector(t(result))
}

.np_conditional_smooth_beta_plan <- function(y, gy, hy, bounds) {
  span <- diff(bounds)
  rate <- (span / hy)^2
  if (length(bounds) != 2L || any(!is.finite(bounds)) ||
      !is.finite(rate) || rate <= 0 || !is.finite(span) || span <= 0 ||
      any(c(y, gy) < bounds[1L] | c(y, gy) > bounds[2L]))
    stop("smoothed-variance requires a representable fitted beta response support", call.=FALSE)
  lower <- gy <= median(y)
  list(left=(y - bounds[1L]) / span, right=(bounds[2L] - y) / span,
       target=ifelse(lower, gy - bounds[1L], bounds[2L] - gy) / span,
       lower=lower, rate=rate)
}

.np_conditional_smooth_paired_moments <- function(first, second, mass) {
  f <- drop(crossprod(mass, first))
  g <- drop(crossprod(mass, second))
  first <- sweep(first, 2L, f, "-")
  second <- sweep(second, 2L, g, "-")
  cbind(f, g, drop(crossprod(mass, first^2)),
        drop(crossprod(mass, second^2)), drop(crossprod(mass, first * second)))
}

# The latent donor and both fitted response CDFs use the fitted physical support.
.np_conditional_smooth_trunc_values <- function(donor, target, lower, hy, bounds) {
  left <- pnorm((bounds[1L] - donor) / hy)
  right <- pnorm((bounds[2L] - donor) / hy, lower.tail=FALSE)
  total <- pnorm((bounds[2L] - donor) / hy) - left
  if (any(!is.finite(total)) || any(total <= 0))
    stop("smoothed-variance has unresolved truncated Gaussian donor mass", call.=FALSE)
  delta <- -outer(donor, target, "-") / hy
  value <- matrix(0, length(donor), length(target))
  if (any(lower))
    value[, lower] <- (pnorm(delta[, lower, drop=FALSE]) - left) / total
  if (any(!lower))
    value[, !lower] <- (pnorm(delta[, !lower, drop=FALSE], lower.tail=FALSE) - right) / total
  value
}

.np_conditional_smooth_trunc_plan <- function(y, gy, hy, bounds, jitter.hy = hy) {
  if (length(bounds) != 2L || anyNA(bounds) || bounds[1L] >= bounds[2L] ||
      any(y < bounds[1L] | y > bounds[2L]) || any(gy < bounds[1L] | gy > bounds[2L]))
    stop("smoothed-variance requires valid fitted Gaussian response bounds", call.=FALSE)
  # A Beta(1,1) Jacobi rule is the Gauss-Legendre rule on [0,1].
  orders <- c(32L, 64L, 96L)
  if (jitter.hy != hy) orders <- c(orders, 144L)
  rules <- lapply(orders, function(order) .np_udens_beta_rule(c(1,1), order))
  lo <- (bounds[1L] - y) / jitter.hy
  hi <- (bounds[2L] - y) / jitter.hy
  mass <- pnorm(hi) - pnorm(lo)
  lo <- pmax(lo, -11)
  hi <- pmin(hi, 11)
  if (any(!is.finite(mass)) || any(mass <= 0) ||
      any(abs((pnorm(hi) - pnorm(lo)) / mass - 1) > 1e-14))
    stop("smoothed-variance cannot certify the truncated Gaussian integration mass", call.=FALSE)
  list(y=y, target=gy, lower=gy <= median(y), bounds=bounds, hy=hy,
       lo=lo, length=hi-lo, mass=mass, rules=rules, jitter.hy=jitter.hy)
}

.np_conditional_smooth_trunc_donor <- function(i, pilot) {
  integrate.rule <- function(rule) {
    z <- pilot$lo[i] + pilot$length[i] * rule[, 1L]
    weight <- pilot$length[i] * dnorm(z) * rule[, 2L] / pilot$mass[i]
    donor <- pilot$y[i] + pilot$jitter.hy * z
    first <- .np_conditional_smooth_trunc_values(donor, pilot$target, pilot$lower,
                                                 pilot$hy, pilot$bounds)
    wide <- .np_conditional_smooth_trunc_values(donor, pilot$target, pilot$lower,
                                                sqrt(2) * pilot$hy, pilot$bounds)
    list(value=.np_conditional_smooth_paired_moments(first, wide, weight),
         mass.error=abs(sum(weight) - 1))
  }
  previous <- integrate.rule(pilot$rules[[1L]])$value
  for (rule in pilot$rules[-1L]) {
    current <- integrate.rule(rule)
    error <- max(abs(previous - current$value))
    if (is.finite(error) && error <= 5e-9 && current$mass.error <= 1e-12)
      return(as.vector(t(current$value)))
    previous <- current$value
  }
  stop("truncated Gaussian conditional CDF pilot quadrature did not converge", call.=FALSE)
}

.np_conditional_smooth_density <- function(bws, x, y, ex, ey, alpha, band="pmzsd", B=9999L, paired=FALSE, block.selection=NULL) {
  hx <- .npcdhat_physical_bandwidth(bws, "x")
  hy <- .npcdhat_physical_bandwidth(bws, "y")
  if (length(hx) != 1L || length(hy) != 1L || any(!is.finite(c(hx,hy))) || min(hx,hy) <= 0)
    stop("smoothed-density requires positive finite physical bandwidths", call.=FALSE)
  bounded <- identical(bws$cykerbound,"fixed")
  beta <- identical(bws$cykertype,"beta")
  beta.half <- beta && identical(bws$cxkerbound,"fixed") &&
    sum(is.finite(c(bws$cxkerlb,bws$cxkerub)))==1L
  if (beta.half && paired && (!is.null(block.selection) || !identical(band,"simultaneous")))
    stop("smoothed-density beta responses with a half-line predictor require simultaneous iid-pairs intervals for bootstrap inference",call.=FALSE)
  beta.joint <- beta && identical(bws$cxkerbound,"fixed") &&
    length(bws$cxkerlb) == 1L && length(bws$cxkerub) == 1L &&
    any(is.finite(c(bws$cxkerlb,bws$cxkerub))) && band %in% c("simultaneous","all")
  if (beta && ((!paired && !band %in% c("pmzsd","pointwise","bonferroni") && !beta.joint) ||
               (paired && (!is.null(block.selection) || !identical(band,"simultaneous")))))
    stop("smoothed-density beta responses require asymptotic pointwise or Bonferroni intervals, a declared predictor boundary for asymptotic joint bands, or an iid-pairs simultaneous interval",call.=FALSE)
  gaussian.pairs <- bounded && !beta && paired && is.null(block.selection) &&
    identical(band,"simultaneous") && identical(bws$cxkerbound,"fixed") &&
    all(is.finite(c(bws$cxkerlb,bws$cxkerub,bws$cykerlb,bws$cykerub)))
  gaussian.joint <- bounded && !beta && !paired && band %in% c("simultaneous","bonferroni","all") &&
    identical(bws$cxkerbound,"fixed") && all(is.finite(c(bws$cxkerlb,bws$cxkerub)))
  if (bounded && !beta && !gaussian.pairs && !gaussian.joint && (paired || !band %in% c("pmzsd","pointwise")))
    stop("smoothed-density with known response limits requires an asymptotic pointwise interval",call.=FALSE)
  .np_conditional_pairs_kernel_guard(bws, x, y, ex, ey, hx, hy, "smoothed density")
  x <- x[[1L]]; y <- y[[1L]]; ex <- ex[[1L]]; ey <- ey[[1L]]
  gx <- unique(ex); gy <- unique(ey)
  interior <- function(g, sample) {
    domain <- quantile(sample, c(.1,.9), names=FALSE)
    all(is.finite(g) & g >= domain[1L] & g <= domain[2L])
  }
  if (identical(bws$cxkerbound,"fixed") && any(gx <= bws$cxkerlb | gx >= bws$cxkerub))
    stop("smoothed-density requires interior targets on the known predictor support",call.=FALSE)
  bounds <- if (bounded) c(bws$cykerlb,bws$cykerub)
  if (bounded && (any(gy<=bounds[1L] | gy>=bounds[2L]) || any(y<bounds[1L] | y>bounds[2L])))
    stop("smoothed-density requires data inside the known response support and strictly interior targets",call.=FALSE)
  if (!interior(gx,x) || !interior(gy,y))
    stop("smoothed-density requires both coordinates between their sample deciles; use xtrim=.1 and ytrim=.1", call.=FALSE)
  n <- length(x); nx <- length(gx); ny <- length(gy); tile <- 32L
  bytes <- 8 * (as.double(n)*(24*nx + 9*96 + 8*tile) + 12*as.double(nx)*ny)
  if (paired) {
    # Retain kernel columns and at most one wave of counts. Ranks return one maximum per draw.
    pair.bytes <- 8*(as.double(n)*(9*(nx+as.double(ny))+3*min(512L,B)) +
                     12*as.double(nx)*ny + 10*as.double(nx)*min(24L,B) + 4*as.double(B))
    bytes <- max(bytes, pair.bytes)
  } else if (band %in% c("simultaneous","all")) {
    p <- 2*as.double(ny)
    cells <- as.double(nx)*ny
    # Live covariance and draw workspaces, including worker-side copies and the RNG states.
    joint.bytes <- 8*(n*(3*p^2+5*cells+4*32*p+15*p+64) +
                       7*cells*32 + 4*as.double(B) + 400*ceiling(B/32))
    bytes <- max(bytes,joint.bytes)
  }
  if (!is.finite(bytes) || bytes > 256*1024^2)
    stop("smoothed-density exceeds the 256 MiB numerical workspace; reduce the grid explicitly", call.=FALSE)
  W <- .np_conditional_gaussian_x_weights(x, gx, hx/sqrt(2))
  U <- .np_conditional_gaussian_x_weights(x, gx, hx)
  if (any(!is.finite(W)) || any(!is.finite(U)))
    stop("smoothed-density cannot normalize the fitted Gaussian predictor weights", call.=FALSE)
  normal <- .np_conditional_smooth_map(n,tile,2L,list(phase="normalization",x=x,hx=hx,density=TRUE))
  donor <- .np_conditional_smooth_map(n,tile,5L*nx,list(phase="projection",x=x,hx=hx,normal=normal,
                  predictors=cbind(W,U,W^2,U^2,W*U),density=TRUE))
  rule <- if (!bounded) .np_conditional_local_gh(96L)
  beta.plan <- if (beta) .np_conditional_beta_density_plan(y,gy,hy,bounds)
  donor.mass <- if (bounded && !beta) .np_nn_radial_support_mass("gaussian",bounds,y,hy)
  if (bounded && any(!is.finite(donor.mass) | donor.mass<=0))
    stop("smoothed-density has unresolved donor support normalization",call.=FALSE)
  scale <- .np_conditional_smooth_map(ny,1L,nx,list(phase="density", y=y, gy=gy, hy=hy,
            median=median(y), nx=nx, donor=donor, nodes=rule$x, weights=rule$w,density=TRUE,
            response.bounds=bounds, donor.mass=donor.mass, beta.density=beta.plan))
  rows <- cbind(match(ex,gx),match(ey,gy))
  raw <- fine <- matrix(0,nx,ny)
  response <- NULL
  if (beta) {
    if (paired) response <- list(main=matrix(0,n,ny),fine=matrix(0,n,ny))
    for (j in seq_len(ny)) {
      a <- beta.plan$left[j]*beta.plan$rate
      b <- beta.plan$right[j]*beta.plan$rate
      main.y <- dbeta(beta.plan$y,1+a,1+b)/beta.plan$span
      fine.y <- dbeta(beta.plan$y,1+2*a,1+2*b)/beta.plan$span
      raw[,j] <- drop(crossprod(U,main.y))
      fine[,j] <- drop(crossprod(W,fine.y))
      if (paired) {
        response$main[,j] <- main.y
        response$fine[,j] <- fine.y
      }
    }
  } else if (gaussian.pairs) {
    response.columns <- function(width) {
      mass <- .np_nn_radial_support_mass("gaussian",bounds,gy,width)
      sweep(dnorm(outer(y,gy,"-"),sd=width),2L,mass,"/")
    }
    response <- list(main=response.columns(hy),fine=response.columns(hy/sqrt(2)))
    raw <- crossprod(U,response$main)
    fine <- crossprod(W,response$fine)
  } else for (j in seq_len(ny)) {
    raw[,j] <- drop(crossprod(U, dnorm(gy[j],y,hy)))
    fine[,j] <- drop(crossprod(W, dnorm(gy[j],y,hy/sqrt(2))))
  }
  if (bounded && !beta && !gaussian.pairs) {
    raw <- sweep(raw,2L,.np_nn_radial_support_mass("gaussian",bounds,gy,hy),"/")
    fine <- sweep(fine,2L,.np_nn_radial_support_mass("gaussian",bounds,gy,hy/sqrt(2)),"/")
  }
  original <- raw[rows]; center <- 2*fine[rows]-original
  se <- scale[rows[,2:1,drop=FALSE]]
  if (paired) {
    result <- .np_conditional_density_pairs_interval(W,U,y,gy,hy,rows,center,original,se,alpha,B,bytes,hx,block.selection,response)
    if (beta.half) {
      local <- .np_conditional_density_spacing(x,y,gx,gy,rows[,1L],rows[,2L],
                                               bounds,alpha,result$grid.size,FALSE,include.ties=TRUE)$point
      radius <- pmax(result$critical*se,center-local[,1L],local[,2L]-center)
      result$bands$simultaneous <- cbind(lower=center-radius,upper=center+radius)
      result$endpoint.construction <- "symmetric enclosure of the iid-pairs standardized maximum and the local response-spacing interval"
    }
    return(result)
  }
  point <- qnorm(alpha/2,lower.tail=FALSE)
  gaussian.limits <- function(z) cbind(lower=center-z*se,upper=center+z*se)
  index <- rows[,1L]+(rows[,2L]-1L)*nx
  at <- !duplicated(index)
  m <- sum(at)
  critical <- point
  draws <- 0L
  scope <- "pointwise between the 10th and 90th sample percentiles on both axes"
  calibration <- "normal-sd"
  endpoint <- "pointwise Gaussian quantile times the smoothed conditional and random-design SD at the finer two-scale center"
  bands <- list()
  if (band %in% c("pmzsd","pointwise","all"))
    bands[[if(band=="pmzsd") "pmzsd" else "pointwise"]] <- gaussian.limits(point)
  protect.joint <- gaussian.joint || (beta.half && band %in% c("bonferroni","simultaneous","all"))
  combined <- protect.joint && identical(band,"all")
  if (combined) descriptions <- list(pointwise=endpoint)
  if (band %in% c("bonferroni","all")) {
    bonferroni <- qnorm(alpha/(2*m),lower.tail=FALSE)
    critical <- bonferroni
    bands$bonferroni <- gaussian.limits(critical)
    scope <- "Bonferroni over the finite displayed coordinates in this panel"
    calibration <- "symmetric-sd"
    endpoint <- "two-sided Bonferroni Gaussian quantile times the fitted smoothed standard error"
  }
  raw.critical <- NULL
  if (band %in% c("simultaneous","all")) {
    draws <- .np_plot_gaussian_draws(B,alpha,m)
    truncation <- if (gaussian.joint) list(bounds=bounds, donor.mass=donor.mass)
    plan <- .np_conditional_density_factors(x,y,gy,hx,hy,W,U,normal,rule,beta.plan,truncation)
    plan$rows <- index[at]
    plan$sd <- se[at]
    maxima <- .np_conditional_density_maxima(plan,draws)
    raw.critical <- unname(quantile(maxima,1-alpha,type=1L))
    critical <- .np_plot_gaussian_critical(raw.critical,alpha,m)
    bands$simultaneous <- gaussian.limits(critical)
    scope <- "finite displayed coordinates within this panel and scalar target"
    calibration <- "symmetric-sd"
    endpoint <- "finite-grid quantile of the coherent standardized smoothed Gaussian maximum"
  }
  if (protect.joint) {
    local <- .np_conditional_density_spacing(x,y,gx,gy,rows[,1L],rows[,2L],
                                             bounds,alpha,m,FALSE,include.ties=TRUE)$point
    scopes <- if (combined) c("bonferroni","simultaneous") else band
    for (key in scopes) {
      z <- if (key=="bonferroni") bonferroni else critical
      radius <- pmax(z*se,center-local[,1L],local[,2L]-center)
      bands[[key]] <- cbind(lower=center-radius,upper=center+radius)
      endpoint <- if (key=="simultaneous")
        "symmetric enclosure of the finite-grid Gaussian maximum and the local spacing interval" else
        "symmetric enclosure of the Bonferroni Gaussian limits and the local spacing interval"
      if (combined) descriptions[[key]] <- endpoint
    }
  }
  if (identical(band,"pointwise")) calibration <- "symmetric-sd"
  result <- list(center=center,original=original,se=se,bands=bands,
       alpha=alpha,B=draws,law="gaussian",calibration=calibration,correction="smoothed-density",
       critical=critical,critical.raw=raw.critical,critical.units="standard deviations",scope=scope,
       grid.size=m,conditioning="fitted bandwidths and evaluation coordinates held fixed",
       endpoint.construction=endpoint,
       estimated.numerical.bytes=bytes,physical.bandwidth=c(x=hx,y=hy))
  if (combined) result$settings <- list(critical.components=list(
    critical=c(pointwise=point,bonferroni=bonferroni,simultaneous=critical),
    endpoint=descriptions))
  result
}

# Integrate the two fitted response densities against one truncated donor jitter.
# All scale ratios below are in units of the fitted response bandwidth.
.np_conditional_trunc_density_moments <- function(target, y, hy, bounds, donor.mass) {
  mass <- function(center, ratio)
    .np_nn_radial_support_mass("gaussian",bounds,center,hy*ratio)
  first <- 1 / sqrt(2)
  m1 <- mass(target,first)
  m2 <- mass(target,1)
  # Completing the square gives a Gaussian density at target and a second
  # Gaussian restricted to the support. Each fitted query has its own normalizer.
  moment <- function(ratio) {
    v <- 1 + ratio^2
    center <- y + (target-y)/v
    dnorm(target,y,hy*sqrt(v)) * mass(center,ratio/sqrt(v)) / donor.mass
  }
  product <- function(a,b) {
    ratio <- sqrt(a^2+b^2)
    dnorm(0,sd=hy*ratio) * moment(a*b/ratio)
  }
  f <- moment(first)/m1
  g <- moment(1)/m2
  list(f=f,g=g,ff=product(first,first)/m1^2-f^2,
       gg=product(1,1)/m2^2-g^2,fg=product(first,1)/(m1*m2)-f*g)
}

# One beta donor jitter is shared by both response kernels. A product of beta
# densities integrates to a beta normalizer divided by the separate normalizers.
.np_conditional_beta_density_plan <- function(y, gy, hy, bounds) {
  geometry <- .np_conditional_smooth_beta_plan(y,gy,hy,bounds)
  span <- diff(bounds)
  rate <- geometry$rate
  a <- 1 + geometry$left*rate
  b <- 1 + geometry$right*rate
  list(span=span,rate=rate,y=geometry$left,a=a,b=b,log.mass=lbeta(a,b),
       left=(gy-bounds[1L])/span,right=(bounds[2L]-gy)/span)
}

.np_conditional_beta_density_product <- function(plan,a,b,normalizer,power) {
  combined <- lbeta(plan$a+a,plan$b+b)
  # Reject cancellation in extremely concentrated log-normalizers before
  # exponentiating a difference on which the variance calculation depends.
  magnitude <- abs(combined)+abs(plan$log.mass)+abs(normalizer)
  if (any(!is.finite(magnitude)) || 32*.Machine$double.eps*max(magnitude)>5e-10)
    stop("smoothed-density beta moment precision is unresolved at the fitted bandwidth",call.=FALSE)
  exp(combined-plan$log.mass-normalizer-power*log(plan$span))
}

.np_conditional_beta_density_moments <- function(plan,j) {
  a <- plan$left[j]*plan$rate
  b <- plan$right[j]*plan$rate
  main <- lbeta(1+a,1+b)
  fine <- lbeta(1+2*a,1+2*b)
  moment <- function(multiplier,normalizer,power)
    .np_conditional_beta_density_product(plan,multiplier*a,multiplier*b,normalizer,power)
  f <- moment(2,fine,1L)
  g <- moment(1,main,1L)
  list(f=f,g=g,ff=moment(4,2*fine,2L)-f*f,gg=moment(2,2*main,2L)-g*g,
       fg=moment(3,fine+main,2L)-f*g)
}
