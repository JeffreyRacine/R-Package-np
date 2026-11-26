# Uniform GNN equivalent-density kernel with a strict native support face.
.np_udens_nn_pairs_prepare <- function(bws, x, method, law, center, calibration) {
  if (!identical(center, "bias-corrected") || !identical(method, "bootstrap") ||
      !identical(law, "inid") || !identical(calibration, "pairs-percentile") ||
      !inherits(bws, "bandwidth") || !identical(bws$type, "generalized_nn") ||
      !bws$ckertype %in% c("gaussian", "uniform") || !isTRUE(bws$ckerorder == 2L) ||
      !identical(bws$ckerbound, "none") || !is.data.frame(x) || ncol(x) != 1L ||
      !is.numeric(x[[1L]]) || nrow(x) < 4L || any(!is.finite(x[[1L]])) ||
      anyDuplicated(x[[1L]]))
    stop("nearest-pairs density requires corrected iid percentiles and one untied continuous unbounded Gaussian or uniform second-order generalized-NN fit", call. = FALSE)
  rank <- .Call("C_np_plot_ann_rank_decode", as.double(.np_physical_bandwidth(bws)),
                as.integer(nrow(x)), PACKAGE = getNamespaceName(environment(.np_physical_bandwidth)))
  if (length(rank$lookup) != 1L || rank$extended || rank$distance.scale != 1 ||
      rank$lookup <= 2L || rank$lookup > nrow(x))
    stop("nearest-pairs density requires an unscaled count above two for finite inverse-radius variance", call. = FALSE)
  list(x = x, order = order(x[[1L]]), rank = rank$lookup, n = nrow(x), kernel = bws$ckertype, nn.density = TRUE,
       plot.calibration = "pairs-percentile", plot.law = "inid")
}

.np_udens_uniform_nn_value <- function(plan, counts, scale = 1, corrected = TRUE) {
  counts <- counts[plan$order]
  x <- plan$sorted[counts > 0L]
  weights <- counts[counts > 0L]
  sorted <- rep.int(x, weights)
  radius <- scale * .np_marginal_nn_radius(sorted, plan$grid, plan$rank)
  if (any(!is.finite(radius)) || any(radius <= 0))
    stop("nearest-pairs density has a zero or nonfinite physical radius on the requested grid", call. = FALSE)
  delta <- outer(plan$grid, x, "-")
  inside <- abs(delta) < radius
  if (corrected) {
    # Evaluate the polynomial only inside its support, including when
    # magnitudes outside the window exceed the representable squared ratio.
    k <- delta
    k[] <- 0
    rows <- row(delta)[inside]
    k[inside] <- (9 - 15 * (delta[inside]/radius[rows])^2)/8
  } else k <- .5 * inside
  val <- drop(k %*% weights)/(length(sorted)*radius)
  if (any(!is.finite(val))) stop("nearest-pairs density is not representable", call. = FALSE)
  val
}

.np_udens_nn_pairs_public <- function(state, grid, alpha, B, band) {
  if (!is.data.frame(grid) || ncol(grid) != 1L || !nrow(grid) ||
      !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])))
    stop("invalid univariate nearest-pairs density grid", call. = FALSE)
  bands <- if (identical(band, "all")) c("pointwise", "simultaneous", "bonferroni") else band
  if (!all(bands %in% c("pointwise", "simultaneous", "bonferroni")) ||
      length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("invalid nearest-pairs density scope or confidence level", call. = FALSE)
  B <- .np_plot_gaussian_integer(B, "nearest-pairs density draws")
  if (B < 2L) stop("nearest-pairs density requires at least two draws", call. = FALSE)
  workspace <- .np_marginal_nn_workspace(state$n, nrow(grid), B)
  plan <- list(sorted = state$x[[1L]][state$order], order = state$order, grid = grid[[1L]],
               rank = state$rank, kernel = state$kernel, density = TRUE)
  ones <- rep.int(1L, state$n)
  gaussian <- identical(plan$kernel, "gaussian")
  alternative <- NULL
  if (gaussian) {
    fit <- .np_udens_gaussian_nn_value(plan, ones, components = TRUE)
    mu <- fit$quadratic
    obs <- fit$original
    alternative <- fit$linear
    pilot <- .np_udens_gaussian_nn_value(plan, ones, scale = 1/sqrt(2))
  } else {
    mu <- .np_udens_uniform_nn_value(plan, ones)
    obs <- .np_udens_uniform_nn_value(plan, ones, corrected = FALSE)
    pilot <- .np_udens_uniform_nn_value(plan, ones, scale = 1/sqrt(2))
  }
  m <- length(mu)
  sample <- .np_marginal_nn_pairs_sample(plan, B, alpha, mu, rep(FALSE, m), workspace)
  if (any(!is.finite(sample$se)) || any(sample$se <= 0))
    stop("nearest-pairs density has unresolved bootstrap variation", call. = FALSE)
  widths <- .np_marginal_nn_pairs_limits(mu, pilot, sample$cuts, sample$raw, bands, alpha,
                                        alternative = alternative)
  resolution <- .np_marginal_nn_resolution(B, m, alpha, bands, "density")
  .np_band_resolution_warn(resolution)
  inference <- list(center = mu, original.center = obs, se = sample$se, bands = widths,
    resolution = resolution, settings = list(construction = paste(state$kernel, "generalized-NN density pairs percentiles"),
    correction = if (gaussian) "Gaussian local log-quadratic density" else "fourth-order uniform equivalent density", calibration = "pairs-percentile",
    law = "inid", alpha = alpha, B = B, draws = B, critical = sample$raw,
    critical.units = "density", family = "requested finite univariate density grid",
    endpoint.construction = "signed percentiles with physical-radius sensitivity and a joint raw maximum",
    bandwidth.procedure = list(rule = "fixed fitted count, physical radii recomputed in every draw")))
  all <- lapply(widths, function(v) cbind(mu-v[, 1L, 1L], v[, 2L, 1L]-mu))
  list(boot.err = cbind(all[[if (band == "all") "pointwise" else band]], mu),
       boot.all.err = if (band == "all") all, inference = inference, bxp = list())
}


# Under a Gaussian window the local log-quadratic likelihood equations
# match the first two tilted moments. Centering the variance explicitly also
# avoids subtracting nearly equal raw second moments on a sparse tail.
.np_udens_gaussian_nn_value <- function(plan, counts, scale = 1, components = FALSE) {
  multiplicity <- counts[plan$order]
  keep <- multiplicity > 0L
  x <- plan$sorted[keep]
  multiplicity <- multiplicity[keep]
  sample <- rep.int(x, multiplicity)
  radius <- scale*.np_marginal_nn_radius(sample, plan$grid, plan$rank)
  if (any(!is.finite(radius)) || any(radius <= 0))
    stop("nearest-pairs density has a zero or nonfinite physical radius on the requested grid", call. = FALSE)
  u <- outer(plan$grid, x, function(g, donor) donor-g)/radius
  weight <- sweep(dnorm(u), 2L, multiplicity, "*")
  mass <- rowSums(weight)
  if (any(!is.finite(mass) | mass <= 0))
    stop("Gaussian local log-density has unresolved tilted mass", call. = FALSE)
  # An underflowed tail contributes zero to both Gaussian moments.
  u[weight == 0] <- 0
  tilt <- rowSums(weight*u)/mass
  variance <- rowSums(weight*(u-tilt)^2)/mass
  if (any(!is.finite(variance) | variance <= 0))
    stop("Gaussian local log-density has unresolved tilted variance", call. = FALSE)
  original <- (mass/length(sample))/radius
  quadratic <- exp(log(original) - .5*log(variance) - .5*(tilt/sqrt(variance))^2)
  if (any(!is.finite(original) | !is.finite(quadratic)))
    stop("Gaussian local log-density is not representable", call. = FALSE)
  if (components) list(quadratic = quadratic, linear = original*exp(-.5*tilt^2), original = original)
  else quadratic
}

