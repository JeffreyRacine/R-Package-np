# Two-count smoothing sensitivity for a fitted location-scale quantile.
# Both regressions in a pair use the same observation counts and profiled shift.
.np_plot_lsq_beta_eligible <- function(one, gradients, band = NULL) {
  reg <- one[["reg.bws", exact = TRUE]]
  if (!identical(reg$ckertype, "beta") || !identical(reg$regtype, "lp") ||
      !identical(reg$basis, "glp") || reg$ckerorder != 2L || reg$ckerbound != "fixed" ||
      !reg$type %in% c("fixed", "generalized_nn", "adaptive_nn") ||
      !identical(as.integer(one$degree.engine), 1L) || !isTRUE(reg$bernstein.basis) ||
      !is.null(one[["optim"]][["fixed.delta", exact = TRUE]]))
    return(FALSE)
  scale.type <- one[["scale.type", exact = TRUE]]
  if (!identical(scale.type, "supplied")) {
    if (!identical(scale.type, "pilot-ll")) return(FALSE)
    pilot <- one[["mean.fit", exact = TRUE]][["bws", exact = TRUE]]
    variance <- one[["scale.fit", exact = TRUE]][["bws", exact = TRUE]]
    if (is.null(pilot) || is.null(variance) || pilot$regtype != "ll" ||
        pilot$ckertype != "beta" || pilot$ckerorder != 2L ||
        pilot$type != reg$type || pilot$ckerbound != "fixed" ||
        !identical(pilot$ckerlb, reg$ckerlb) || !identical(pilot$ckerub, reg$ckerub) ||
        !identical(.np_plot_lsq_row_recipe(pilot), .np_plot_lsq_row_recipe(variance)))
      return(FALSE)
  }
  tau <- one[["tau", exact = TRUE]]
  if (reg$type == "fixed") {
    quartile <- identical(tau, 0.25) || identical(tau, 0.75)
    level <- identical(tau, 0.5) || (quartile && scale.type == "pilot-ll")
    return(level && !gradients && identical(band, "simultaneous") &&
           length(reg$ckerlb) == 1L && length(reg$ckerub) == 1L &&
           is.finite(reg$ckerlb) && is.finite(reg$ckerub) && reg$ckerlb < reg$ckerub)
  }
  tau %in% c(0.25, 0.5, 0.75)
}

.np_plot_lsq_beta_batch <- function(job, counts, original = FALSE) .npRmpi_with_local_regression({
  make <- function(recipe) .np_plot_lsq_native_bw(recipe, job$x, job$y)
  fit <- make(job$recipe$fit)
  wide <- make(job$wide)
  pilot <- make(job$recipe$pilot)
  .np_plot_lsq_beta_resamples(job, counts, original, fit, wide, pilot,
    function(bandwidth, xx, yy) {
      model <- npreg(bws = bandwidth, txdat = xx, tydat = yy, exdat = job$grid,
                     gradients = job$gradients)
      as.numeric(if (job$gradients) gradients(model) else fitted(model))
    })
})

.np_plot_lsq_beta_resamples <- function(job, counts, original, fit, wide, pilot, evaluate) {
  m <- nrow(job$grid)
  centers <- matrix(0, m, ncol(counts))
  for (j in seq_len(ncol(counts))) {
    count <- counts[, j]
    profile <- .np_plot_lsq_native_profile(job, count, fit, pilot, pilot)
    shift <- if (original) job$selected else job$selected + (profile$shift - job$observed)
    probs <- pnorm(c(profile$shift, shift))
    if (any(!is.finite(probs) | probs <= job$bounds[1L] | probs >= job$bounds[2L]))
      stop("beta quantile shift reached its fitted check-loss boundary", call. = FALSE)
    idx <- rep(seq_along(count), count)
    xx <- job$x[idx,,drop = FALSE]
    yy <- (job$y + shift * profile$scale)[idx]
    main <- evaluate(fit, xx, yy)
    adjustment <- (main - evaluate(wide, xx, yy)) / job$divisor
    if (any(!is.finite(main + adjustment)))
      stop("nonfinite beta quantile smoothing contrast", call. = FALSE)
    centers[, j] <- main + adjustment
    if (original)
      return(list(center = centers[, j], allowance = abs(adjustment), profile = profile))
  }
  centers
}

# Construct only numerical bandwidth metadata for the draw workers. This
# excludes the fitted object's call, training references and search history.
.np_plot_lsq_fixed_beta_bw <- function(reg, h) {
  recipe <- .np_plot_lsq_row_recipe(reg)
  recipe$bws <- NULL
  do.call(rbandwidth, c(list(bw = h, bandwidth = h, xdati = reg$xdati, ydati = reg$ydati,
    xnames = reg$xnames, ynames = reg$ynames, nobs = reg$nobs, sdev = reg$sdev,
    nconfac = reg$nconfac, ncatfac = reg$ncatfac), recipe))
}

# Use the same Bernstein design, rank/ridge solve and two-response reduction
# as the fixed-bandwidth leave-one-out hat. A different summation order can
# select the other end of a flat median check-loss minimum.
.np_plot_lsq_fixed_beta_leave <- function(fit, xx, response) {
  W <- W.lp(xdat = xx, degree = fit$degree, basis = fit$basis, bernstein.basis = TRUE)
  weights <- .np_kernel_weights_direct(fit, xx, leave.one.out = TRUE)
  values <- matrix(0, nrow(xx), ncol(response))
  for (i in seq_len(nrow(xx))) {
    k <- weights[, i]
    solve <- .npreghat_solve_eval(W, W[i, ], k, ridge.base = 0, canonical.lp = TRUE)
    if (is.null(solve)) stop("unidentified fixed beta median leave-one-out row", call. = FALSE)
    row <- k * drop(W %*% solve$v)
    values[i, ] <- drop(crossprod(row, response))
  }
  values
}

.np_plot_lsq_fixed_beta_batch <- function(job, counts, original = FALSE) {
  .np_plot_lsq_beta_resamples(job, counts, original, job$fixed.fit, job$wide, job$fixed.pilot,
    function(bandwidth, xx, yy)
      .np_regression_direct(bandwidth, xx, yy, job$grid, local.mode = TRUE)$mean)
}

.np_plot_lsq_beta_interval <- function(bws, reg, x, y, grid, gradients, bounds, B, alpha, band) {
  fixed <- identical(reg$type, "fixed")
  if (fixed) {
    tau <- bws[["tau", exact = TRUE]]
    label <- if (identical(tau, 0.5)) "median" else if (identical(tau, 0.25)) "lower quartile" else "upper quartile"
    if (8 * (3 * as.double(length(y))^2 + 5 * nrow(grid) * as.double(B)) > 128 * 1024^2)
      stop("fixed beta ", label, " band exceeds the bounded plot workspace", call. = FALSE)
    interior <- stats::quantile(x[[1L]], c(0.1, 0.9), names = FALSE)
    if (min(grid[[1L]]) < interior[1L] || max(grid[[1L]]) > interior[2L])
      stop("fixed beta ", label, " bands require a grid inside the training deciles; use xtrim = 0.1 or greater",
           call. = FALSE)
  }
  if (gradients && reg$type == "generalized_nn") {
    interior <- stats::quantile(x[[1L]], c(0.1, 0.9), names = FALSE)
    if (min(grid[[1L]]) < interior[1L] || max(grid[[1L]]) > interior[2L])
      stop("generalized-neighbour beta quantile slopes require a grid inside the training deciles; use xtrim = 0.1 or greater",
           call. = FALSE)
  }
  recipe <- .np_plot_lsq_row_recipe(reg)
  k <- recipe$bws
  wider <- if (fixed) sqrt(2) * k else ceiling(sqrt(2) * k)
  if (!fixed && (wider <= k || wider >= length(y)))
    stop("the wider beta quantile neighbour count must be below the sample size", call. = FALSE)
  wide <- recipe
  wide$bws <- wider
  supplied <- identical(bws[["scale.type", exact = TRUE]], "supplied")
  pilot <- if (!supplied) .np_plot_lsq_row_recipe(bws[["mean.fit"]][["bws"]])
  job <- list(x = x, y = y, grid = grid, scale = bws[["scale"]], tau = bws[["tau"]],
              selected = qnorm(bws[["delta"]]), bounds = bounds,
              recipe = list(fit = recipe, pilot = pilot), wide = wide,
              divisor = (wider / k)^2 - 1, law = "inid", gradients = gradients)
  if (fixed) {
    job$fixed.fit <- .np_plot_lsq_fixed_beta_bw(reg, k)
    job$wide <- .np_plot_lsq_fixed_beta_bw(reg, wider)
    if (!supplied)
      job$fixed.pilot <- .np_plot_lsq_fixed_beta_bw(bws$mean.fit$bws, pilot$bws)
  }
  batch <- if (fixed) .np_plot_lsq_fixed_beta_batch else .np_plot_lsq_beta_batch
  obs <- batch(job, matrix(1L, length(y), 1L), original = TRUE)
  if (!isTRUE(abs(obs$profile$loss - bws$objective) <= 1e-8 * (1 + abs(bws$objective))) ||
      !isTRUE(max(abs(obs$profile$scale - job$scale)) <= 1e-8 * max(1, abs(job$scale))))
    stop("reconstructed beta quantile score or scale disagrees with the fit", call. = FALSE)
  job$observed <- obs$profile$shift
  process <- .np_plot_lsq_shift_draws(B, job) - obs$center
  se <- apply(process, 1L, sd)
  if (any(!is.finite(se) | se <= 0))
    stop("beta quantile bands require positive finite pairs variation", call. = FALSE)
  groups <- rep("quantile", nrow(grid))
  if (fixed) {
    standardized <- if (supplied) process / se else process
    maxima <- apply(abs(standardized), 2L, max)
    critical <- unname(stats::quantile(maxima, 1 - alpha, type = 1L))
    radius <- obs$allowance + if (supplied) critical * se else critical
    resolution <- .np_band_resolution(B, groups, alpha, se > 0, band)
    .np_band_resolution_warn(resolution)
    return(list(err = cbind(lower = radius, upper = radius, center = obs$center),
      all.err = NULL, se = se, inference = list(se = se, construction = "location-scale-beta-fitted-shift",
        calibration.method = "smoothing-envelope", law = "inid", target = paste("location-scale", label, "curve"),
        conditioning = if (supplied) "selected bandwidth, degree and supplied scale" else
          "selected bandwidths and degree; both scale pilot fits resampled",
        settings = list(critical.components = list(bandwidth = k, wider.bandwidth = wider,
          radius = if (supplied) "studentized maximum" else "constant radius",
          critical = critical, smoothing.sensitivity = obs$allowance,
          shift = "common-draw profiled check loss")),
        scope = paste("displayed interior predictor grid at the", label), draws = B,
        resolution = resolution, coverage.status = "experimental", grid.size = nrow(grid))))
  }
  limits <- .np_bias_limits(abs(process / se), groups, alpha)$limits
  widths <- lapply(limits, function(bound) {
    radius <- bound[, 2L, 1L] * se + obs$allowance
    cbind(lower = radius, upper = radius, center = obs$center)
  })
  scopes <- if (band == "all") names(widths) else band
  resolution <- .np_band_resolution(B, groups, alpha, se > 0, scopes)
  .np_band_resolution_warn(resolution)
  list(err = widths[[if (band == "all") "simultaneous" else band]],
       all.err = lapply(widths, function(v) v[, 1:2, drop = FALSE]), se = se,
       inference = list(se = se, construction = "location-scale-beta-fitted-shift",
         calibration.method = "smoothing-envelope", law = "inid",
         target = if (gradients) "slope of the location-scale quantile curve" else
           "location-scale quantile curve",
         conditioning = if (supplied) "selected neighbour count, degree and supplied scale" else
           "selected neighbour counts and degree; both scale pilot fits resampled",
         settings = list(critical.components = list(count = k, wider.count = wider,
           smoothing.sensitivity = obs$allowance, shift = "common-draw profiled check loss")),
         scope = "displayed predictor grid at one fitted tau", draws = B,
         resolution = resolution, coverage.status = "experimental", grid.size = nrow(grid)))
}
