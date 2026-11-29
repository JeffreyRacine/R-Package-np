# Profile the weighted check loss in a = qnorm(delta). The jump at each
# residual/scale knot is count * abs(scale), including signed local rows.
.np_plot_lsq_shift_minimum <- function(residual, scale, count, tau) {
  take <- count > 0 & scale != 0
  if (!any(take))
    stop("quantile shift is unidentified on the resampled observations", call. = FALSE)
  scale <- scale[take]
  knots <- residual[take] / scale
  mass <- count[take] * abs(scale)
  if (any(!is.finite(knots)) || any(!is.finite(mass)))
    stop("nonfinite leave-one-out quantile score", call. = FALSE)
  index <- order(knots)
  threshold <- sum(mass * ifelse(scale > 0, tau, 1 - tau))
  k <- which(cumsum(mass[index]) >= threshold)[1L]
  if (is.na(k))
    stop("quantile check loss has no finite minimizing knot", call. = FALSE)
  knots[index[k]]
}

# Smooth each draw on the original donor coordinates. For check-loss CV
# one copy of the evaluation observation is left out of its resample.
.np_plot_lsq_smooth_draws <- function(x, h, counts, responses, loo = FALSE) {
  n <- length(x)
  out <- lapply(responses, function(z) matrix(0, n, ncol(counts)))
  for (first in seq.int(1L, n, by = 64L)) {
    ii <- seq.int(first, min(n, first + 63L))
    u <- outer(x[ii], x, function(a, b) (b - a) / h)
    w <- exp(-0.5 * u^2)
    wu <- w * u
    # Accumulating the off-diagonal mass first avoids subtracting one from
    # an already rounded kernel sum when the self weight dominates.
    w[cbind(seq_along(ii), ii)] <- 0
    self <- counts[ii, , drop = FALSE] - as.integer(loo)
    s0 <- w %*% counts + self
    s1 <- wu %*% counts
    s2 <- (wu * u) %*% counts
    det <- s0 * s2 - s1^2
    needed <- if (loo) counts[ii, , drop = FALSE] > 0 else matrix(TRUE, length(ii), ncol(counts))
    if (any(needed & (!is.finite(det) | s0 <= 0 |
          det <= 128 * .Machine$double.eps * abs(s0 * s2))))
      stop("fitted-shift bootstrap cannot certify a zero-ridge local-linear row", call. = FALSE)
    det[!needed] <- 1
    for (k in seq_along(responses)) {
      z <- responses[[k]]
      zrow <- if (is.matrix(z)) z[ii, , drop = FALSE] else z[ii]
      rhs <- counts * z
      smoothed <- (s2 * (w %*% rhs + self * zrow) - s1 * (wu %*% rhs)) / det
      smoothed[!needed] <- 0
      out[[k]][ii, ] <- smoothed
    }
  }
  out
}

.np_plot_lsq_scale_draws <- function(x, y, scale, pilot, counts) {
  if (is.null(pilot)) return(scale)
  residual <- y - .np_plot_lsq_smooth_draws(x, pilot[1L], counts, list(y))[[1L]]
  variance <- .np_plot_lsq_smooth_draws(x, pilot[2L], counts, list(residual^2))[[1L]]
  if (any(!is.finite(variance))) stop("nonfinite resampled scale pilot", call. = FALSE)
  s <- sqrt(pmax(variance, 0))
  for (j in which(colSums(variance <= 0) > 0)) {
    # Recover the estimator's scale floor using the literal resample.
    r <- rep(residual[, j], counts[, j])
    s[variance[, j] <= 0, j] <- .nplsqreg_finalize_scale_pilot(numeric(length(r)), r)[1L]
  }
  s
}

.np_plot_lsq_shift_profile <- function(x, y, scale, h, tau, counts) {
  line <- .np_plot_lsq_smooth_draws(x, h, counts, list(y, scale), loo = TRUE)
  vapply(seq_len(ncol(counts)), function(j)
    .np_plot_lsq_shift_minimum(y - line[[1L]][, j], line[[2L]][, j], counts[, j], tau),
    numeric(1L))
}

.np_plot_lsq_pilot_bandwidths <- function(bws) {
  if (identical(bws[["scale.type", exact = TRUE]], "supplied")) return(NULL)
  vapply(c("mean.fit", "scale.fit"), function(k) {
    reg <- bws[[k, exact = TRUE]][["bws", exact = TRUE]]
    if (!identical(reg$regtype, "ll") || !identical(reg$type, "fixed") ||
        !identical(reg$ckertype, "gaussian") || reg$ckerorder != 2L ||
        !identical(reg$ckerbound, "none"))
      stop("automatic scale uncertainty requires stored fixed Gaussian local-linear pilot fits", call. = FALSE)
    h <- reg[["bandwidth", exact = TRUE]][["x", exact = TRUE]]
    if (length(h) != 1L || !is.finite(h) || h <= 0)
      stop("invalid stored scale-pilot bandwidth", call. = FALSE)
    h
  }, numeric(1L), USE.NAMES = FALSE)
}

# The search history certifies that the native optimizer actually varied its
# parameters. A one-evaluation object may instead contain a user-supplied delta.
.np_plot_lsq_shift_bounds <- function(bws) {
  history <- bws[["optim", exact = TRUE]][["num.feval", exact = TRUE]]
  cl <- bws[["call", exact = TRUE]]
  if (!is.call(cl) || length(history) != 1L || !is.finite(history) || history <= 1)
    stop("fitted-shift bands require a saved check-loss bandwidth search", call. = FALSE)
  args <- as.list(cl)[-1L]
  # Abbreviations, promises and forwarded controls cannot be resolved from
  # the display call without reevaluating the user's code.
  keys <- names(args)
  if (is.null(keys) || any(!nzchar(keys)) || "..." %in% keys ||
      any(startsWith("delta.bounds", keys) & !keys %in% c("delta", "delta.bounds")))
    stop("cannot establish the fitted delta bounds from this saved call", call. = FALSE)
  bounds <- args[["delta.bounds", exact = TRUE]]
  if (is.null(bounds)) return(c(1e-4, 1 - 1e-4))
  if (is.call(bounds) && length(bounds) == 3L && identical(bounds[[1L]], as.name("c")) &&
      all(vapply(as.list(bounds)[-1L], function(z) is.numeric(z) && length(z) == 1L, logical(1L))))
    bounds <- unlist(as.list(bounds)[-1L], use.names = FALSE)
  if (!is.numeric(bounds) || length(bounds) != 2L || any(!is.finite(bounds)) ||
      bounds[1L] <= 0 || bounds[2L] >= 1 || bounds[1L] >= bounds[2L])
    stop("fitted-shift bands require recoverable numeric delta bounds", call. = FALSE)
  bounds
}

.np_plot_lsq_counts <- function(size, n, law, blocklen) {
  if (identical(law, "inid")) return(rmultinom(size, n, rep(1 / n, n)))
  .np_block_counts_drawer(n, size, blocklen, law)(1L, size)
}

.np_plot_lsq_shift_chunk <- function(size, job) {
  counts <- .np_plot_lsq_counts(size, length(job$x), job$law, job$blocklen)
  scale <- .np_plot_lsq_scale_draws(job$x, job$y, job$scale, job$pilot, counts)
  shifts <- .np_plot_lsq_shift_profile(job$x, job$y, scale, job$h, job$tau, counts)
  if (any(pnorm(shifts) <= job$bounds[1L] | pnorm(shifts) >= job$bounds[2L]))
    stop("resampled quantile shift reached a fitted check-loss search boundary", call. = FALSE)
  change <- if (is.null(job$pilot))
    drop(job$W %*% scale) %o% (shifts - job$observed)
  else
    job$W %*% (sweep(scale, 2L, job$selected + shifts - job$observed, "*") -
                 job$selected * job$scale)
  rbind(job$factor %*% (counts - 1L), change)
}

.np_plot_lsq_shift_draws <- function(B, job) {
  n <- length(job$x)
  .npRmpi_bootstrap_fanout_enabled(n = n, B = B, chunk.size = 32L, what = "fitted-shift bands")
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, 32L, with.seeds = FALSE)
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, function(task)
    invisible(.np_plot_lsq_counts(task$bsz, n, job$law, job$blocklen)), normal.draws = FALSE)
  worker <- function(task, job) {
    .npRmpi_bootstrap_use_task_rng(task)
    t(.np_plot_lsq_shift_chunk(task$bsz, job))
  }
  t(.npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out = 2L * nrow(job$W),
    what = "fitted-shift bands", profile.where = "mpi.applyLB:lsq-shift",
    progress.label = "Resampling the fitted quantile shift", job = job))
}

.np_plot_lsq_shift_interval <- function(bws, x, y, grid, B, alpha, band, gradients = FALSE, law = "inid", blocklen = NULL) {
  bounds <- .np_plot_lsq_shift_bounds(bws)
  reg <- bws[["reg.bws", exact = TRUE]]
  h <- reg[["bandwidth", exact = TRUE]][["x", exact = TRUE]]
  tau <- bws[["tau", exact = TRUE]]
  scale <- as.numeric(bws[["scale", exact = TRUE]])
  y <- as.numeric(y[[1L]])
  n <- nrow(x)
  m <- nrow(grid)
  # Match the finite workspace used by the existing signed-process reducer.
  if (max(8 * as.double(m) * (B + n) * 5, 8 * as.double(n) * 64 * 12) > 128 * 1024^2)
    stop("fitted-shift band workspace exceeds the bounded plot calculation", call. = FALSE)
  state <- .np_bias_regression_prepare(reg, x, bws[["qdat", exact = TRUE]],
    np_bias_control(), adapt = TRUE, law = "inid", calibration = "separate-tails",
    gradient.order = if (gradients) 1L)
  groups <- split(seq_len(m), ceiling(seq_len(m)/25L))
  pieces <- lapply(groups, function(ii) {
    map <- data.frame(row = seq_along(ii), target = if (gradients) "d1" else "mean")
    .np_bias_regression_rows(state, grid[ii, , drop = FALSE], map)
  })
  W <- do.call(rbind, lapply(pieces, "[[", "W"))
  center <- unlist(lapply(pieces, "[[", "center"), use.names = FALSE)
  child.se <- unlist(lapply(pieces, "[[", "se"), use.names = FALSE)
  factor <- sweep(W, 2L, state$residual, "*")
  factor <- factor - rowMeans(factor)
  x <- x[[1L]]
  pilot <- .np_plot_lsq_pilot_bandwidths(bws)
  original <- matrix(1L, n, 1L)
  observed.scale <- .np_plot_lsq_scale_draws(x, y, scale, pilot, original)
  if (max(abs(observed.scale - scale)) > 1e-8 * max(1, abs(scale)))
    stop("scale-pilot reconstruction disagrees with the fitted object", call. = FALSE)
  observed <- .np_plot_lsq_shift_profile(x, y, scale, h, tau, original)
  if (pnorm(observed) <= bounds[1L] || pnorm(observed) >= bounds[2L])
    stop("observed quantile shift reached a fitted check-loss search boundary", call. = FALSE)
  draws <- .np_plot_lsq_shift_draws(B, list(x = x, y = y, scale = scale, h = h,
    tau = tau, selected = qnorm(bws[["delta", exact = TRUE]]), observed = observed,
    bounds = bounds, pilot = pilot, W = W, factor = factor, law = law, blocklen = blocklen))
  raw <- draws[seq_len(m), , drop = FALSE]
  marginal <- if (identical(law, "inid")) apply(raw, 1L, sd) else sqrt(rowSums(factor^2))
  if (any(!is.finite(marginal) | marginal <= 0))
    stop("fitted-shift bootstrap requires positive regression score variation", call. = FALSE)
  process <- raw * (child.se / marginal) + draws[m + seq_len(m), , drop = FALSE]
  se <- apply(process, 1L, sd)
  if (any(!is.finite(se) | se <= 0))
    stop("fitted-shift bootstrap requires positive joint score variation", call. = FALSE)
  map <- data.frame(row = seq_len(m), target = "quantile")
  tails <- .np_band_tail_prepare(B, map, alpha)
  tails <- .np_band_tail_finish(.np_band_tail_update(tails, process/se, map, seq_len(B)))
  endpoints <- .np_band_rank_invert(center, se, tails$limits)
  widths <- lapply(endpoints, function(v)
    cbind(lower = center - v[, 1L, 1L], upper = v[, 2L, 1L] - center, center = center))
  scopes <- if (band == "all") names(widths) else band
  resolution <- .np_band_resolution(B, map$target, alpha, se > 0, scopes, signed = TRUE,
    simultaneous.index = matrix(tails$kS, 1L))
  .np_band_resolution_warn(resolution)
  list(err = widths[[if (band == "all") "simultaneous" else band]],
       all.err = lapply(widths, function(x) x[, 1:2, drop = FALSE]), se = se,
       inference = list(construction = "location-scale-fitted-shift", calibration.method = "asymmetric-sd",
         law = law, target = if (gradients) "slope of the location-scale quantile curve" else "location-scale quantile curve",
         conditioning = if (is.null(pilot)) "selected bandwidth, degree and supplied scale"
           else "selected bandwidths and degree; both scale pilot fits resampled",
         settings = list(critical.components = list(shift = "common-draw profiled check loss", scale.pilot = pilot,
                                    block.length = if (law != "inid") blocklen)),
         scope = "displayed predictor grid at one fitted tau", draws = B, resolution = resolution,
         coverage.status = "experimental", grid.size = m))
}
