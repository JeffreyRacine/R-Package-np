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

.np_plot_lsq_pilot_bandwidths <- function(bws, bounded=FALSE) {
  if (identical(bws[["scale.type", exact = TRUE]], "supplied")) return(NULL)
  main <- bws[["reg.bws",exact=TRUE]]
  vapply(c("mean.fit", "scale.fit"), function(k) {
    reg <- bws[[k, exact = TRUE]][["bws", exact = TRUE]]
    geometry <- if (bounded)
      identical(reg$ckertype,main$ckertype) && identical(reg$ckerbound,"fixed") &&
        identical(reg$ckerlb,main$ckerlb) && identical(reg$ckerub,main$ckerub)
    else identical(reg$ckertype,"gaussian") && identical(reg$ckerbound,"none")
    if (!identical(reg$regtype, "ll") || !identical(reg$type, "fixed") ||
        reg$ckerorder != 2L || !geometry) {
      if (bounded) stop("estimated scale requires stored fixed local-linear pilots with matching kernel and support",call.=FALSE)
      stop("automatic scale uncertainty requires stored fixed Gaussian local-linear pilot fits", call.=FALSE)
    }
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

# Transport selected tuning only. Bandwidth objects can retain a training
# reference; each rank already has the sample that this calculation needs.
.np_plot_lsq_row_recipe <- function(bws) {
  opt <- list(bws=as.numeric(bws$bandwidth$x), bwscaling=FALSE,
    regtype=bws$regtype, bwtype=bws$type, ckertype=bws$ckertype,
    ukertype=bws$ukertype, okertype=bws$okertype,
    ckerorder=bws$ckerorder, ckerbound=bws$ckerbound, bandwidth.compute=FALSE)
  if (bws$ckerbound == "fixed") {
    opt$ckerlb <- bws$ckerlb
    opt$ckerub <- bws$ckerub
  }
  if (bws$regtype == "lp") {
    opt$degree <- bws$degree
    opt$basis <- bws$basis
    opt$bernstein.basis <- bws$bernstein.basis
  }
  opt
}

.np_plot_lsq_native_bw <- function(recipe, x, y) {
  if (is.null(recipe)) return(NULL)
  do.call(npregbw, c(list(xdat=x, ydat=y), recipe))
}

.np_plot_lsq_native_profile <- function(job, counts, fit, pilot, variance) {
  n <- length(job$y)
  idx <- rep(seq_len(n), counts)
  x <- job$x
  xx <- x[idx,,drop=FALSE]
  outside <- which(counts == 0L)
  smooth <- function(bws, y) {
    if (!is.null(job$fixed.fit)) {
      # The training and external rows use the same fitted numerical owner
      # as the scale pilot. Bootstrap workers evaluate their own resamples.
      return(.np_regression_direct(bws, xx, y[idx], x, local.mode = TRUE)$mean)
    }
    value <- fitted(npreg(bws=bws, txdat=xx, tydat=y[idx]))
    ans <- as.numeric(value)[match(seq_len(n),idx)]
    if (length(outside))
      ans[outside] <- as.numeric(fitted(npreg(bws=bws, txdat=xx, tydat=y[idx],
        exdat=x[outside,,drop=FALSE])))
    ans
  }
  scale <- job$scale
  if (!is.null(pilot)) {
    residual <- job$y - smooth(pilot, job$y)
    v <- smooth(variance, residual^2)
    if (any(!is.finite(v))) stop("nonfinite resampled scale pilot", call. = FALSE)
    scale <- sqrt(pmax(0,v))
    if (any(v <= 0))
      scale[v <= 0] <- .nplsqreg_finalize_scale_pilot(numeric(n), residual[idx])[1L]
  }
  response <- cbind(y=job$y[idx], scale=scale[idx])
  loo <- if (!is.null(job$fixed.fit))
    .np_plot_lsq_fixed_beta_leave(fit, xx, response)
  else npreghat(bws=fit, txdat=xx, y=response, output="apply", leave.one.out=TRUE)
  if (!identical(dim(loo),dim(response)) || any(!is.finite(loo)))
    stop("nonfinite fitted leave-one-out quantile row", call. = FALSE)
  residual <- response[, 1L] - loo[, 1L]
  slope <- loo[, 2L]
  error <- residual-job$selected*slope
  list(shift=.np_plot_lsq_shift_minimum(residual, slope, rep(1L,n), job$tau),
       scale=scale, loss=mean(error*(job$tau-(error<0))))
}

.np_plot_lsq_native_batch <- function(job, counts) .npRmpi_with_local_regression({
  x <- job$x
  fit <- .np_plot_lsq_native_bw(job$recipe$fit, x, job$y)
  pilot <- .np_plot_lsq_native_bw(job$recipe$pilot, x, job$y)
  variance <- if (identical(job$recipe$pilot, job$recipe$variance)) pilot else
    .np_plot_lsq_native_bw(job$recipe$variance, x, job$y)
  lapply(seq_len(ncol(counts)), function(j)
    .np_plot_lsq_native_profile(job, counts[,j], fit, pilot, variance))
})

.np_plot_lsq_counts <- function(size, n, law, blocklen) {
  if (identical(law, "inid")) return(rmultinom(size, n, rep(1 / n, n)))
  .np_block_counts_drawer(n, size, blocklen, law)(1L, size)
}

.np_plot_lsq_shift_chunk <- function(size, job) {
  counts <- .np_plot_lsq_counts(size, length(job$y), job$law, job$blocklen)
  if (!is.null(job$wide)) {
    if (identical(job$recipe$fit$bwtype, "fixed")) return(.np_plot_lsq_fixed_beta_batch(job, counts))
    return(.np_plot_lsq_beta_batch(job, counts))
  }
  if (is.null(job$recipe)) {
    scale <- .np_plot_lsq_scale_draws(job$x[[1L]], job$y, job$scale, job$pilot, counts)
    shifts <- .np_plot_lsq_shift_profile(job$x[[1L]], job$y, scale, job$h, job$tau, counts)
  } else {
    profiles <- .np_plot_lsq_native_batch(job, counts)
    scale <- do.call(cbind, lapply(profiles, "[[", "scale"))
    shifts <- vapply(profiles, "[[", numeric(1L), "shift")
  }
  if (any(pnorm(shifts) <= job$bounds[1L] | pnorm(shifts) >= job$bounds[2L]))
    stop("resampled quantile shift reached a fitted check-loss search boundary", call. = FALSE)
  change <- if (is.null(job$pilot) && is.null(job$recipe$pilot))
    drop(job$W %*% job$scale) %o% (shifts - job$observed)
  else
    job$W %*% (sweep(scale, 2L, job$selected + shifts - job$observed, "*") -
                 job$selected * job$scale)
  rbind(job$factor %*% (counts - 1L), change)
}

.np_plot_lsq_shift_draws <- function(B, job) {
  n <- length(job$y)
  .npRmpi_bootstrap_fanout_enabled(n = n, B = B, chunk.size = 32L, what = "fitted-shift bands")
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, 32L, with.seeds = FALSE)
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, function(task)
    invisible(.np_plot_lsq_counts(task$bsz, n, job$law, job$blocklen)), normal.draws = FALSE)
  worker <- function(task, job) {
    .npRmpi_bootstrap_use_task_rng(task)
    t(.np_plot_lsq_shift_chunk(task$bsz, job))
  }
  t(.npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out = if (is.null(job$wide)) 2L * nrow(job$W) else nrow(job$grid),
    what = "fitted-shift bands", profile.where = "mpi.applyLB:lsq-shift",
    progress.label = "Resampling the fitted quantile shift", job = job))
}

# When the shift is fixed at zero, its estimated scale drops out of the
# median response. Older evaluation-only objects retain their call-based guard.
.np_plot_lsq_fixed_target <- function(bws) {
  cl <- bws[["call",exact=TRUE]]
  work <- bws[["optim",exact=TRUE]]
  fixed.delta <- work[["fixed.delta", exact = TRUE]]
  if (is.numeric(fixed.delta) && length(fixed.delta) == 1L &&
      identical(fixed.delta, bws[["delta", exact = TRUE]]) &&
      (identical(bws[["scale.type", exact = TRUE]], "supplied") ||
       (isTRUE(bws[["tau", exact = TRUE]] == 0.5) && fixed.delta == 0.5)))
    return(TRUE)
  is.call(cl) && identical(cl[["bandwidth.compute",exact=TRUE]], FALSE) &&
    isTRUE(work[["num.feval",exact=TRUE]] == 1) &&
    (identical(bws[["scale.type",exact=TRUE]],"supplied") ||
     (isTRUE(bws[["tau",exact=TRUE]] == 0.5) && isTRUE(bws[["delta",exact=TRUE]] == 0.5)))
}

# Wild replays condition on a fixed response offset. At the median and
# delta = 1/2 the offset vanishes even when the scale was estimated.
.np_plot_lsq_wild_response <- function(b) {
  cl <- b[["call"]]
  delta <- b[["delta"]]
  scale <- b[["scale"]]
  y <- as.numeric(b[["ydat"]])
  if (!"delta" %in% names(cl) || !isTRUE(length(delta) == 1L && delta > 0 && delta < 1) ||
      !length(scale) || !all(is.finite(scale))) return(FALSE)
  if (!identical(delta, .5)) {
    if (!"scale" %in% names(cl) || !identical(b[["scale.type"]], "supplied") ||
        !length(scale) %in% c(1L, length(y)) || any(scale <= 0)) return(FALSE)
    y <- y + as.numeric(scale) * stats::qnorm(delta)
  }
  identical(as.numeric(b[["qdat"]]), as.numeric(y))
}

.np_plot_lsq_fixed_interval <- function(bws, x, grid, gradients, law, B, alpha, band, blocklen, interval,
                                        component, method, gaussian.draws, wild) {
  reg <- bws[["reg.bws",exact=TRUE]]
  effective <- .np_bias_regression_calibration(reg, interval, method, band,
    law, wild, gradients, 1L)
  outer <- identical(interval,"smoothed-percentile")
  control <- if (outer) np_bias_control(adaptation="none") else np_bias_control()
  if (outer) {
    .np_reg_percentile_admit(reg, control, alpha, B, law, blocklen)
    if (!identical(wild,"mammen"))
      stop("wild weight controls do not apply to regression smoothed-percentile",call.=FALSE)
  }
  routes <- if (interval %in% c("basic-envelope","basic-local-envelope","tail-envelope"))
    .np_plot_regression_envelope_routes(reg, TRUE, interval, effective, method, band,
      law, wild, gradients, rep.int(1L,length(reg$icon)))
  state <- .np_bias_regression_prepare(reg, x, bws[["qdat",exact=TRUE]], control,
    explicit.nn=isTRUE(routes$nn), explicit.ann.mean=isTRUE(routes$ann) && !gradients,
    explicit.ann.slope=isTRUE(routes$ann) && gradients,
    adapt=TRUE, law=if (outer) "mammen" else if (method=="asymptotic") "gaussian" else if (law=="wild") wild else law,
    calibration=effective, gradient.order=if (gradients) rep.int(1L,reg$ncon))
  target <- if (!gradients) "mean" else if (reg$icon[component])
    paste0("d",match(component,which(reg$icon))) else paste0("c",component)
  capture <- !is.null(state$adaptation) || !is.null(state$local.inference) || !is.null(state$main.capture)
  # The mixed bias operator needs a single capture containing every contrast
  # endpoint. The original grid still determines display order and multiplicity.
  at <- grid
  if (!is.null(state[["mixed"]])) {
    if (startsWith(target, "c"))
      at <- do.call(rbind, c(list(grid), .np_bias_frames(state, grid, target)$e))
    at <- unique(at)
    rownames(at) <- NULL
    capture <- TRUE
  }
  fit <- .np_plot_regression_eval(reg, x, bws[["qdat", exact=TRUE]], at,
    gradients=gradients || outer, need.bias.capture=capture)
  result <- .np_bias_plot_errors(state, grid, target, method,
    law, wild, alpha, B, gaussian.draws, blocklen, band, fit=fit, calibration=interval, effective.calibration=effective)
  inf <- result$inference
  inf$target <- "conditional mean of the specified location-scale transformed response"
  inf$conditioning <- if (identical(bws[["scale.type",exact=TRUE]],"supplied"))
    "supplied scale, evaluated shift and selected regression tuning" else
    "fixed zero shift and selected regression tuning"
  # The child stores per-band arrays for its own adapter. Use its endpoint
  # widths with the quantile plot adapter, preserving its full inference law.
  all <- result$boot.all.err
  err <- result$boot.err
  if (band == "all") err <- cbind(all$simultaneous, inf$center)
  inf$bands <- NULL
  list(err=err,all.err=all,se=inf$se,inference=inf)
}

.np_plot_lsq_shift_interval <- function(bws, x, y, grid, B, alpha, band, gradients = FALSE, law = "inid", blocklen = NULL, interval = "asymmetric-sd",
       component=1L, method="bootstrap", gaussian.draws=NULL, wild="mammen") {
  if (.np_plot_lsq_fixed_target(bws))
    return(.np_plot_lsq_fixed_interval(bws, x, grid, gradients, law, B, alpha, band, blocklen,
                                       interval, component, method, gaussian.draws, wild))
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
    .np_bias_unavailable("fitted-shift band workspace exceeds the bounded plot calculation", "workspace")
  if (reg$ckertype == "beta")
    return(.np_plot_lsq_beta_interval(bws, reg, x, y, grid, gradients, bounds, B, alpha, band))
  gaussian <- method=="asymptotic"
  if (gaussian) {
    # Reserve the grid and draws before choosing the factor algorithm.
    limit <- 128*1024^2
    draws <- if (band %in% c("all","simultaneous")) as.double(gaussian.draws) else 0
    reserved <- 8*m*(8*as.double(n) + draws)
    blocked <- .np_plot_lsq_block_polynomial(bws, reserved, limit)
    work <- if (blocked) as.double(n)*(16*min(32L,n) + 8*(1+bws$degree.engine)) else 24*as.double(n)^2
    if (8*work + reserved > limit)
      stop("the fitted-shift Gaussian factor exceeds the bounded plot workspace",call.=FALSE)
  }
  # Prepare the identical estimated correction and its scale for both
  # linearized laws. The innovations enter after the joint factor is built.
  profile.pairs <- interval %in% c("profile-pairs","profile-percentile")
  joint.scale <- gaussian || profile.pairs
  state <- .np_bias_regression_prepare(reg, x, bws[["qdat", exact = TRUE]],
    np_bias_control(), adapt = TRUE, law = if(joint.scale) "gaussian" else "inid",
    calibration = if (gaussian && reg$ckertype %in% c("epanechnikov", "uniform")) "absolute"
                  else if (joint.scale) "symmetric-sd" else "separate-tails",
    gradient.order = if (gradients) rep.int(1L,reg$ncon))
  target <- if (!gradients) "mean" else if (reg$icon[component])
    paste0("d",match(component,which(reg$icon))) else paste0("c",component)
  groups <- split(seq_len(m), ceiling(seq_len(m)/25L))
  pieces <- lapply(groups, function(ii) {
    map <- data.frame(row = seq_along(ii), target = target)
    .np_bias_regression_rows(state, grid[ii, , drop = FALSE], map)
  })
  W <- do.call(rbind, lapply(pieces, "[[", "W"))
  center <- unlist(lapply(pieces, "[[", "center"), use.names = FALSE)
  child.se <- unlist(lapply(pieces, "[[", "se"), use.names = FALSE)
  factor <- sweep(W, 2L, state$residual, "*")
  factor <- factor - rowMeans(factor)
  if (profile.pairs)
    return(.np_plot_lsq_profile_bootstrap(bws,x[[1L]],y,W,factor,child.se,center,alpha,band,B,
      if (gradients) "slope of the location-scale quantile curve" else "location-scale quantile curve",
      if (law=="wild") wild else law, blocklen,
      if (interval=="profile-percentile") "percentile" else "symmetric-sd",state$residual_raw))
  if (gaussian) {
    original <- unlist(lapply(pieces,"[[","original_center"),use.names=FALSE)
    return(.np_plot_lsq_gaussian_band(bws,x[[1L]],y,W,factor,child.se,center,original,
      alpha,band,gaussian.draws, interval,blocked))
  }
  supplied <- identical(bws[["scale.type", exact = TRUE]], "supplied")
  job <- list(x=x, y=y, scale=scale, h=h, tau=tau, selected=qnorm(bws[["delta", exact=TRUE]]),
              bounds=bounds, W=W, factor=factor, law=law, blocklen=blocklen)
  original <- matrix(1L,n,1L)
  if (ncol(x)==1L && reg$type == "fixed" && reg$ckerbound == "none" && identical(as.integer(bws$degree.engine),1L)) {
    job$pilot <- .np_plot_lsq_pilot_bandwidths(bws)
    observed.scale <- .np_plot_lsq_scale_draws(x[[1L]], y, scale, job$pilot, original)
    observed <- .np_plot_lsq_shift_profile(x[[1L]], y, scale, h, tau, original)
  } else {
    recipe <- function(fit) if (!is.null(fit)) .np_plot_lsq_row_recipe(fit$bws)
    job$recipe <- list(fit=.np_plot_lsq_row_recipe(reg),
                       pilot=recipe(bws[["mean.fit", exact=TRUE]]),
                       variance=recipe(bws[["scale.fit", exact=TRUE]]))
    if (!supplied && (is.null(job$recipe$pilot) || is.null(job$recipe$variance)))
      stop("automatic scale uncertainty requires both saved pilot fits", call. = FALSE)
    witness <- .np_plot_lsq_native_batch(job, original)[[1L]]
    observed.scale <- witness$scale
    observed <- witness$shift
    if (!is.finite(witness$loss) || abs(witness$loss-bws$objective) > 1e-8*(1+abs(bws$objective)))
      stop("reconstructed quantile check loss disagrees with the fitted object", call. = FALSE)
  }
  if (max(abs(observed.scale - scale)) > 1e-8 * max(1, abs(scale)))
    stop("scale-pilot reconstruction disagrees with the fitted object", call. = FALSE)
  if (pnorm(observed) <= bounds[1L] || pnorm(observed) >= bounds[2L])
    stop("observed quantile shift reached a fitted check-loss search boundary", call. = FALSE)
  job$observed <- observed
  draws <- .np_plot_lsq_shift_draws(B, job)
  raw <- draws[seq_len(m), , drop = FALSE]
  marginal <- if (identical(law, "inid")) apply(raw, 1L, sd) else sqrt(rowSums(factor^2))
  # An unordered level compared with itself is identically zero for every
  # donor sample. Require both its contrast definition and its exact zero row.
  deterministic <- rep(FALSE,m)
  if (gradients && is.factor(x[[component]]) && !is.ordered(x[[component]])) {
    deterministic <- grid[[component]] == levels(x[[component]])[1L] &
      rowSums(abs(W)) == 0 & center == 0 & child.se == 0
  }
  if (any(!is.finite(marginal) | (marginal <= 0 & !deterministic)))
    stop("fitted-shift bootstrap requires positive regression score variation", call. = FALSE)
  marginal[deterministic] <- 1
  process <- raw * (child.se / marginal) + draws[m + seq_len(m), , drop = FALSE]
  se <- apply(process, 1L, sd)
  if (any(!is.finite(se) | (se <= 0 & !deterministic)) || any(se[deterministic] != 0))
    stop("fitted-shift bootstrap requires positive joint score variation", call. = FALSE)
  map <- data.frame(row = seq_len(m), target = "quantile")
  signed <- interval != "symmetric-sd"
  rank.envelope <- interval == "rank-envelope"
  divisor <- se
  divisor[deterministic] <- 1
  limits <- if (rank.envelope) {
    tails <- .np_plot_quantile_rank_hull(process, map, alpha)
    tails$limits
  } else if (signed) {
    tails <- .np_band_tail_prepare(B, map, alpha)
    tails <- .np_band_tail_finish(.np_band_tail_update(tails, process/divisor, map, seq_len(B)))
    tails$limits
  } else {
    .np_bias_limits(abs(process/divisor),map$target,alpha)$limits
  }
  endpoints <- .np_band_rank_invert(center, if (rank.envelope) as.numeric(!deterministic) else se, limits, deterministic)
  sensitivity <- interval == "smoothing-envelope"
  allowance <- if (sensitivity)
    abs(center - unlist(lapply(pieces, "[[", "original_center"), use.names=FALSE)) else 0
  widths <- lapply(endpoints, function(v)
    cbind(lower = center - v[, 1L, 1L] + allowance,
          upper = v[, 2L, 1L] - center + allowance, center = center))
  scopes <- if (band == "all") names(widths) else band
  resolution <- .np_band_resolution(B, map$target, alpha, se > 0, scopes, signed = signed,
    simultaneous.index = if (signed) matrix(tails$kS, 1L))
  .np_band_resolution_warn(resolution)
  list(err = widths[[if (band == "all") "simultaneous" else band]],
       all.err = lapply(widths, function(x) x[, 1:2, drop = FALSE]), se = se,
       inference = list(se = se, construction = "location-scale-fitted-shift", calibration.method = interval,
         law = law, target = if (gradients) "slope of the location-scale quantile curve" else "location-scale quantile curve",
         conditioning = if (supplied) "selected bandwidth, degree and supplied scale"
           else "selected bandwidths and degree; both scale pilot fits resampled",
         settings = list(critical.components = list(shift = "common-draw profiled check loss", scale.pilot = if (is.null(job$recipe)) job$pilot else job$recipe$pilot,
                                    smoothing.sensitivity = if (sensitivity) allowance,
                                    block.length = if (law != "inid") blocklen)),
         scope = "displayed predictor grid at one fitted tau", draws = B, resolution = resolution,
         coverage.status = "experimental", grid.size = m))
}

.np_plot_lsq_shift_members <- function(bws, tau) {
  idx <- .nplsqreg_match_plot_tau(tau, bws$tau)
  members <- if (length(bws$tau) == 1L) list(bws) else bws[["tau.bws", exact = TRUE]]
  if (length(members) < max(idx))
    stop("vector nplsqreg bandwidth object lacks per-tau bandwidth state", call. = FALSE)
  if (length(bws$tau)>1L) {
    order <- bws[["fit.order",exact=TRUE]]
    if (!isTRUE(bws[["pilot.shared",exact=TRUE]]) ||
        !identical(sort(order),seq_along(members)))
      stop("cannot identify the original scale pilot for these quantile fits",call.=FALSE)
    # Subsequent fits receive the first computed scale as an argument. Only
    # the member fitted first records whether the user supplied that scale.
    owner <- members[[order[1L]]]
    if (!identical(owner[["scale.type",exact=TRUE]],"supplied")) {
      if (is.null(owner[["mean.fit",exact=TRUE]]) || is.null(owner[["scale.fit",exact=TRUE]]))
        stop("the shared quantile scale has no retained pilot fits",call.=FALSE)
      for (j in unique(idx)) {
        if (!identical(members[[j]][["scale",exact=TRUE]],owner[["scale",exact=TRUE]]))
          stop("the requested quantile does not share the recorded scale pilot",call.=FALSE)
        members[[j]][c("scale.type","mean.fit","scale.fit")] <-
          owner[c("scale.type","mean.fit","scale.fit")]
      }
    }
  }
  members[idx]
}

.np_plot_lsq_shift_panels <- function(members, x, y, grid, B, alpha, band,
                                      gradients, law, blocklen, interval = "asymmetric-sd", component=1L,
                                      method="bootstrap", gaussian.draws=NULL, wild="mammen") {
  compute <- function(bws)
    .np_plot_lsq_shift_interval(bws, x, y, grid, B, alpha, band, gradients, law, blocklen, interval,
                                component, method, gaussian.draws, wild)
  tau <- vapply(members, "[[", numeric(1L), "tau")
  result <- .np_plot_quantile_common_panels(members, tau, nrow(grid), compute)
  if (length(tau) > 1L &&
      identical(result$inference$construction, "location-scale-beta-fitted-shift") &&
      identical(members[[1L]][["reg.bws"]][["type"]], "fixed")) {
    # Each target already records its tau. The shared description must apply
    # to every displayed probability, including when the median comes first.
    result$inference$target <- "location-scale quantile curve"
    result$inference$scope <- "displayed interior predictor grid at each fitted probability separately"
  }
  result
}

# Each displayed quantile has its own target family. Replay the same primitive
# draws for different probabilities and retain the scalar construction per tau.
.np_plot_quantile_common_panels <- function(members,tau,m,compute) {
  if (length(members) == 1L) return(compute(members[[1L]]))
  saved <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(saved), add = TRUE)
  out <- lapply(members, function(member) {
    .np_rng_scope_restore(saved)
    compute(member)
  })
  labels <- .npqreg_tau_labels(tau)
  err <- array(unlist(lapply(out, "[[", "err"), use.names = FALSE),
               c(m, 3L, length(out)),
               list(NULL, colnames(out[[1L]]$err), labels))
  se <- do.call(cbind, lapply(out, "[[", "se"))
  inf <- out[[1L]]$inference
  inf$se <- se
  # The empirical rank and its resolution can differ across probabilities.
  resolution <- lapply(out, function(z) z$inference[["resolution",exact=TRUE]])
  if (all(vapply(resolution,is.data.frame,logical(1L)))) {
    inf$resolution <- do.call(rbind,Map(function(table,prob) {
      table$tau <- prob
      table
    },resolution,tau))
    rownames(inf$resolution) <- NULL
  }
  inf$settings$critical.components <- setNames(lapply(out, function(z)
    z$inference$settings$critical.components), labels)
  list(err = err, se = se, inference = inf,
       all.err = setNames(lapply(out, "[[", "all.err"), labels))
}

# Near a boundary, bounding every weight by the smallest weight inside one
# bandwidth can be too pessimistic. Verify the same .30 cap using the exact
# scalar LL Gram matrix at each training site, without retaining a hat matrix.
.np_plot_lsq_leverage <- function(x, h) {
  if (.np_plot_slope_support(x, h)) return(TRUE)
  for (t in x) {
    u <- (x - t) / h
    w <- exp(-.5 * u^2)
    second <- sum(w * u^2)
    if (!isTRUE(second > 0 && sum(w) - sum(w * u)^2 / second >= 1 / .30))
      return(FALSE)
  }
  TRUE
}

# Conservative, outcome-independent feasibility check for the existing
# iterated regression child. This predicate must never guard an explicit request.
.np_plot_lsq_scalar_support <- function(X, h) {
  x <- X[[1L]]
  n <- length(x)
  if (!is.numeric(x) || !all(is.finite(x)) || length(unique(x)) <= 6L ||
      !isTRUE(length(h) == 1L && is.finite(h) && h > 0) ||
      !.np_plot_lsq_leverage(x, h)) return(FALSE)
  if (!isTRUE(EssDee(X) > 0)) return(FALSE)
  spec <- .np_bias_resolve(np_bias_control(), X, n, 1L)
  q <- spec[["auxiliary_degree"]]
  widths <- spec[["bandwidth"]]
  if (!isTRUE(q == 5L && h <= widths[["p0"]])) return(FALSE)
  width <- min(widths[["p0"]], widths[["p1"]])
  # For any target between successive knots, each Gaussian weight
  # is at least the smaller of its two endpoint weights.
  knots <- seq(min(x), max(x), length.out = 17L)
  z <- (x - min(x)) / diff(range(x))
  M <- vapply(0:q, function(i) stats::dbinom(i, q, z), numeric(n))
  tolerance <- sqrt(.Machine$double.eps) * max(svd(M, nu = 0L, nv = 0L)$d)
  for (j in seq_len(length(knots) - 1L)) {
    d <- pmax(abs(x - knots[j]), abs(x - knots[j + 1L])) / width
    if (min(svd(M * exp(-.25 * d^2), nu = 0L, nv = 0L)$d) <= tolerance)
      return(FALSE)
  }
  # After removing six polynomial directions the remaining kernel
  # trace is at least the seventh eigenvalue. Interlace on seven sites
  # and lower-bound their Gaussian weights over the full displayed span.
  pts <- seq(min(x), max(x), length.out = q + 2L)
  sites <- vapply(pts, function(t) x[which.min(abs(x - t))], numeric(1L))
  if (anyDuplicated(sites)) return(FALSE)
  weight <- exp(-.5 * (diff(range(x)) / widths[["p0"]])^2)
  kernel <- exp(-.5 * (outer(sites, sites, "-") / widths[["operator"]])^2)
  smallest <- min(eigen(kernel, symmetric = TRUE, only.values = TRUE)$values)
  isTRUE(smallest * weight > 2e-8 * n)
}

.np_plot_lsq_auto_fixed <- function(b, args, request) {
  cl <- b[["call"]]
  if (!"delta" %in% names(cl)) return(FALSE)
  supplied <- identical(b[["scale.type"]], "supplied")
  if (supplied && "scale" %in% names(cl)) return(TRUE)
  if (supplied || is.null(request) || !identical(b[["reg.bws"]][["scaling"]], FALSE) ||
      (!is.null(args[["plot.errors.boot.num"]]) && !isTRUE(args[["plot.errors.boot.num"]] >= 2L)) || "interval" %in% request[["supplied"]] ||
      !identical(b[["delta"]], .5) || !all(is.finite(b[["scale"]])) ||
      !identical(as.numeric(b[["qdat"]]), as.numeric(b[["ydat"]])) ||
      !is.null(args[["grid.control"]]) || identical(RNGkind()[1L], "user-supplied"))
    return(FALSE)
  .np_plot_lsq_scalar_support(b[["xdat"]], b[["reg.bws"]][["bandwidth"]][["x"]])
}
