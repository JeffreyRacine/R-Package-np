# Enclose direct and reflected empirical deviation bands in the units of the
# target. All predictor coordinates use the same replication identities.
.np_plot_quantile_rank_hull <- function(process, map, alpha) {
  ids <- seq_len(ncol(process))
  state <- .np_band_rank_prepare(length(ids), map, alpha)
  state <- .np_band_rank_cutoff(.np_band_rank_update(state, process, map, ids))
  tails <- .np_band_rank_finish(.np_band_rank_update(state, process, map, ids, replay=TRUE))
  tails$limits <- .np_band_tail_symmetrize(tails$limits)
  tails
}

# The derivative of the conditional quantile is -F_x/f at its own root.
# Each pairs draw changes both the root and the two derivatives.
.np_plot_quantile_slope_rows <- function(counts, job, h) {
  n <- length(job$y)
  B <- ncol(counts)
  bracket <- seq(min(job$y), max(job$y), length.out = 65L)
  response.cdf <- switch(job$response, gaussian=pnorm,
    epanechnikov=.np_conditional_epan_cdf, uniform=function(u) punif(u,-1,1))
  response.density <- switch(job$response, gaussian=dnorm,
    epanechnikov=function(u) .75/sqrt(5)*pmax(0*u,1-u^2/5),
    uniform=function(u) .5*(abs(u)<1))
  # The public inverter brackets each fit by that sample's response range.
  # The coarse grid below is shared; each draw still needs its own support test.
  order.y <- order(job$y)
  present <- t(counts[order.y,,drop=FALSE] > 0)
  low <- job$y[order.y[max.col(present, ties.method="first")]]
  high <- job$y[order.y[max.col(present, ties.method="last")]]
  cdf.low <- response.cdf(-outer(job$y, low, "-")/h[2L])
  cdf.high <- response.cdf(-outer(job$y, high, "-")/h[2L])
  coarse <- response.cdf(outer(bracket, job$y, "-")/h[2L])
  out <- matrix(0, length(job$grid), B)
  col <- seq_len(B)
  limit <- if(is.null(job$controls)) 40L else job$controls$itmax
  # Check tighter caller tolerances in response units on the occupied sample.
  tight <- !is.null(job$controls) &&
    (job$controls$tol < 1.490116e-4 || job$controls$small < 1.490116e-5)
  if(tight) half.width <- (job$controls$tol*(high-low) + job$controls$small)/2
  for (i in seq_along(job$grid)) {
    dx <- job$x - job$grid[i]
    u.x <- dx/h[1L]
    gaussian <- job$predictor == "gaussian"
    if (gaussian) {
      weights <- counts * dnorm(u.x)
    } else if (job$predictor=="uniform" && isTRUE(job$level)) {
      # The native rectangular kernel uses strict physical-distance support.
      weights <- counts * (.5*(abs(dx)<h[1L]))
    } else {
      if (!isTRUE(job$level) && any(rowSums(counts)>0 & abs(abs(u.x)-sqrt(5)) <= 8*.Machine$double.eps))
        stop("the conditioning coordinate is at a kernel derivative boundary", call.=FALSE)
      weights <- counts * (.75/sqrt(5)*pmax(1-u.x^2/5,0))
      derivative <- .3/sqrt(5)*u.x*(abs(u.x)<sqrt(5))/h[1L]
    }
    mass <- colSums(weights)
    if (any(!is.finite(mass) | mass <= 0))
      stop("the pairs draw has no positive conditioning mass", call. = FALSE)
    weights <- sweep(weights, 2L, mass, "/")
    if (any(colSums(weights*cdf.low) >= job$tau | colSums(weights*cdf.high) <= job$tau))
      stop("a pairs draw lacks an interior quantile on its occupied response range",call.=FALSE)
    at <- coarse %*% weights
    k <- colSums(at < job$tau)
    if (any(k < 1L | k >= length(bracket)))
      stop("a quantile derivative draw lacks an interior fitted root", call. = FALSE)
    a <- at[cbind(k, col)]
    b <- at[cbind(k+1L, col)]
    lo <- bracket[k]
    hi <- bracket[k+1L]
    root <- lo + (hi-lo)*(job$tau-a)/(b-a)
    for (step in seq_len(limit)) {
      u <- sweep(matrix(-job$y, n, B), 2L, root, "+")/h[2L]
      score <- response.cdf(u)-job$tau
      discrepancy <- colSums(weights * score)
      density <- colSums(weights * response.density(u))/h[2L]
      if (any(!is.finite(density)) || any(density <= 0 & abs(discrepancy) < 1e-10))
        stop("the fitted quantile derivative needs positive response density", call. = FALSE)
      active <- abs(discrepancy) >= 1e-10
      if (tight && any(!active)) {
        jj <- which(!active)
        margin <- pmax(half.width[jj], .Machine$double.eps*abs(root[jj]))
        below <- response.cdf(sweep(u[,jj,drop=FALSE],2L,margin/h[2L],"-"))
        above <- response.cdf(sweep(u[,jj,drop=FALSE],2L,margin/h[2L],"+"))
        active[jj] <- colSums(weights[,jj,drop=FALSE]*below) > job$tau |
          colSums(weights[,jj,drop=FALSE]*above) < job$tau
      }
      if (!any(active)) break
      if (step == limit) stop("the fitted quantile derivative root did not converge", call. = FALSE)
      below <- active & discrepancy < 0
      above <- active & !below
      lo[below] <- root[below]
      hi[above] <- root[above]
      trial <- root - discrepancy/density
      bisect <- density <= 0 | !is.finite(trial) | trial <= lo | trial >= hi
      trial[bisect] <- lo[bisect]/2 + hi[bisect]/2
      root[active] <- trial[active]
    }
    if (isTRUE(job$level)) {
      out[i, ] <- root
      next
    }
    if (job$response == "uniform" && any(weights>0 & abs(abs(u)-1) <= 8*.Machine$double.eps))
      stop("the fitted quantile is at a response kernel derivative boundary",call.=FALSE)
    out[i, ] <- if (gaussian) -colSums(weights * (dx/h[1L]^2) * score)/density else
      -colSums(counts * derivative * score)/(mass*density)
  }
  out
}

.np_plot_quantile_slope_chunk <- function(size, job) {
  n <- length(job$x)
  counts <- .np_plot_lsq_counts(size, n, job$law, job$blocklen)
  2 * .np_plot_quantile_slope_rows(counts, job, job$h) -
    .np_plot_quantile_slope_rows(counts, job, sqrt(2)*job$h)
}

.np_plot_quantile_slope_draws <- function(B, job) {
  n <- length(job$x)
  .npRmpi_bootstrap_fanout_enabled(n=n, B=B, chunk.size=32L, what="quantile root bands")
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, 32L, with.seeds=FALSE)
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, function(task)
    invisible(.np_plot_lsq_counts(task$bsz, n, job$law, job$blocklen)), normal.draws=FALSE)
  worker <- function(task, job) {
    .npRmpi_bootstrap_use_task_rng(task)
    t(.np_plot_quantile_slope_chunk(task$bsz, job))
  }
  t(.npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out=length(job$grid),
    what="quantile root bands", profile.where="mpi.applyLB:quantile-root-derivatives",
    progress.label=if (isTRUE(job$level)) "Resampling fitted quantile roots" else "Resampling fitted quantile derivatives", job=job))
}

# For a GLP categorical contrast, both endpoint quantiles must be covered on
# the same event. Slice rows visit every level at a common continuous coordinate.
.np_plot_quantile_difference_band <- function(grid, component, center, process, allowance, B, alpha, band) {
  pair <- npCategoricalFirstDifferenceFrames(grid, component, "conditional quantile effect")
  levels <- grid[[component]]
  hi <- match(pair$upper[[component]], levels)
  lo <- match(pair$lower[[component]], levels)
  m <- length(center)
  if (anyNA(c(lo, hi)) || anyDuplicated(levels) ||
      any(vapply(grid[-component], function(x) length(unique(x)) != 1L, logical(1L))))
    stop("categorical quantile rank bands require the complete level slice", call.=FALSE)
  self <- hi == lo
  target <- center[hi] - center[lo]
  se <- apply(process[hi,,drop=FALSE] - process[lo,,drop=FALSE], 1L, sd)
  if (any(!is.finite(se)) || any(se[!self] <= 0))
    stop("a nonreference quantile contrast has no resampling variation", call.=FALSE)
  map <- data.frame(row=seq_len(m), target="endpoint quantile")
  joint <- .np_plot_quantile_rank_hull(process, map, alpha)
  # The marginal and Bonferroni contrasts each require two quantile endpoints.
  marginal <- .np_plot_quantile_rank_hull(process, map, alpha/2)
  limits <- list(pointwise=marginal$limits$pointwise, simultaneous=joint$limits$simultaneous,
                 bonferroni=marginal$limits$bonferroni)
  limits$bonferroni[,1L,] <- pmin(limits$bonferroni[,1L,], limits$simultaneous[,1L,])
  limits$bonferroni[,2L,] <- pmax(limits$bonferroni[,2L,], limits$simultaneous[,2L,])
  bands <- lapply(.np_band_rank_invert(center, rep(1,m), limits), function(v) {
    low <- v[hi,1L,1L] - allowance[hi] - v[lo,2L,1L] - allowance[lo]
    high <- v[hi,2L,1L] + allowance[hi] - v[lo,1L,1L] + allowance[lo]
    low[self] <- high[self] <- 0
    cbind(lower=target-low, upper=high-target, center=target)
  })
  scopes <- if (band=="all") names(bands) else band
  resolution <- .np_band_resolution(B, map$target, alpha, !self, scopes, signed=TRUE,
                                    simultaneous.index=matrix(joint$kS,1L))
  separate <- resolution$band != "simultaneous"
  resolution$nominal_tail_draws[separate] <- resolution$nominal_tail_draws[separate]/2
  resolution$order_index[separate] <- 1L + floor(resolution$nominal_tail_draws[separate])
  resolution$resolution_limited[separate] <- any(!self) & resolution$nominal_tail_draws[separate] < 1
  .np_band_resolution_warn(resolution)
  list(err=bands[[if(band=="all") "simultaneous" else band]], all.err=lapply(bands,function(z)z[,1:2,drop=FALSE]),
       se=se, inference=list(se=se, construction="joint-quantile-rank-difference", calibration.method="rank-envelope",
         law="inid", draws=B, target="categorical difference of conditional quantiles",
         scope="displayed categorical contrasts at one quantile", resolution=resolution,
         settings=list(critical.components=list(endpoint.sensitivity=allowance,upper.row=hi,lower.row=lo)),
         coverage.status="experimental"))
}

.np_plot_quantile_slope_interval <- function(bws, x, y, grid, tau, B, alpha, band, law, blocklen, level=FALSE,
  controls=list(tol=1.490116e-4, small=1.490116e-5, itmax=10000L), rank=level, component=1L, interval=NULL) {
  m <- nrow(grid)
  if (8*(as.double(nrow(x))*320 + as.double(B)*m*5) > 128*1024^2)
    stop("quantile derivative bands exceed the bounded plot workspace", call. = FALSE)
  factor.slope <- !level && ncol(x) == 1L && is.factor(x[[1L]])
  if (factor.slope || bws$type!="fixed" || bws$cxkertype=="beta" ||
      !.np_conditional_scalar_level(bws,npConditionalRegEngineSpec(bws))) {
    # Reuse the fitted inversion and its public density/derivative operator on
    # every literal donor sample. The counts and wider fits share one owner.
    recipe <- bws[c("regtype","basis","degree","bernstein.basis","cxkertype","cykertype",
                    "cxkerbound","cxkerlb","cxkerub","cykerbound","cykerlb","cykerub")]
    if (bws$regtype != "lp") recipe[c("basis", "degree", "bernstein.basis")] <- NULL
    categorical <- which(vapply(x, is.factor, logical(1L)))
    if (length(categorical)) recipe <- c(recipe, bws[c("uxkertype", "oxkertype")])
    recipe$bwtype <- bws$type
    h <- c(.npcdhat_physical_bandwidth(bws,"y"), .npcdhat_physical_bandwidth(bws,"x"))
    wide <- sqrt(2)*h
    if (length(categorical)) {
      # The selected bandwidth object uses response then predictor order.
      coord <- 1L + categorical
      factor.x <- x[[categorical]]
      wide[coord] <- 2*h[coord]
      bound <- if (is.ordered(factor.x)) 1 else 1 - 1/nlevels(factor.x)
      if (wide[coord] > bound)
        stop("the wider categorical bandwidth exceeds its fitted kernel domain", call.=FALSE)
    }
    ratio <- NULL
    if (bws$type=="fixed") {
      pilots <- list(wide)
    } else {
      wide <- ceiling(wide)
      if (any(h!=round(h) | wide<=h | wide>=nrow(x)))
        stop("wider quantile slope neighbour counts exceed the available ranks",call.=FALSE)
      pilots <- list(c(wide[1L],h[2L]), c(h[1L],wide[2L]))
      ratio <- (wide/h)^2-1
    }
    difference <- !level && !factor.slope && is.factor(x[[component]])
    job <- list(x=x, y=y, ex=grid, h=h, wide=pilots, ratio=ratio, slope=!level && !difference,
                root=level || difference, component=component,
                tau=tau, recipe=recipe, controls=controls)
    wider <- lapply(pilots,function(v) .np_plot_quantile_polynomial_bw(job,v))
    observed <- .np_plot_quantile_polynomial_correct(job,bws,wider,seq_len(nrow(x)))
    center <- observed$center
    sensitivity <- observed$allowance
    process <- .np_plot_quantile_polynomial_draws(B,job)-center
    if (difference)
      return(.np_plot_quantile_difference_band(grid, component, center, process, sensitivity, B, alpha, band))
  } else {
    job <- list(x=x[[1L]], y=y[[1L]], grid=grid[[1L]], level=level, predictor=bws$cxkertype, response=bws$cykertype, tau=tau, law=law, blocklen=blocklen, controls=controls,
              h=vapply(c("x","y"), function(k) .npcdhat_physical_bandwidth(bws,k), numeric(1L)))
    counts <- matrix(1L, nrow(x), 1L)
    main <- drop(.np_plot_quantile_slope_rows(counts, job, job$h))
    wide <- drop(.np_plot_quantile_slope_rows(counts, job, sqrt(2)*job$h))
    center <- 2*main-wide
    sensitivity <- abs(main-wide)
    process <- .np_plot_quantile_slope_draws(B, job)
    if (!is.null(interval)) return(.np_plot_quantile_root_limits(process, center, alpha, band, interval, law, blocklen, level))
    process <- process - center
  }
  se <- apply(process, 1L, sd)
  self <- rep(FALSE, m)
  if (factor.slope) {
    contrast <- npCategoricalFirstDifferenceFrames(grid, 1L, "conditional quantile effect")
    self <- contrast$upper[[1L]] == contrast$lower[[1L]]
    if (any(self) && (any(center[self] != 0 | sensitivity[self] != 0) ||
                      any(process[self,,drop=FALSE] != 0)))
      stop("the reference category must have an exact zero contrast", call.=FALSE)
  }
  if (any(!is.finite(se) | (se <= 0 & !self)) || all(self))
    stop("quantile derivative pairs bands require positive fitted slope variation", call. = FALSE)
  map <- data.frame(row=seq_len(m), target=if (level) "quantile" else "quantile slope")
  if (rank) {
    tails <- .np_plot_quantile_rank_hull(process, map, alpha)
    unit <- as.numeric(!self)
  } else {
    tails <- .np_band_tail_prepare(B, map, alpha)
    divisor <- se
    divisor[self] <- 1
    tails <- .np_band_tail_finish(.np_band_tail_update(tails, process/divisor, map, seq_len(B)))
    unit <- se
  }
  bands <- lapply(.np_band_rank_invert(center,unit,tails$limits,deterministic=self), function(v)
    cbind(lower=center-v[,1L,1L]+sensitivity, upper=v[,2L,1L]-center+sensitivity,center=center))
  scopes <- if (band == "all") names(bands) else band
  resolution <- .np_band_resolution(B, map$target, alpha, se>0, scopes, signed=TRUE,
                                    simultaneous.index=matrix(tails$kS,1L))
  .np_band_resolution_warn(resolution)
  list(err=bands[[if (band=="all") "simultaneous" else band]],
       all.err=lapply(bands, function(z) z[,1:2,drop=FALSE]),se=se,
       inference=list(se=se,construction=if (level) "conditional-quantile-refitted-roots" else "conditional-quantile-slope-pairs",
         calibration.method=if (rank) "rank-envelope" else "smoothing-envelope",law=law,draws=B,
         scope="displayed predictor grid at one quantile",target=if (level) "conditional quantile" else if (factor.slope) "conditional quantile categorical effect" else "first conditional quantile derivative",
         settings=list(critical.components=list(smoothing.sensitivity=sensitivity,
           block.length=if(law %in% c("fixed","geom")) blocklen)),
         resolution=resolution,coverage.status="experimental"))
}

.np_plot_quantile_root_eligible <- function(bws, tau) {
  inherits(bws, "condbandwidth") && !inherits(bws, "lsqregressionbandwidth") &&
    is.numeric(tau) && length(tau) == 1L && isTRUE(tau == .5) &&
    identical(bws$type, "fixed") && isTRUE(bws$xndim == 1L && bws$xncon == 1L) &&
    isTRUE(bws$yndim == 1L && bws$yncon == 1L) &&
    identical(bws$cxkertype, "gaussian") && identical(bws$cykertype, "gaussian") &&
    isTRUE(bws$cxkerorder == 2L && bws$cykerorder == 2L) &&
    identical(bws$cxkerbound, "none") && identical(bws$cykerbound, "none") &&
    .np_conditional_scalar_level(bws, npConditionalRegEngineSpec(bws))
}

# Raw empirical limits use the same predictor-grid family on every resample.
.np_plot_quantile_root_limits <- function(curves, center, alpha, band, interval, law, blocklen, level) {
  target <- if (level) "conditional median" else "first conditional median derivative"
  B <- ncol(curves)
  m <- nrow(curves)
  scopes <- if (band == "all") c("pointwise","simultaneous","bonferroni") else band
  if (interval == "sd") {
    fit <- .np_plot_structural_boot_bounds(t(curves), center, band, "symmetric-sd", alpha)
    bounds <- fit$bands
    se <- fit$se
    resolution <- fit$resolution
  } else {
    ids <- seq_len(B)
    map <- data.frame(row = seq_len(m), target = target)
    state <- .np_band_rank_prepare(B, map, alpha)
    state <- .np_band_rank_update(state, curves, map, ids)
    joint <- "simultaneous" %in% scopes
    if (joint) {
      state <- .np_band_rank_cutoff(state)
      state <- .np_band_rank_update(state, curves, map, ids, replay = TRUE)
    }
    limits <- list(pointwise=state$point, simultaneous=state$sim, bonferroni=state$bonf)
    bounds <- lapply(limits[scopes], matrix, nrow=m, ncol=2L)
    se <- apply(curves, 1L, stats::sd)
    resolution <- .np_band_resolution(B, map$target, alpha, se > 0, scopes, signed=TRUE,
                                      simultaneous.index=if (joint) matrix(state$kS, 1L))
  }
  .np_band_resolution_warn(resolution)
  widths <- lapply(bounds, function(b) cbind(lower=center-b[,1L], upper=b[,2L]-center))
  list(err=cbind(widths[[if (band == "all") "simultaneous" else band]], center=center),
       all.err=widths, se=se,
       inference=list(se=se, construction=if (level) "conditional-median-refitted-roots" else "conditional-median-refitted-derivatives",
         calibration.method=interval,
         law=law, draws=B, target=target, scope="displayed predictor grid at one quantile",
         settings=list(critical.components=list(block.length=if(law %in% c("fixed","geom")) blocklen)),
         resolution=resolution, coverage.status="experimental"))
}
