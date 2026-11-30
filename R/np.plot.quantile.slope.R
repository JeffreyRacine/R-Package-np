# The derivative of the conditional quantile is -F_x/f at its own root.
# Each pairs draw changes both the root and the two derivatives.
.np_plot_quantile_slope_rows <- function(counts, job, h) {
  n <- length(job$y)
  B <- ncol(counts)
  bracket <- seq(min(job$y), max(job$y), length.out = 65L)
  coarse <- pnorm(outer(bracket, job$y, "-")/h[2L])
  out <- matrix(0, length(job$grid), B)
  col <- seq_len(B)
  for (i in seq_along(job$grid)) {
    dx <- job$x - job$grid[i]
    weights <- counts * dnorm(dx/h[1L])
    mass <- colSums(weights)
    if (any(!is.finite(mass) | mass <= 0))
      stop("the pairs draw has no positive conditioning mass", call. = FALSE)
    weights <- sweep(weights, 2L, mass, "/")
    at <- coarse %*% weights
    k <- colSums(at < job$tau)
    if (any(k < 1L | k >= length(bracket)))
      stop("a quantile derivative draw lacks an interior fitted root", call. = FALSE)
    a <- at[cbind(k, col)]
    b <- at[cbind(k+1L, col)]
    lo <- bracket[k]
    hi <- bracket[k+1L]
    root <- lo + (hi-lo)*(job$tau-a)/(b-a)
    for (step in seq_len(40L)) {
      u <- sweep(matrix(-job$y, n, B), 2L, root, "+")/h[2L]
      score <- pnorm(u)-job$tau
      discrepancy <- colSums(weights * score)
      density <- colSums(weights * dnorm(u))/h[2L]
      if (any(!is.finite(density) | density <= 0))
        stop("the fitted quantile derivative needs positive response density", call. = FALSE)
      active <- abs(discrepancy) >= 1e-10
      if (!any(active)) break
      if (step == 40L) stop("the fitted quantile derivative root did not converge", call. = FALSE)
      below <- active & discrepancy < 0
      above <- active & !below
      lo[below] <- root[below]
      hi[above] <- root[above]
      trial <- root - discrepancy/density
      bisect <- !is.finite(trial) | trial <= lo | trial >= hi
      trial[bisect] <- lo[bisect]/2 + hi[bisect]/2
      root[active] <- trial[active]
    }
    out[i, ] <- -colSums(weights * (dx/h[1L]^2) * score)/density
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
  .npRmpi_bootstrap_fanout_enabled(n=n, B=B, chunk.size=32L, what="quantile derivative bands")
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, 32L, with.seeds=FALSE)
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, function(task)
    invisible(.np_plot_lsq_counts(task$bsz, n, job$law, job$blocklen)), normal.draws=FALSE)
  worker <- function(task, job) {
    .npRmpi_bootstrap_use_task_rng(task)
    t(.np_plot_quantile_slope_chunk(task$bsz, job))
  }
  t(.npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out=length(job$grid),
    what="quantile derivative bands", profile.where="mpi.applyLB:quantile-root-derivatives",
    progress.label="Resampling fitted quantile derivatives", job=job))
}

.np_plot_quantile_slope_interval <- function(bws, x, y, grid, tau, B, alpha, band, law, blocklen) {
  m <- nrow(grid)
  if (8*(as.double(nrow(x))*320 + as.double(B)*m*5) > 128*1024^2)
    stop("quantile derivative bands exceed the bounded plot workspace", call. = FALSE)
  job <- list(x=x[[1L]], y=y[[1L]], grid=grid[[1L]], tau=tau, law=law, blocklen=blocklen,
              h=vapply(c("x","y"), function(k) .npcdhat_physical_bandwidth(bws,k), numeric(1L)))
  counts <- matrix(1L, nrow(x), 1L)
  main <- drop(.np_plot_quantile_slope_rows(counts, job, job$h))
  wide <- drop(.np_plot_quantile_slope_rows(counts, job, sqrt(2)*job$h))
  center <- 2*main-wide
  sensitivity <- abs(main-wide)
  process <- .np_plot_quantile_slope_draws(B, job) - center
  se <- apply(process, 1L, sd)
  if (any(!is.finite(se) | se <= 0))
    stop("quantile derivative pairs bands require positive fitted slope variation", call. = FALSE)
  map <- data.frame(row=seq_len(m),target="quantile slope")
  tails <- .np_band_tail_prepare(B, map, alpha)
  tails <- .np_band_tail_finish(.np_band_tail_update(tails, process/se, map, seq_len(B)))
  bands <- lapply(.np_band_rank_invert(center,se,tails$limits), function(v)
    cbind(lower=center-v[,1L,1L]+sensitivity, upper=v[,2L,1L]-center+sensitivity,center=center))
  scopes <- if (band == "all") names(bands) else band
  resolution <- .np_band_resolution(B, map$target, alpha, se>0, scopes, signed=TRUE,
                                    simultaneous.index=matrix(tails$kS,1L))
  .np_band_resolution_warn(resolution)
  list(err=bands[[if (band=="all") "simultaneous" else band]],
       all.err=lapply(bands, function(z) z[,1:2,drop=FALSE]),se=se,
       inference=list(se=se,construction="conditional-quantile-slope-pairs",
         calibration.method="smoothing-envelope",law=law,draws=B,
         scope="displayed predictor grid at one quantile",target="first conditional quantile derivative",
         settings=list(critical.components=list(smoothing.sensitivity=sensitivity)),
         resolution=resolution,coverage.status="experimental"))
}
