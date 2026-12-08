# For these fixed-bandwidth marginal estimators the correction is linear in the
# empirical measure. Resampling a whole corrected donor row is an exact refit.
.np_marginal_draw_eligible <- function(bws) {
  !is.null(bws) && isTRUE(bws[["ndim"]] == 1L) && isTRUE(bws[["ncon"]] == 1L) &&
    identical(bws[["type"]], "fixed") && identical(bws[["ckertype"]], "gaussian") &&
    isTRUE(bws[["ckerorder"]] == 2L) && identical(bws[["ckerbound"]], "none")
}

.np_marginal_draw_prepare <- function(bws, x, method, bootstrap, calibration, blocklen,
                                      automatic, density) {
  state <- if (density) .np_udens_bc_prepare(bws, x) else .np_udist_bc_prepare(bws, x)
  state$plot.construction <- "corrected-donor"
  state$plot.calibration <- sub("^donor-", "", calibration)
  state$plot.law <- if (method == "asymptotic") "gaussian" else bootstrap
  if (state$plot.law %in% c("fixed", "geom")) {
    block <- .np_udist_bc_block_request(x, state$plot.law, blocklen)
    block$automatic <- isTRUE(automatic) || is.null(blocklen)
    if (isTRUE(automatic)) block$source <- "b.star(xdat, round=TRUE)[1,1]"
    state$plot.block.automatic <- block$automatic
    state$plot.block.selection <- block
  }
  state
}

.np_marginal_draw_inference <- function(state, grid, alpha, B, band, density) {
  n <- state$n
  m <- nrow(grid)
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  interval <- state$plot.calibration
  law <- state$plot.law
  block <- state$plot.block.selection
  tile <- max(1L, min(25L, floor(2^20 / max(n, B))))
  contribution <- if (density) .np_udens_bc_contribution else .np_udist_bc_rows
  original <- numeric(m)
  rows <- function(ii) {
    part <- contribution(state, grid[ii, , drop = FALSE])
    original[ii] <<- part$original.center
    part
  }
  if (interval %in% c("sd", "smoothed-sd")) {
    # Gaussian errors use the analytic row norm. Resampling uses the observed
    # SD of each full corrected empirical statistic with its actual law.
    z <- if (law == "gaussian")
      .np_plot_joint_scale(n, m, rows, law, B, alpha, band, tile = tile) else
      .np_plot_joint_resample(n, m, rows, law, block$length, B, alpha, band, "sd", tile = tile)
    if (interval == "smoothed-sd") {
      scale <- .np_density_smoothed_sd(state, grid, tile)
      z$all.err <- lapply(z$all.err, function(width) width * (scale/z$se))
      z$se <- scale
    }
    center <- z$err[, "center"]
    limits <- lapply(z$all.err, function(width)
      array(c(center-width[,1L], center+width[,2L]), c(m,2L,1L)))
    se <- z$se
    draws <- z$draws
    resolution <- z$resolution
  } else {
    map <- data.frame(row = seq_len(m), target = if (density) "density" else "cdf")
    rank <- .np_band_rank_prepare(B, map, alpha)
    tiles <- split(seq_len(m), ceiling(seq_len(m)/tile))
    joint <- "simultaneous" %in% scopes
    replay <- joint && length(tiles) > 1L
    seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
    .np_bias_replay_check(law, block$length, length(tiles) > 1L, seed = seed)
    end <- NULL
    center <- se <- numeric(m)
    for (pass in seq_len(if (replay) 2L else 1L)) {
      for (ii in tiles) {
        part <- rows(ii)
        sim <- .np_bias_stream(seed, .np_bias_process_draws(part$factor, B, law, block$length))
        if (!is.null(end) && !identical(end, sim$end))
          stop("Corrected marginal rows consumed different resamples.", call. = FALSE)
        end <- sim$end
        curves <- part$center + sim$value
        if (pass == 1L) {
          center[ii] <- part$center
          se[ii] <- .np_plot_bootstrap_col_sds(t(sim$value))
        }
        rank <- .np_band_rank_update(rank, curves, map[ii,,drop=FALSE], seq_len(B), replay=pass==2L)
        .np_plot_progress_notify(stage="Resampling corrected marginal estimates", done=(pass-1L)*m+max(ii),
                                 total=if (replay) 2L*m else m, unit="grid")
      }
      if (pass == 1L && joint) {
        rank <- .np_band_rank_cutoff(rank)
        if (!replay) rank <- .np_band_rank_update(rank, curves, map, seq_len(B), replay=TRUE)
      }
    }
    assign(".Random.seed", end, .GlobalEnv)
    limits <- list(pointwise=rank$point, simultaneous=rank$sim, bonferroni=rank$bonf)[scopes]
    draws <- B
    resolution <- .np_band_resolution(B, map$target, alpha, se > 0, scopes, signed=TRUE,
                                      simultaneous.index=if (joint) matrix(rank$kS,1L))
  }
  list(original.center=original, center=unname(center), se=se, bands=limits, intervals=limits,
       correction="corrected-donor", construction=paste0("donor-", interval), law=law,
       calibration.method=interval, draws=draws, resolution=resolution,
       studentization=switch(interval, sd="Coordinate SD of the corrected donor process",
                             `smoothed-sd`="Smoothed corrected-donor population SD at the fitted bandwidth. Simulated critical values use the empirical standardized process."),
       settings=list(primary=interval, block.selection=block))
}
