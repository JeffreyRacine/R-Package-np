# Explicit intervals for the fixed-predictor, random-response experiment.
# Generate the same logical draws on every target tile. The rank reducer sees
# the corrected curve itself, before any subtraction of the generating target.
.np_conditional_lp_draw_intervals <- function(bws, x, y, ex, ey, cdf, pilot, B,
                                               alpha, band, interval) {
  m <- nrow(ex)
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  percentile <- identical(interval, "percentile")
  joint <- "simultaneous" %in% scopes
  map <- data.frame(row = seq_len(m), target = if (cdf) "cdf" else "density")
  ids <- seq_len(B)
  state <- if (percentile) .np_band_rank_prepare(B, map, alpha)
  scope <- .np_rng_scope_capture()
  start <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check("gaussian", NULL, TRUE, seed = start)
  end <- NULL
  original <- center <- se <- root.mean <- numeric(m)
  maxima <- numeric(B)
  # Bound the site-by-draw array, kernel rows and the donor-by-draw tasks.
  tile.size <- max(1L, min(64L, floor(32 * 1024^2 / (8 * B))))
  tiles <- split(seq_len(m), ceiling(seq_len(m) / tile.size))
  batch <- 128L * max(1L, min(8L, floor(64 * 1024^2 / (8 * 4 * 128 * nrow(x)))))
  columns <- split(ids, ceiling(ids / batch))
  replay <- percentile && joint && length(tiles) > 1L
  for (pass in seq_len(if (replay) 2L else 1L)) {
    for (rows in tiles) {
      prep <- .np_conditional_lp_prepare(bws, x, y, ex[rows,,drop=FALSE],
                                         ey[rows,,drop=FALSE], cdf, pilot)
      .np_rng_scope_state(scope, start)
      curves <- matrix(NA_real_, length(rows), B)
      for (cols in columns) {
        curves[,cols] <- .np_conditional_dispatch(.np_conditional_tasks(prep$z, length(cols)),
                                                   prep$plan, "lp-response", length(rows))
      }
      after <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
      if (!is.null(end) && !identical(after, end))
        stop("Conditional-response target tiles consumed different draws.", call. = FALSE)
      end <- after
      if (pass == 1L) {
        original[rows] <- prep$original
        center[rows] <- prep$center
        se[rows] <- apply(curves, 1L, stats::sd)
        root.mean[rows] <- rowMeans(curves) - prep$target
        if (any(!is.finite(se[rows])))
          stop("Nonfinite corrected conditional-response draw.", call. = FALSE)
        if (!percentile && joint) {
          if (any(se[rows] <= 0))
            stop("Conditional-response joint SD requires positive coordinate scales.", call. = FALSE)
          maxima <- pmax(maxima, apply(abs((curves - prep$target) / se[rows]), 2L, max))
        }
      }
      if (percentile)
        state <- .np_band_rank_update(state, curves, map[rows,,drop=FALSE], ids, replay = pass == 2L)
    }
    if (pass == 1L && percentile && joint) {
      state <- .np_band_rank_cutoff(state)
      if (!replay) state <- .np_band_rank_update(state, curves, map, ids, replay=TRUE)
    }
  }
  if (percentile) {
    limits <- list(pointwise=state$point, bonferroni=state$bonf, simultaneous=state$sim)
    bands <- lapply(limits[scopes], function(v) matrix(v[,,1L], m, 2L, dimnames=list(NULL,c("lower","upper"))))
    order <- c(pointwise=state$kP, bonferroni=state$kB, simultaneous=state$kS)
    description <- c(pointwise="marginal empirical ranks of corrected conditional-response curves",
      simultaneous="joint inclusive ranks of corrected conditional-response curves",
      bonferroni="Bonferroni empirical ranks of corrected conditional-response curves")
    limited <- order[scopes] == 1L
    critical <- NULL
  } else {
    order <- c(pointwise=NA_integer_, bonferroni=NA_integer_, simultaneous=ceiling(B*(1-alpha)))
    critical <- c(pointwise=stats::qnorm(alpha / 2, lower.tail=FALSE),
      bonferroni=stats::qnorm(alpha / (2*m), lower.tail=FALSE),
      simultaneous=if (joint) unname(stats::quantile(maxima, 1-alpha, type=1L)) else NA_real_)
    bands <- lapply(as.list(critical[scopes]), function(cut) cbind(lower=center-cut*se, upper=center+cut*se))
    description <- c(pointwise="normal critical value times corrected conditional-response SD",
      simultaneous="finite-grid maximum of absolute generating-target errors divided by corrected response SD",
      bonferroni="Bonferroni normal critical value times corrected conditional-response SD")
    limited <- scopes == "simultaneous" & B*alpha < 1
  }
  resolution <- data.frame(band=scopes, family.size=m, B=B, order.index=unname(order[scopes]),
    limited=as.logical(limited), endpoint=unname(description[scopes]))
  list(original=original, center=center, se=se, scale=se, root_mean=root.mean, bands=bands, B=B,
       correction="lp-response", law="conditional-pilot", calibration=interval, grid=data.frame(x=ex[[1L]],y=ey[[1L]]),
       resolution=resolution, resolution.limited=any(limited), critical=if (!percentile && joint) unname(critical["simultaneous"]),
       endpoint.construction=if (length(scopes)==1L) unname(description[scopes]) else "conditional-response intervals by scope",
       studentization=if (!percentile) "coordinate SD of corrected conditional-response draws",
       pilot.bandwidth=pilot, alpha=alpha, construction=if (percentile) "lp-response-direct-ranks" else "lp-response-coordinate-sd")
}
