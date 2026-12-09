# Keep the fitted bandwidth semantics when admitting a corrected process.
.np_plot_structural_continuous <- function(bws) {
  supported <- function(k) {
    isTRUE(k[["ncon"]] > 0L) &&
      isTRUE(k[["type"]] %in% c("fixed", "generalized_nn", "adaptive_nn")) &&
      isTRUE(k[["ckertype"]] %in% c("gaussian", "epanechnikov", "uniform")) &&
      isTRUE(k[["ckerbound"]] %in% c("none", "fixed", "range"))
  }
  if (inherits(bws, "scbandwidth")) return(supported(bws))
  inherits(bws, "plbandwidth") && !inherits(bws, "pljointbandwidth") &&
    all(vapply(bws[["bw"]], supported, TRUE))
}

.np_plot_structural_request <- function(bws, dots) {
  if (isTRUE(attr(bws, "np.plot.shape.affine", exact = TRUE))) return(FALSE)
  center <- .np_plot_data_field(dots, "center", dots[["plot.errors.center"]])
  errors <- .np_plot_data_field(dots, "errors", dots[["plot.errors.method"]])
  if (!identical(center, "bias-corrected") || !isTRUE(errors %in% c("asymptotic","bootstrap")))
    return(FALSE)
  if (inherits(bws, "scbandwidth")) {
    # Without separate modifiers only the conditional mean is identified.
    if (is.null(bws[["zdati"]]) && (isTRUE(dots[["coef"]]) || isTRUE(dots[["gradients"]])))
      return(FALSE)
    child <- bws
  } else {
    if (isTRUE(dots[["gradients"]])) return(FALSE)
    if (inherits(bws, "pljointbandwidth")) child <- bws[["smoother"]]
    else if (inherits(bws, "plbandwidth")) child <- bws[["bw"]][[1L]]
    else return(FALSE)
  }
  if (isTRUE(child[["ncon"]] == 0L)) return(identical(child[["type"]], "fixed"))
  inherits(bws, "pljointbandwidth") || .np_plot_structural_continuous(bws)
}

.np_plot_structural_calibration <- function(dots, band) {
  if (band == "pmzsd") return("normal-sd")
  selection <- attr(dots, "np.family.interval", exact = TRUE)
  if (isTRUE(selection[["structural.sd"]])) return("symmetric-sd")
  .np_plot_data_field(selection, "interval", "asymmetric-sd")
}

.np_plot_structural_gaussian <- function(process, alpha, band, draws) {
  factor <- sweep(process$rows, 2L, process$residual, "*")
  se <- sqrt(rowSums(factor^2))
  if (any(!is.finite(se)) || any(se <= 0))
    stop("structural plot covariance requires positive residual variation", call. = FALSE)
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  if (!all(scopes %in% c("pointwise","simultaneous","bonferroni")))
    stop("unsupported structural Gaussian interval scope", call. = FALSE)
  multiplier <- NULL
  if ("simultaneous" %in% scopes)
    multiplier <- .np_plot_gaussian_factor_calibrate(factor, alpha, draws)
  endpoints <- lapply(scopes, function(scope) {
    critical <- switch(scope, pointwise = stats::qnorm(alpha/2,lower.tail=FALSE),
      simultaneous = multiplier$critical,
      bonferroni = stats::qnorm(alpha/(2*length(se)),lower.tail=FALSE))
    cbind(lower=process$center-critical*se, upper=process$center+critical*se)
  })
  list(center = process$center, se = se, bands = setNames(endpoints, scopes),
       settings = list(
         calibration.method = if (is.null(multiplier)) "normal-quantile" else "Gaussian maximum and normal quantiles",
         draws = if (!is.null(multiplier)) as.integer(draws),
         critical = if (!is.null(multiplier)) multiplier$critical,
         coverage.status = "experimental under correct specification"))
}

# Reuse the primary multipliers for a second variance calculation. The
# primary calculation owns the caller-visible stream, including on error.
.np_plot_structural_same_draws <- function(expr) {
  state <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(state))
  force(expr)
}

.np_plot_structural_hull <- function(primary, reference, reflect.at = NULL) {
  stopifnot(identical(names(primary), names(reference)))
  for (key in names(primary)) {
    a <- primary[[key]]
    b <- reference[[key]]
    stopifnot(identical(dim(a), dim(b)))
    # A variance alone has no observed residual sign. Include the reflection
    # of its two wild tails so reversing the response reverses the endpoints.
    if (!is.null(reflect.at)) {
      stopifnot(length(reflect.at) == nrow(b))
      radius <- pmax(reflect.at - b[, 1L], b[, 2L] - reflect.at)
      b[, 1L] <- reflect.at - radius
      b[, 2L] <- reflect.at + radius
    }
    primary[[key]] <- cbind(lower = pmin(a[, 1L], b[, 1L]),
                            upper = pmax(a[, 2L], b[, 2L]))
  }
  primary
}

.np_plot_structural_wild_limits <- function(process, indices, request, wild, interval) {
  n <- ncol(process$rows)
  increments <- .np_wild_boot_t(process$rows, numeric(n), process$residual, request$B, wild)
  lapply(indices, function(at) {
    center <- process$center[at]
    draws <- sweep(increments[, at, drop = FALSE], 2L, center, "+")
    .np_plot_structural_boot_bounds(draws, center, if (request$band == "pmzsd") "pointwise" else request$band,
                                    interval, request$alpha)
  })
}

.np_plot_structural_run <- function(bws, dots, seed) {
  smooth <- inherits(bws, "scbandwidth")
  engine <- if (smooth) .np_plot_scbandwidth_engine else .np_plot_plbandwidth_engine
  request <- .np_plot_data_request(dots, engine)
  bootstrap <- request$errors == "bootstrap"
  if (bootstrap && !request$bootstrap %in% c("wild","inid","fixed","geom"))
    stop("unsupported bootstrap law for structural coefficient bands", call. = FALSE)
  band <- if (request$band == "pmzsd") "pointwise" else request$band
  if (!is.null(dots[["gaussian.draws"]]) && (bootstrap || !band %in% c("simultaneous", "all")))
    stop("gaussian.draws requires asymptotic simultaneous or all bands", call. = FALSE)
  capture <- new.env(parent = emptyenv())
  overall <- smooth && !is.null(bws[["bw.fitted"]])
  if (overall)
    warning("Grid inference uses the noniterated smooth-coefficient fit at the overall bandwidth. Component-specific backfitting applies only at training observations.",
            call. = FALSE)
  raw <- .np_plot_structural_raw(bws, dots, engine, capture)
  gradient <- isTRUE(dots[["gradients"]])
  j <- .np_plot_match_coef_index(.np_plot_data_field(dots, "coef.index", 1L))
  if (gradient && !is.numeric(capture$x[[j]]))
    stop("the structural gradient requires a numeric linear covariate", call. = FALSE)
  component <- if (isTRUE(dots[["coef"]])) j - 1L else if (gradient) j
  coefficient.bars <- !smooth && isTRUE(dots[["coef"]])
  if (coefficient.bars) {
    component <- seq_along(raw$coefficients)
    # Common slopes are independent of the displayed conditioning coordinate.
    ex <- capture$x[rep.int(1L, length(component)), , drop = FALSE]
    ez <- capture$z[rep.int(1L, length(component)), , drop = FALSE]
    indices <- list(component)
  } else {
    grids <- lapply(raw, .np_plot_data_grid, family = if (smooth) "npscoef" else "npplreg")
    frames <- lapply(grids, "[[", "grid")
    combined <- do.call(rbind, frames)
    ex <- combined[grids[[1L]]$roles == "X"]
    ez <- if (smooth && is.null(bws[["zdati"]])) ex else combined[grids[[1L]]$roles == "Z"]
    indices <- split(seq_len(nrow(combined)), rep(seq_along(frames), vapply(frames, nrow, 1L)))
  }
  continuous <- any(vapply(capture$z, is.numeric, TRUE))
  known <- identical(capture$joint.fit$inference$variance.method, "supplied variances")
  selection <- attr(dots, "np.family.interval", exact = TRUE)
  pool <- continuous && !known && !coefficient.bars && (!smooth || !is.null(bws[["zdati"]])) &&
    is.null(selection$interval) && request$band != "pmzsd" &&
    (!bootstrap || request$bootstrap == "wild")
  if (continuous && smooth) {
    process <- .np_plot_scoef_corrected_process(bws, capture$x, capture$z, capture$y,
      ex, ez, component, pool = pool)
    construction <- if (is.null(bws[["zdati"]])) "polynomial mean pilot with shared modifiers" else
      "within-stratum polynomial pilot for the varying-coefficient model"
    scale <- "pilot HC3"
  } else if (continuous && !is.null(capture$joint.fit)) {
    process <- .np_plot_joint_corrected_process(capture$joint.fit, ex, ez, coefficient.bars, pool = pool)
    construction <- "within-stratum polynomial pilot with the joint occurrence-deleted slope"
    scale <- "pilot HC3"
  } else if (continuous) {
    process <- .np_plot_plreg_corrected_process(bws, capture$x, capture$z, capture$y,
      ex, ez, slope = coefficient.bars, pool = pool)
    construction <- "within-stratum polynomial pilot with a common profiled slope"
    scale <- "pilot HC3"
  } else {
    process <- .np_plot_semiparametric_cells(capture$x, capture$z, capture$y,
      ex, ez, component, common.slope = !smooth,
      retain.design = bootstrap && request$bootstrap != "wild",
      estimated.variance = !known && (!bootstrap || request$bootstrap == "wild"))
    construction <- if (smooth) "within-cell linear regression" else
      "within-cell intercepts and a common slope"
    scale <- "HC2"
  }
  if (known) {
    if (bootstrap)
      stop("joint corrected bootstrap with supplied observation variances is unavailable", call. = FALSE)
    if (!continuous) process$residual <- sqrt(rep_len(capture$joint.fit$inference$variance, length(capture$y)))
  }
  display <- attr(raw, "np_plot_display", exact = TRUE)
  if (bootstrap) {
    interval <- .np_plot_structural_calibration(dots, request$band)
    law <- request$bootstrap
    wild <- .np_plot_data_field(dots, "plot.errors.boot.wild", "mammen")
    block <- if (law %in% c("fixed", "geom"))
      .np_bias_block_selection(capture$y - process$fitted, law, dots[["plot.errors.boot.blocklen"]])
    if (law == "wild") {
      if (continuous) {
        if (pool) {
          reference <- list(center = process$center, rows = process$rows, residual = process$pooled)
          extra <- .np_plot_structural_same_draws(
            .np_plot_structural_wild_limits(reference, indices, request, wild, interval))
        }
        if (smooth && identical(interval, "percentile") && identical(wild, "mammen") &&
            !overall && is.null(component) && length(indices) == 2L &&
            !is.null(bws[["zdati"]]) && identical(bws[["type"]], "fixed") &&
            identical(bws[["ckertype"]], "gaussian") && isTRUE(bws[["ckerorder"]] == 2L) &&
            identical(bws[["ckerbound"]], "none") && ncol(capture$x) == 1L &&
            ncol(capture$z) == 1L && is.numeric(capture$x[[1L]]) &&
            is.numeric(capture$z[[1L]]) && length(process$residual) >= 3L &&
            stats::sd(capture$x[[1L]]) > 0 && stats::sd(capture$z[[1L]]) > 0) {
          process$residual <- .np_plot_scoef_wild_rms(capture$x[[1L]], capture$z[[1L]], process$residual)
          scale <- paste("signed pilot HC3 with local RMS over",
                         ceiling(sqrt(length(process$residual))), "other training observations")
        }
        primary <- .np_plot_structural_wild_limits(process, indices, request, wild, interval)
      } else draws <- .np_wild_boot_t(process$rows, process$fitted, process$residual, request$B, wild)
    } else if (continuous) {
      source <- if (is.null(capture$joint.fit)) bws else capture$joint.fit$bws
      spec <- .np_plot_structural_pairs_spec(source, capture$x, capture$z, capture$y,
                                             ex, ez, component, coefficient.bars, process$setup)
      draws <- .np_plot_structural_refit_draws(nrow(capture$x), nrow(ez), request$B, law, block$length,
        .np_plot_structural_pairs_chunk, list(s = spec), "Refitting paired structural curves")
    } else {
      draws <- .np_plot_cell_pairs_draws(process$design, request$B, law, block$length)
    }
    display$resampling <- list(law = law, block_length = block$length,
      wild_multiplier = if (law == "wild") wild)
  }
  # Keep the actual tuning once per inference record, without retaining
  # training data, fit calls or the projection operators in a saved plot.
  pilot <- NULL
  if (continuous) {
    setup <- process$setup
    widths <- do.call(rbind, lapply(setup$pilots, "[[", "bw"))
    colnames(widths) <- setup$strata$column
    pilot <- list(model = sprintf("fixed Gaussian GLP degree %d by observed stratum",
                                  setup$pilots[[1L]][["degree"]][1L]),
                  bandwidth = widths)
  }
  diagnostics <- vector("list", length(indices))
  common <- display$common_ylim
  field <- if (gradient) "gradient.bias.corrected" else "bias.corrected"
  for (i in seq_along(indices)) {
    at <- indices[[i]]
    panel <- list(center = process$center[at], rows = process$rows[at, , drop = FALSE],
                  residual = process$residual)
    if (bootstrap) {
      inf <- if (continuous && law == "wild") primary[[i]] else
        .np_plot_structural_boot_bounds(draws[, at, drop = FALSE], panel$center,
                                        band, interval, request$alpha)
      if (pool) companion <- extra[[i]]
      inf$settings <- list(
        calibration.method = interval, law = law, draws = request$B,
        studentization = if (law == "wild") paste("structural", scale, "wild residuals") else
          if (continuous) "paired main and pilot refits" else "refitted paired frequencies",
        coverage.status = if (interval == "normal-sd") "normal-SD variability" else "experimental")
    } else {
      if (pool) {
        reference <- panel
        reference$residual <- process$pooled
        companion <- .np_plot_structural_same_draws(
          .np_plot_structural_gaussian(reference, request$alpha, band, request$gaussian_draws))
      }
      inf <- .np_plot_structural_gaussian(panel, request$alpha, band, request$gaussian_draws)
    }
    if (pool) {
      inf$bands <- .np_plot_structural_hull(inf$bands, companion$bands,
                                            if (bootstrap) inf$center)
      inf$settings$endpoint.construction <- paste(
        "outer limits across pilot HC3 and symmetric within-stratum residual variance limits",
        "adjusted for residual-row norms; standard errors refer to HC3")
      inf$variance.reference <- list(se = companion$se, critical = companion$settings$critical)
    }
    diagnostics[i] <- list(inf$resolution)
    if (isTRUE(selection[["structural.sd"]])) {
      inf$settings$calibration.method <- "sd"
      inf$settings$endpoint.construction <- "Critical value times the primary corrected structural sampling SD"
    }
    inf$structural.band <- TRUE
    inf$structural.pilot <- pilot
    inf$settings$conditioning <- if (overall)
      "noniterated grid fit at the fixed overall bandwidth" else
      "fitted tuning held fixed on the displayed grid"
    inf$settings$construction <- construction
    if (!bootstrap) inf$settings$studentization <- if (known) "supplied variances" else
      paste("structural", scale, "residual sandwich")
    if (!is.null(capture$provenance)) inf$tuning.provenance <- capture$provenance
    if (request$band == "pmzsd") names(inf$bands) <- "pmzsd"
    if (coefficient.bars) {
      raw$structural.coefficients <- inf$center
      raw$coefficient.stderr <- inf$se
      raw$family.endpoints <- inf$bands
      raw$inference <- inf
      raw$inference$settings$scope <- "displayed common slopes"
      raw$inference$settings$block_length <- if (bootstrap) block$length
      break
    }
    raw[[i]][[field]] <- inf$center
    if (!is.null(raw[[i]][[".plot_rows"]]))
      raw[[i]][[".plot_rows"]]$corrected <- inf$center
    raw[[i]]$inference <- inf
    if (!is.null(common)) common <- range(common, inf$center, unlist(inf$bands), finite = TRUE)
  }
  .np_band_resolution_warn(unique(do.call(rbind, diagnostics)))
  display$common_ylim <- common
  if (isTRUE(selection[["structural.sd"]])) {
    display$caption <- list(band = request$band, construction = "structural-sd",
                            suppressed = "sub" %in% names(dots))
  } else if (!"sub" %in% names(dots)) {
    display$caption <- list(band = request$band, construction = NULL)
  }
  attr(raw, "np_plot_display") <- display
  .np_plot_structural_finish(raw, bws, dots, engine, seed)
}

.np_plot_structural_raw <- function(bws, dots, engine, capture) {
  lifted <- dots
  lifted$.np.structural.training <- capture
  lifted$plot.behavior <- "data"
  lifted$plot.errors.method <- "none"
  lifted$plot.errors.center <- "estimate"
  lifted$plot.errors.type <- NULL
  lifted$gaussian.draws <- NULL
  lifted[startsWith(names(lifted), "plot.errors.boot.")] <- NULL
  do.call(engine, .np_plot_literal_labels(c(list(bws = bws), lifted)))
}

.np_plot_structural_finish <- function(raw, bws, dots, engine, seed) {
  saved.options <- dots
  saved.options$plot.behavior <- "data"
  result <- .np_plot_data_finish(raw, bws, saved.options, engine, seed)
  output <- .np_plot_data_field(dots,"plot.behavior","plot")
  if (output != "data") {
    replay <- list(x=result)
    if (!is.null(dots[["plot.par.mfrow"]])) replay$layout <- dots[["plot.par.mfrow"]]
    for (key in c("renderer","view")) if (!is.null(dots[[key]])) replay[[key]] <- dots[[key]]
    rendered <- do.call(plot,replay)
    if (output == "plot") return(invisible(rendered))
  }
  result
}
