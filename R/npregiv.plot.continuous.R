# A fixed path still has random smoothing operators. Refit those operators
# on the complete sampled cases, including the instrument and the response.
.np_iv_plot_subset <- function(s, i) {
  subset.rows <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.null(dim(x))) x[i] else x[i, , drop = FALSE]
  }
  s$design <- lapply(s$design, subset.rows)
  s$response <- subset.rows(s$response)
  s$controls$starting.values <- subset.rows(s$controls$starting.values)
  s$metadata <- NULL
  s
}

# The direct derivative fit identifies a level through its empirical mean.
# Integrate its linearly interpolated slopes from the left observed knot.
.np_iv_plot_integrated <- function(z, slope, y, at) {
  .np_iv_plot_integrator(z, y, at)(slope)
}

.np_iv_plot_integrator <- function(z, y, at) {
  o <- order(z)
  unique.rows <- o[!duplicated(z[o])]
  knots <- z[unique.rows]
  m <- length(knots)
  if (m < 2L) stop("integrated IV levels require distinct structural coordinates")
  dx <- diff(knots)
  j <- findInterval(at, knots, all.inside = TRUE)
  d <- at - knots[j]
  left <- at < knots[1L]
  right <- at > knots[m]
  where <- match(z, knots)
  mu <- mean(y)
  function(slope) {
    slopes <- slope[unique.rows]
    area <- c(0, cumsum(dx * (slopes[-m] + slopes[-1L]) / 2))
    v <- area[j] + d*slopes[j] + d^2 * (slopes[j+1L]-slopes[j])/(2*dx[j])
    v[left] <- (at[left]-knots[1L])*slopes[1L]
    v[right] <- area[m] + (at[right]-knots[m])*slopes[m]
    mu + v - mean(area[where])
  }
}

# Fixed dictionary in the pilot coordinate system, conditional on the
# observed centers and scales. The projection and both fits vary by resample.
.np_iv_plot_basis <- function(x, location, scale, knots, derivative) {
  z <- (x-location)/scale
  d <- outer(z, knots, "-")
  radial <- exp(-.5*(d/.8)^2)
  if (derivative) cbind(0*z, rep(1/scale,length(z)), -d*radial/(.8^2*scale))
  else cbind(1, z, radial)
}

# Per-coordinate maps define an additive residual correction. Keep the
# observed factor coding and numerical coordinate system fixed in every refit.
.np_iv_plot_dictionary_spec <- function(data, knots) {
  lapply(as.data.frame(data), function(x) {
    if (is.factor(x)) return(list(levels = levels(x)))
    if (!is.numeric(x)) stop("IV moment covariates must be numeric or factors", call. = FALSE)
    scale <- stats::IQR(x)/1.349
    if (!is.finite(scale) || scale <= 0)
      stop("the IV correction needs positive continuous predictor spread", call. = FALSE)
    list(location = stats::median(x), scale = scale, knots = knots)
  })
}

.np_iv_plot_dictionary <- function(data, spec, derivative = 0L) {
  data <- as.data.frame(data)
  out <- matrix(as.numeric(derivative == 0L), nrow(data), 1L)
  for (j in seq_along(spec)) {
    v <- data[[j]]
    rule <- spec[[j]]
    if (!is.null(rule$levels)) {
      codes <- match(as.character(v), rule$levels)
      if (anyNA(codes)) stop("unrecognized level in IV moment coordinates", call. = FALSE)
      columns <- outer(codes, seq_along(rule$levels)[-1L], "==") * 1
    } else {
      columns <- .np_iv_plot_basis(v,rule$location,rule$scale,rule$knots,derivative == j)[,-1L,drop=FALSE]
    }
    if (derivative > 0L && derivative != j) columns[] <- 0
    out <- cbind(out, columns)
  }
  out
}

.np_iv_plot_columns <- function(a, b) {
  if (is.null(b)) return(as.data.frame(a))
  cbind(as.data.frame(a), as.data.frame(b))
}

# Partial canonical correlations of the two dictionaries. Shared exogenous
# columns (including the intercept) are at the ends of the two designs.
.np_iv_plot_moment_strength <- function(P, Q, exogenous.columns) {
  component <- function(M) {
    k <- ncol(M) - exogenous.columns
    shared <- c(1L, if (exogenous.columns > 0L) seq.int(k + 1L, ncol(M)))
    if (k == 1L) return(M[, integer(), drop = FALSE])
    variable <- M[, seq.int(2L, k), drop = FALSE]
    residual <- qr.resid(qr(M[, shared, drop = FALSE]), variable)
    qr.Q(qr(residual))
  }
  a <- component(P)
  b <- component(Q)
  values <- if (ncol(a) && ncol(b)) svd(crossprod(a, b), nu = 0L, nv = 0L)$d else numeric()
  list(partial_canonical_r2 = pmin(1, values^2),
       structural_columns = ncol(a), instrument_columns = ncol(b),
       exogenous_columns = exogenous.columns)
}

.np_iv_plot_curve_value <- function(s, at, gradient, pilot, slice = NULL, keep.estimate = FALSE) {
  y <- as.numeric(s$response)
  z <- as.data.frame(s$design$z)
  ze <- if (is.null(slice)) at else slice$zeval
  xe <- if (!is.null(slice)) slice$xeval
  partial <- if (is.null(slice)) 1L else slice$partial
  step <- pilot[["slope_step"]]
  if (is.null(step)) {
    f <- .np_iv_plot_local_fit(s, ze, xe, gradient, partial)
    estimate <- f$estimate
  } else {
    points <- c(at - step, at + step)
    if (any(at + step <= at - step))
      stop("The IV slope step cannot distinguish the requested coordinates.", call.=FALSE)
    f <- .np_iv_plot_local_fit(s, points, NULL, FALSE, 1L)
    i <- seq_along(at)
    estimate <- (f$estimate[i + length(i)] - f$estimate[i]) / (2 * step)
  }
  if (length(estimate) != length(at) || any(!is.finite(estimate)))
    stop("the fitted IV specification did not produce a finite requested level or derivative at every evaluation site", call. = FALSE)
  estimate <- as.numeric(estimate)
  if (is.null(pilot)) {
    if (keep.estimate) return(list(estimate=estimate, center=estimate, training=f$phi))
    return(estimate)
  }
  Z <- .np_iv_plot_columns(z, s$design$x)
  W <- .np_iv_plot_columns(s$design$w, s$design$x)
  E <- .np_iv_plot_columns(ze, xe)
  derivative <- if (!gradient) 0L else if (is.null(slice)) 1L else slice$coordinate
  P <- .np_iv_plot_dictionary(Z, pilot$z)
  Q <- .np_iv_plot_dictionary(W, pilot$w)
  q <- qr(Q)
  if (q$rank < ncol(Q)) stop("the IV correction instrument dictionary lacks sample support")
  first <- qr(qr.fitted(q, P))
  if (first$rank < ncol(P)) stop("the IV moments do not identify the correction dictionary")
  beta <- qr.coef(first, y - as.numeric(f$phi))
  center <- estimate + drop(.np_iv_plot_dictionary(E, pilot$z, derivative) %*% beta)
  if (!keep.estimate) return(center)
  if (!is.null(step))
    estimate <- as.numeric(.np_iv_plot_local_fit(s, ze, xe, TRUE, partial)$estimate)
  exogenous.columns <- if (is.null(s$design$x)) 0L else
    ncol(.np_iv_plot_dictionary(s$design$x, tail(pilot$z, NCOL(s$design$x)))) - 1L
  list(estimate=estimate, center=center, training=f$phi,
       strength=.np_iv_plot_moment_strength(P, Q, exogenous.columns))
}

.np_iv_plot_resample_chunk <- function(tuning, at, gradient, pilot, indices, first, slice = NULL) {
  lanes <- seq_len(ncol(indices))
  batch <- if (is.null(slice) &&
      (length(lanes) > 1L || identical(tuning$family, "npregivderiv")))
    .np_iv_plot_batch(tuning, at, gradient, pilot, indices)
  if (is.null(batch)) {
    value <- matrix(0, length(lanes), length(at))
  } else {
    value <- batch$value
    lanes <- which(!batch$valid)
  }
  for (b in lanes) {
    .np_iv_hat_pulse()
    s <- .np_iv_plot_subset(tuning, indices[,b])
    value[b,] <- tryCatch(.np_iv_plot_curve_value(s, at, gradient, pilot, slice),
      error=function(e) stop(sprintf("IV resample %d: %s", first+b-1L, conditionMessage(e)),
                             call.=FALSE))
  }

  value
}

.np_iv_continuous_controls <- function() {
  c("errors", "center", "bootstrap", "interval", "band", "alpha", "B",
    "gaussian.draws", "boot.control", "random.seed")
}

# The sampling law is explicit. A scalar independent case supplies the
# response, endogenous regressor and instrument to both estimating steps.
.np_iv_continuous_bands <- function(object, family, gradient, supplied, graphics,
                                    output, data.overlay, data.rug, neval, plot.vars = NULL,
                                    slope.method = NULL) {
  if (identical(supplied[["errors"]],"bootstrap") && identical(supplied[["center"]],"estimate"))
    return(.np_iv_ordinary_bands(object,family,gradient,supplied,graphics,output,
                                  data.overlay,data.rug,neval,plot.vars,slope.method))
  law <- supplied[["bootstrap"]]
  blocks <- identical(law, "fixed") || identical(law, "geom")
  if (!identical(supplied$errors, "bootstrap") ||
      !identical(supplied$center, "bias-corrected") ||
      (!identical(law, "inid") && !blocks))
    stop('For continuous IV pairs bands use errors="bootstrap" and center="bias-corrected". Use bootstrap="inid" for independent cases. Chronological levels allow bootstrap="fixed" or "geom" with interval="sd".', call. = FALSE)
  if ("gaussian.draws" %in% names(supplied))
    stop("gaussian.draws is unavailable with bootstrap errors", call. = FALSE)
  control <- supplied[["boot.control"]]
  if (!is.null(control)) {
    if (!blocks && !identical(control, np_boot_control()))
      stop("Continuous IV independent pairs use the ordinary complete-case sampling law.", call. = FALSE)
    if (blocks && (!inherits(control, "np_boot_control") ||
        !identical(control, np_boot_control(blocklen = control[["blocklen"]]))))
      stop("Continuous IV block inference accepts only the block length control.", call. = FALSE)
  }
  if (!is.null(object[["iv.shape.display"]]))
    stop("Continuous IV pairs bands require an unrestricted structural fit.", call. = FALSE)
  tuning <- .np_iv_tuning(object, family)
  Z <- as.data.frame(tuning$design$z)
  W <- as.data.frame(tuning$design$w)
  if (ncol(Z) != 1L || ncol(W) != 1L || !is.numeric(Z[[1L]]) || !is.numeric(W[[1L]]) ||
      !is.null(tuning$design$x))
    stop("Continuous IV pairs bands require one continuous structural predictor, one continuous instrument and no exogenous predictors.", call. = FALSE)
  if (!is.null(plot.vars) && !(length(plot.vars) == 1L &&
      (identical(plot.vars, names(Z)[1L]) || identical(plot.vars, 1) || identical(plot.vars, 1L))))
    stop("plot.vars must select the endogenous predictor", call. = FALSE)
  gradient <- npValidateScalarLogical(gradient, "gradients")
  if (blocks && (gradient || (!is.null(supplied$interval) && !identical(supplied$interval, "sd"))))
    stop('Continuous IV block bands currently require a structural level and interval="sd".', call. = FALSE)
  spec <- .np_iv_plot_spec(object, family, gradient, data.overlay, data.rug, graphics)
  request <- .np_plot_data_request(supplied)
  for (key in intersect(c("interval", "band", "alpha", "B"), names(supplied)))
    if (length(supplied[[key]]) != 1L || anyNA(supplied[[key]]))
      stop(key, " must specify one value", call. = FALSE)
  request$gaussian_draws <- NULL
  request$gradients <- gradient
  request$interval <- if (is.null(supplied$interval)) "sd" else match.arg(supplied$interval, c("sd", "percentile"))
  request$band <- if (is.null(supplied$band)) "pointwise" else
    match.arg(supplied$band, c("pointwise", "simultaneous", "bonferroni", "all"))
  if (!is.null(slope.method)) {
    request$slope_method <- slope.method
    request$supplied <- c(request$supplied, "slope.method")
    if (identical(slope.method, "differentiated") &&
        (!gradient || request$interval != "sd"))
      stop('The differentiated slope requires gradients=TRUE and interval="sd".',
           call. = FALSE)
  }
  request$argument_origin <- list(version = 1L, supplied = request$supplied)
  request$B <- .np_iv_validate_integer(request$B, "B", 2L)
  if (!is.numeric(request$alpha) || !is.finite(request$alpha) || request$alpha <= 0 || request$alpha >= 1)
    stop("alpha must lie strictly between zero and one", call. = FALSE)
  seed <- if ("random.seed" %in% names(supplied)) supplied$random.seed else 42L
  request["random_seed"] <- list(seed)
  z <- Z[[1L]]
  block <- 1L
  if (blocks) {
    n <- length(z)
    block <- if (is.null(control[["blocklen"]])) ceiling(n^(1/3)) else
      .np_iv_validate_integer(control[["blocklen"]], "blocklen", 1L, n)
    if (identical(law, "fixed") && block == n)
      stop("a full circular block only rotates the observed cases; choose a block shorter than the sample", call. = FALSE)
    request$block_length <- block
  }
  if (is.null(neval) && !is.null(tuning$grid$zeval)) {
    at <- sort(as.numeric(.np_iv_plot_column(tuning$grid$zeval, "zeval")))
  } else {
    m <- if (is.null(neval)) 50L else .np_iv_validate_integer(neval, "neval", 1L)
    at <- if (m == 1L) stats::median(z) else seq(min(z), max(z), length.out = m)
  }
  pilot <- list(z = .np_iv_plot_dictionary_spec(Z, c(-.4, .4)),
                w = .np_iv_plot_dictionary_spec(W, seq(-.72, .72, length.out = 4L)))
  if (identical(slope.method, "differentiated")) {
    pilot$slope_step <- 0.001 * pilot$z[[1L]]$scale
  }
  original <- .np_iv_plot_curve_value(tuning, at, gradient, pilot, keep.estimate = TRUE)
  if (!isTRUE(all.equal(as.numeric(original$training), as.numeric(object$phi), tolerance = 1e-7)))
    stop("The frozen IV plot path did not reproduce the fitted structural curve.", call. = FALSE)
  sd <- identical(request$interval, "sd")
  result <- .np_with_seed(seed, {
    draws <- .np_plot_structural_refit_draws(length(z), length(at), request$B, law, block,
      .np_iv_plot_resample_chunk, list(tuning = tuning, at = at, gradient = gradient, pilot = pilot),
      if (blocks) "Refitting chronological IV blocks" else "Refitting fixed-path IV pairs")
    .np_plot_progress_notify("Constructing IV intervals")
    .np_plot_structural_boot_bounds(draws, original$center, request$band,
      if (sd) "symmetric-sd" else "percentile", request$alpha)
  })
  if (sd) {
    .np_band_resolution_warn(result$resolution)
  } else {
    scopes <- names(result$bands)
    m <- length(at)
    minimum <- ceiling(2 * ifelse(scopes == "pointwise", 1L, m) / request$alpha - 1)
    result$resolution <- data.frame(band = scopes, B = request$B, m = m,
      alpha = request$alpha, minimum_recommended = minimum,
      resolution_limited = request$B < minimum, computed = TRUE,
      calibration = ifelse(scopes == "simultaneous", "joint bootstrap ranks", "type 7 quantiles"))
  }
  spec$curve.args$x <- at
  spec$curve.args$y <- original$estimate
  saved <- .np_plot_data_from_iv(spec, spec$variable)
  target <- saved$targets
  id <- target$target_id
  target$inference_id <- "iv_pairs"
  target$label <- if (gradient) "Structural derivative" else "Structural function"
  panel <- saved$panels[[1L]]
  panel$values <- .np_plot_data_values(original$estimate, id, original$center, result$se)
  panel$intervals <- .np_plot_data_intervals(result$bands, id, request$alpha)
  defaults <- list(xlab = spec$variable, ylab = spec$curve.args$ylab, main = "")
  style <- utils::modifyList(defaults, graphics[setdiff(names(graphics), "legend")])
  if (!"zlab" %in% names(graphics)) style$zlab <- style$xlab
  if (!"zlim" %in% names(graphics)) style$zlim <- style$xlim
  panel$display <- list(kind = "curve", columns = 1L, graphics = style, graphics_defaults = defaults,
    legend = if ("legend" %in% names(graphics)) graphics$legend else TRUE,
    caption = .np_plot_saved_band_caption("bootstrap", request$band, if (sd) "structural-sd",
                                          "sub" %in% names(graphics)),
    overlay = if (spec$overlay) list(grid = data.frame(z = spec$overlay.x), value = spec$overlay.y),
    points_args = spec$overlay.args, rug = if (spec$rug) data.frame(z = spec$rug.x))
  component <- function(scope) list(interval = request$interval,
    calibration = if (sd) "empirical absolute standardized deviations" else if (scope == "simultaneous")
      "simultaneous bootstrap ranks" else "bootstrap quantiles",
    resolution = result$resolution[result$resolution$band == scope, , drop = FALSE],
    endpoint_construction = if (sd) "center plus or minus critical value times standard deviation" else "bootstrap quantiles",
    studentization = if (sd) "SD across complete-case refits" else "unstudentized")
  scopes <- names(result$bands)
  owner <- list(errors = "bootstrap", center = "bias-corrected",
    construction = "Experimental continuous IV residual moment projection on a fixed radial dictionary",
    conditioning = "Bandwidths, regularization path and pilot coordinate scales held fixed",
    correction_uncertainty = "Both IV operators and the residual moment correction are re-estimated on the same cases.",
    pilot_coordinates = pilot, resampling_law = "inid", law_source = "explicit",
    reference_law = "independent complete-case pairs", draws = request$B,
    calibration = request$interval, resolution = result$resolution,
    components = setNames(lapply(scopes, component), scopes))
  if (blocks) {
    owner$resampling_law <- law
    owner$block_length <- block
    owner$reference_law <- if (identical(law, "fixed")) "circular fixed-length complete-case blocks" else
      "stationary geometric-length complete-case blocks"
  }
  if (!is.null(pilot[["slope_step"]])) {
    owner$construction <- paste(owner$construction,
      "with a centered difference of the fitted level and the analytic derivative of its moment correction")
    owner$derivative_step <- pilot$slope_step
  }
  if (length(spec$conditioning)) request$conditioning <- spec$conditioning
  out <- .np_plot_data(family, request, list(panel_1 = panel), target, list(iv_pairs = owner),
                       diagnostics = list(iv = original$strength))
  if (output != "data") plot(out)
  if (output == "plot") invisible(NULL) else out
}
