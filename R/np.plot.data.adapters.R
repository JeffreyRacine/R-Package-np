# Only plot-engine payloads enter this adapter. It is deliberately separate from
# fitted-object methods: several historical error slots have plot-only meanings.
.np_plot_data_field <- function(x, name, default = NULL) {
  value <- x[[name, exact = TRUE]]
  if (is.null(value)) default else value
}

.np_plot_calibration_record <- function(inf) {
  calibrated <- .np_plot_data_field(inf, "calibration", list())
  if (!is.list(calibrated)) calibrated <- list()
  if (length(calibrated) == 1L && is.list(calibrated[[1L]]) &&
      is.null(calibrated$selection)) calibrated <- calibrated[[1L]]
  calibrated
}

# Publish one already-computed scalar/component payload before legacy slots can
# overwrite another component or omit undefined rows. This does no inference.
.np_plot_data_publish_target <- function(object, key, corrected, std_error,
                                         bands, boxplot, inference = NULL) {
  object[[".plot_targets"]][[key]] <- list(corrected = corrected,
    std_error = std_error, bands = bands, boxplot = boxplot)
  if (!is.null(inference)) object[[".plot_targets"]][[key]]$inference <- inference
  object
}

.np_plot_data_publish_display <- function(value, coordinates, roles, response = NULL,
                                          overlay = FALSE, rug = FALSE, style = list(),
                                          points_args = list(), boxplot = FALSE, interval_style = list(),
                                          axes = NULL, value_label = NULL, surface_label = value_label,
                                          caption = NULL, resampling = NULL, legend = TRUE, common_ylim = NULL, surface_zlim = NULL) {
  observation <- NULL
  if (isTRUE(overlay) || isTRUE(rug)) {
    if (isTRUE(overlay) && is.data.frame(response)) {
      if (ncol(response) != 1L) stop("plot overlay requires a scalar response", call. = FALSE)
      response <- response[[1L]]
    }
    observation <- list(coordinates = coordinates, roles = roles,
      response = if (isTRUE(overlay)) as.double(response) else NULL)
  }
  attr(value, "np_plot_display") <- list(observation = observation,
    overlay = isTRUE(overlay), rug = isTRUE(rug),
    style = style[!vapply(style, is.null, logical(1L))],
    axes = axes, value_label = value_label, surface_label = surface_label, caption = caption,
    resampling = resampling, legend = legend, common_ylim = common_ylim, surface_zlim = surface_zlim,
    points_args = points_args, boxplot = isTRUE(boxplot), interval_style = interval_style)
  value
}

.np_plot_data_display <- function(raw, coordinates, default) {
  published <- attr(raw, "np_plot_display", exact = TRUE)
  if (is.null(published)) return(default)
  varying <- which(vapply(coordinates$grid, function(x) length(unique(x)) > 1L, logical(1L)))
  if (!length(varying)) varying <- 1L
  default$columns <- varying
  default$style <- published$style
  default$points_args <- published$points_args
  default$boxplot_enabled <- published$boxplot
  default$interval_style <- published$interval_style
  observation <- published$observation
  if (!is.null(observation)) {
    # Providers retain input order within X/Y/Z. Display names can be
    # syntactically repaired by their legacy data.frame calls; they are not IDs.
    role_keys <- function(roles) paste(roles, ave(seq_along(roles), roles, FUN = seq_along), sep = "\r")
    key <- role_keys(coordinates$roles)[varying]
    available <- role_keys(observation$roles)
    index <- match(key, available)
    if (anyNA(index)) stop("plot observations lack coordinate identity", call. = FALSE)
    geometry <- observation$coordinates[index]
    names(geometry) <- paste0("eval_", varying)
    if (published$overlay) default$overlay <- list(grid = geometry, value = observation$response)
    if (published$rug) default$rug <- geometry
  }
  default
}

.np_plot_data_contrast <- function(grid, index) {
  frames <- npCategoricalFirstDifferenceFrames(grid, index, "plot contrast metadata")
  list(coordinate = paste0("eval_", index), operation = "upper minus lower",
    lower_level = as.character(frames$lower[[index]]),
    upper_level = as.character(frames$upper[[index]]))
}

.np_plot_data_vector <- function(x, n, unavailable = FALSE) {
  if (is.null(x) || (unavailable && (length(x) == 0L || (length(x) == 1L && is.na(x)))))
    return(rep(NA_real_, n))
  if (!is.numeric(x) || length(x) != n)
    stop("plot target does not match its evaluation rows", call. = FALSE)
  as.double(x)
}

.np_plot_data_endpoints <- function(error, reference, encoding) {
  encoding <- match.arg(encoding, c("widths", "offsets", "endpoints"))
  if (!is.matrix(error) || ncol(error) != 2L || nrow(error) != length(reference))
    stop("plot interval dimensions do not match their reference", call. = FALSE)
  switch(encoding,
    widths = cbind(reference - error[, 1L], reference + error[, 2L]),
    offsets = cbind(reference + error[, 1L], reference + error[, 2L]),
    endpoints = unname(error))
}

.np_plot_data_band_matrix <- function(x, target = 1L) {
  dims <- dim(x)
  if (length(dims) == 3L) {
    if (target > dims[3L]) stop("missing plot band target", call. = FALSE)
    return(matrix(x[, , target, drop = FALSE], nrow = dims[1L], ncol = dims[2L]))
  }
  if (length(dims) != 2L) stop("invalid plot interval array", call. = FALSE)
  x
}

.np_plot_data_metadata <- function(raw, request, component = 1L, tau = 1L, quantile = FALSE,
                                   inf = .np_plot_data_field(raw, "inference", list())) {
  settings <- .np_plot_data_field(inf, "settings", list())
  calibration <- .np_plot_data_field(raw, "band.calibration", list())
  if (quantile && length(calibration) && is.null(calibration$method)) {
    key <- if (request$gradients) paste0("gradient", component) else "quantile"
    calibration <- .np_plot_data_field(calibration, key, list())
    calibration <- if (length(calibration) >= tau) calibration[[tau]] else list()
  } else if (isTRUE(request$gradients) && is.null(calibration$method) && length(calibration)) {
    calibration <- if (length(calibration) >= component) calibration[[component]] else list()
  }
  scalar <- function(x) if (is.atomic(x) && length(x) == 1L) x else NULL
  get <- function(name, fallback = NULL) {
    val <- scalar(.np_plot_data_field(inf, name))
    if (is.null(val)) val <- scalar(.np_plot_data_field(settings, name))
    if (is.null(val)) val <- scalar(.np_plot_data_field(calibration, name))
    if (is.null(val)) fallback else val
  }
  # Compact, value-only provenance. Never export the provider object itself.
  select_values <- function(x, keys) {
    out <- list()
    for (key in keys) {
      z <- .np_plot_data_field(x, key)
      if (is.atomic(z) && is.null(dim(z))) out[[gsub(".", "_", key, fixed = TRUE)]] <- z
    }
    out
  }
  calibrated <- .np_plot_calibration_record(inf)
  detail <- select_values(calibrated, c("attainable", "diagnostic.only", "boundary.used",
    "support.used", "outer.completions", "order.index", "endpoint.source", "calibration"))
  detail$isolated_donor_rows <- .np_plot_data_field(settings, "isolated.donor.rows")
  detail$constant_empirical_rows <- .np_plot_data_field(inf, "constant.empirical.rows")
  components <- .np_plot_data_field(settings, "critical.components")
  if (!is.null(components)) detail$critical_components <- components
  if (!is.null(settings[["lag.adjustment"]]))
    detail$lag_adjustment <- settings[["lag.adjustment"]]
  detail$selection <- select_values(.np_plot_data_field(calibrated, "selection", list()),
    c("q", "k", "status"))
  if (identical(get("calibration.requested"), "default") &&
      isTRUE(get("calibration.method") %in% c("basic-local-envelope", "tail-envelope")))
    detail$requested <- "default"
  selection <- select_values(.np_plot_data_field(settings, "bandwidth.procedure", list()),
    c("status", "rule", "objective", "bandwidth.units", "original.rule.replayed", "descriptor.version"))
  errors <- request$errors
  recorded.law <- get("law")
  actual.law <- if (is.null(recorded.law)) request$bootstrap else recorded.law
  meta <- list(errors = errors, center = request$center,
    projection = list(requested = scalar(raw$proper.requested),
      applied = scalar(raw$proper.applied), method = scalar(raw$proper.method),
      status = scalar(raw$proper.status)),
    construction = get("construction"), correction = get("correction"),
    calibration = get("calibration.method", get("calibration.requested", get("calibration", get("method")))),
    resampling_law = if (identical(errors, "bootstrap")) actual.law else NULL,
    law_source = if (identical(errors, "bootstrap")) {
      if (is.null(recorded.law)) "resolved request" else "inference provider"
    },
    pilot_model = if (identical(errors, "bootstrap") && identical(actual.law, "conditional-pilot")) actual.law else NULL,
    reference_law = if (identical(errors, "asymptotic")) get("reference.law", "Gaussian") else NULL,
    scope = get("scope", get("family", "finite grid within panel and scalar target")),
    alpha = request$alpha, draws = get("draws", get("B")),
    primary = get("primary"), critical_units = get("critical.units"),
    selection = if (!is.null(inf$tuning.provenance)) inf$tuning.provenance else selection,
    calibration_details = detail,
    outer_draws = get("outer"), coverage_status = get("coverage.status"),
    endpoint_construction = get("endpoint.construction"),
    studentizer_ratio_range = select_values(inf, "studentizer.ratio.range")[["studentizer_ratio_range"]],
    qualification = get("scope"), calibration_status = get("calibration.status"),
    critical_value = get("critical", get("gaussian_critical")),
    resolution_limited = get("resolution.limited"),
    resolution = .np_plot_data_field(inf, "resolution"),
    rank = get("rank"), grid_size = get("grid.size"),
    positive_variance = get("positive.variance"),
    critical_value_raw = get("critical.raw"),
    target = get("target"), marginal_scale = get("marginal.scale"),
    dependence = get("dependence"),
    conditioning = get("conditioning"),
    studentization = get("studentization"),
    covariance_provenance = scalar(.np_plot_data_field(inf, "covariance.provenance")))
  if (!is.null(inf[["pilot.selection"]])) {
    meta$pilot_selection <- inf[["pilot.selection"]]
    meta$pilot_bandwidth <- settings[["bandwidth"]][["p1"]]
  }
  if (!is.null(inf[["paired.decision"]])) meta$paired_decision <- inf[["paired.decision"]]
  if (!is.null(inf[["paired.slope"]])) {
    meta$paired_slope <- inf[["paired.slope"]]
    meta$pilot_bandwidth <- meta$paired_slope$bandwidth
  }
  if (isTRUE(inf[["structural.band"]])) meta$structural_band <- TRUE
  if (!is.null(inf[["bernoulli"]])) meta$bernoulli <- inf[["bernoulli"]]
  if (!is.null(inf[["direction.refits"]])) meta$direction_refits <- inf[["direction.refits"]]
  if (!is.null(inf[["variance.reference"]])) meta$variance_reference <- inf[["variance.reference"]]
  pilot <- inf[["structural.pilot"]]
  if (!is.null(pilot)) {
    meta$pilot_model <- pilot$model
    meta$pilot_bandwidth <- pilot$bandwidth
  }
  if (identical(meta$construction, "cdf-absolute-process-v1"))
    meta$stochastic_family_size <- get("stochastic.family.size", length(inf[["center"]]))
  if (.np_plot_cdf_has_score(settings))
    meta$calibration_details$marginal_calibration <- list(
      method = settings[["marginal.calibration"]],
      size = get("stochastic.family.size", length(inf[["center"]])))
  if (!is.null(inf$degrees.of.freedom)) meta$degrees_of_freedom <- inf$degrees.of.freedom
  if (identical(calibration$method, "common-scale Student t")) {
    meta$family_scale_df <- calibration$degrees.of.freedom
    meta$family_std_error <- calibration$family.se
  }
  meta
}

.np_plot_data_request <- function(options, method = NULL) {
  defaults <- if (is.function(method)) formals(method) else list()
  get <- function(public, engine, fallback) {
    value <- options[[public, exact = TRUE]]
    if (is.null(value)) value <- options[[engine, exact = TRUE]]
    if (is.null(value) && !is.null(defaults[[engine]])) {
      expr <- defaults[[engine]]
      # Defaults here are scalar literals or c() alternatives, never fit calls.
      if (is.atomic(expr)) value <- expr
      else if (is.call(expr) && identical(expr[[1L]], as.name("c")))
        value <- eval(expr, baseenv())[1L]
    }
    if (is.null(value)) fallback else value[1L]
  }
  list(errors = get("errors", "plot.errors.method", "none"),
    band = get("band", "plot.errors.type", "pmzsd"),
    alpha = get("alpha", "plot.errors.alpha", .05),
    center = get("center", "plot.errors.center", "estimate"),
    bootstrap = get("bootstrap", "plot.errors.boot.method", "inid"),
    B = get("B", "plot.errors.boot.num", 9999L),
    gaussian_draws = get("gaussian_draws", "gaussian.draws", 9999L),
    gradients = isTRUE(options$gradients),
    gradient_order = .np_plot_data_field(options, "gradient.order", 1L),
    coef = isTRUE(options$coef), coef_index = options$coef.index,
    perspective = get("perspective", "perspective", TRUE),
    supplied = .np_plot_data_supplied_names(names(options)))
}

.np_plot_data_engine_family <- function(bws) {
  if (inherits(bws, "pljointbandwidth")) return("npplreg")
  classes <- c("bandwidth", "dbandwidth", "rbandwidth", "conbandwidth",
    "condbandwidth", "plbandwidth", "sibandwidth", "scbandwidth", "lsqregressionbandwidth")
  families <- c("npudens", "npudist", "npreg", "npcdens", "npcdist",
                "npplreg", "npindex", "npscoef", "nplsqreg")
  i <- match(class(bws), classes, nomatch = 0L)
  i <- i[i != 0L]
  if (!length(i)) stop("unknown plot-engine family", call. = FALSE)
  families[i[1L]]
}

.np_plot_quantile_contrast <- function(bws) {
  spec <- npConditionalRegEngineSpec(bws, where = "quantile contrast label")
  difference <- npGlpCategoricalEffectsRequired(
    regtype.engine = spec$reg.engine, degree.engine = spec$degree.engine,
    ncat = bws$xnuno + bws$xnord, gradients = TRUE)
  if (difference)
    list(label = "Quantile difference", operation = "upper quantile minus lower quantile")
  else
    list(label = "Density-scaled CDF contrast",
         operation = "lower minus upper CDF at the upper quantile, divided by the upper density there")
}

.np_plot_data_grid <- function(raw, family, bws = NULL) {
  frames <- roles <- NULL
  add <- function(x, role) {
    if (is.null(x)) return(invisible(NULL))
    if (!is.data.frame(x)) x <- as.data.frame(x)
    if (!ncol(x)) return(invisible(NULL))
    if (is.null(frames)) frames <<- x else {
      if (nrow(frames) != nrow(x)) stop("plot coordinate row counts differ", call. = FALSE)
      frames <<- cbind(frames, x)
    }
    roles <<- c(roles, rep(role, ncol(x)))
  }
  if (family == "npindex") {
    add(data.frame(index = raw$index), "index")
  } else if (family == "npplreg") {
    add(raw$evalx, "X"); add(raw$evalz, "Z")
  } else if (family == "npscoef" && !is.data.frame(raw$eval)) {
    add(raw$eval$exdat, "X"); add(raw$eval$ezdat, "Z")
  } else if (family %in% c("npcdens", "npcdist", "npqreg", "nplsqreg")) {
    add(raw$xeval, "X"); add(raw$yeval, "Y")
  } else add(raw$eval, "X")
  if (is.null(frames)) stop("plot result has no evaluation grid", call. = FALSE)
  # Surface constructors and response slices can supply generated names.
  # Assign by fitted role and position, including literal V1 and Var1 names.
  if (family %in% c("npudens", "npudist", "npcdens", "npcdist")) {
    for (role in unique(roles)) {
      at <- which(roles == role)
      fitted <- bws[[if (role == "Y") "ynames" else "xnames"]]
      if (is.character(fitted) && length(fitted) == length(at) &&
          !anyNA(fitted) && all(nzchar(fitted)))
        names(frames)[at] <- fitted
    }
  }
  list(grid = frames, roles = roles)
}

.np_plot_data_resampling <- function(meta, settings) {
  if (!is.null(settings) && identical(settings$law, meta$resampling_law)) {
    meta$law_source <- "plot engine"
    meta$block_length <- settings$block_length
    meta$wild_multiplier <- settings$wild_multiplier
  }
  meta
}

.np_plot_data_from_engine <- function(raw, bws, options, method = NULL) {
  request <- .np_plot_data_request(options, method)
  request$argument_origin <- attr(options, "np.plot.origin", exact = TRUE)
  family <- .np_plot_data_engine_family(bws)
  if (family == "npreg" && inherits(options[["bias.control"]], "np_bias_control"))
    request$bias_control <- options[["bias.control"]]
  family.request <- attr(options, "np.family.interval", exact = TRUE)
  if (identical(family.request[["interval"]], "reference-pairs"))
    request$interval <- "reference-pairs"
  automatic.response <- isTRUE(options[[".np.response.pilot"]]) && length(raw) > 0L &&
    isTRUE(raw[[1L]][["inference"]][["correction"]] %in% c("lp-response", "analytic"))
  if (isTRUE(family.request[["response.draws"]])) {
    request$bootstrap <- "conditional-pilot"
    request$bootstrap_selection <- if (isTRUE(family.request$law.supplied)) "explicit" else "default"
  } else if (automatic.response) {
    request$bootstrap <- "conditional-pilot"
    request$bootstrap_selection <- "default"
    family.request$interval <- if (identical(request$band, "pmzsd")) "normal-sd" else "symmetric-sd"
  }
  reg.request <- attr(options,"np.reg.interval",exact=TRUE)
  if (!is.null(reg.request)) {
    recipe <- attr(raw,"np.reg.recipe",exact=TRUE)
    if (is.null(recipe)) stop("regression plot provider omitted its interval record",call.=FALSE)
  }
  if (family == "npcdist" && isTRUE(options$quantreg)) family <- "npqreg"
  if (inherits(bws, "lsqregressionbandwidth")) family <- "nplsqreg"
  panels <- list(); targets <- .np_plot_data_targets(); inference <- list(); families <- list()
  settings <- attr(raw, "np_plot_display", exact = TRUE)[["resampling"]]
  if (family == "npplreg" && request$coef) {
    n <- length(raw$coefficients); id <- "target_1"
    values <- .np_plot_data_values(raw$coefficients, id, std_error = raw$coefficient.stderr)
    structural <- !is.null(raw[["structural.coefficients"]])
    if (structural) values$bias_corrected <- as.double(raw[["structural.coefficients"]])
    intervals <- .np_plot_data_empty_intervals()
    joint.interval <- structural || (inherits(bws, "pljointbandwidth") && !is.null(raw$endpoints))
    if (joint.interval) {
      endpoints <- if (length(raw$family.endpoints)) raw$family.endpoints else
        setNames(list(raw$endpoints), request$band)
      intervals <- .np_plot_data_intervals(endpoints,
                                           id, request$alpha, "family_1",
        display.only = identical(if (structural) raw$inference$settings$coverage.status else
          raw$inference$coverage.status, "normal-SD variability"))
    } else if (request$errors != "none" && all(is.finite(raw$coefficient.stderr)))
      intervals <- .np_plot_data_intervals(list(std_error = cbind(
        raw$coefficients - raw$coefficient.stderr, raw$coefficients + raw$coefficient.stderr)),
        id, NA_real_, status = "display_only")
    terms <- names(raw$fit$xcoef)
    if (is.null(terms)) terms <- bws$xnames
    panels$panel_1 <- .np_plot_data_panel(data.frame(term = terms), "term", values,
      intervals, list(kind = "coefficients", style = raw$style,
                      graphics_defaults = list(xlab = "Regressor", ylab = "Linear Coefficient", main = ""),
                      graphics = utils::modifyList(list(xlab = "Regressor", ylab = "Linear Coefficient", main = ""), .np_plot_data_field(raw, "style", list()))))
    if (structural) panels$panel_1$display$corrected_bars <- TRUE
    targets <- .np_plot_data_target(id, "coefficient", "Parametric coefficient")
    if (joint.interval) {
      targets$inference_id <- "inference_1"
      meta <- .np_plot_data_metadata(raw, request)
      if (structural) meta <- .np_plot_data_resampling(meta, settings)
      return(.np_plot_data_direct(family.request, family, request, panels, targets,
        list(inference_1 = meta), list(family_1 = list(scope = "displayed coefficients"))))
    }
    if (!is.null(family.request) && inherits(bws, "pljointbandwidth"))
      request <- .np_plot_family_request_record(request, family.request)
    return(.np_plot_data(family, request, panels, targets))
  }
  for (p in seq_along(raw)) {
    o <- raw[[p]]; panel_id <- paste0("panel_", p)
    coordinates <- .np_plot_data_grid(o, family, bws); n <- nrow(coordinates$grid)
    panel.first <- nrow(targets) + 1L
    gradient <- request$gradients
    quantile <- family %in% c("npqreg", "nplsqreg")
    gc <- grep("^gc[0-9]+err$", names(o), value = TRUE)
    components <- if (gradient && family %in% c("npcdens", "npcdist"))
      seq_len(ncol(o$congrad)) else p
    values <- intervals <- NULL
    boxes <- list()
    for (variable.index in components) {
    selected.gc <- paste0("gc", variable.index, "err")
    payload.key <- if (gradient) paste0("gradient", variable.index) else "value"
    publication <- o[[".plot_targets", exact = TRUE]][[payload.key]]
    field <- if (quantile) "quantile" else switch(family,
      npudens = "dens", npudist = "dist", npcdens = "condens", npcdist = "condist", "mean")
    estimate <- o[[field, exact = TRUE]]
    if (gradient) {
      if (quantile) {
        d <- dim(o$quantgrad)
        estimate <- if (length(d) == 3L) matrix(o$quantgrad[, variable.index, , drop = FALSE], nrow = n) else
          matrix(o$quantgrad[, variable.index], nrow = n)
      } else if (family %in% c("npcdens", "npcdist")) {
        estimate <- o$congrad[, variable.index]
      } else estimate <- o$grad
    }
    rows <- o[[".plot_rows", exact = TRUE]]
    if (!is.null(rows)) estimate <- rows$estimate
    if (is.null(estimate)) stop("plot result is missing its selected target", call. = FALSE)
    if (is.null(dim(estimate))) estimate <- matrix(estimate, ncol = 1L)
    if (!is.matrix(estimate) || nrow(estimate) != n)
      stop("plot target row loss requires a provider-boundary repair", call. = FALSE)
    nt <- ncol(estimate)
    inf <- .np_plot_data_field(publication, "inference", .np_plot_data_field(o, "inference", list()))
    for (j in seq_len(nt)) {
      meta <- .np_plot_data_metadata(o, request, variable.index, j, quantile, inf)
      meta <- .np_plot_data_resampling(meta, settings)
      if (identical(request$center, "bias-corrected")) {
        construction <- meta[["construction"]]
        correction <- meta[["correction"]]
        if (identical(construction, "joint-wild-pilot")) {
          meta$correction_uncertainty <- paste("The fit and the finite bias estimate use",
            "the same wild multipliers. Their separate limits are combined conservatively.")
          meta$calibration_details$allocation <- inf[["structural.pilot"]][["allocation"]]
          meta$calibration_details$concentrated <- inf[["structural.pilot"]][["concentrated"]]
        }
        if (family == "npscoef" && identical(construction, "ordinary-spread"))
          meta$correction_uncertainty <- .np_plot_ordinary_note(family)
        if (identical(meta[["correction"]], "corrected-donor"))
          meta$correction_uncertainty <- "The estimator and its correction vary together through their joint donor contributions at fixed bandwidth."
        if (family == "npudens" && isTRUE(construction %in%
            c("density-d8-positive-pilot-v2", "density-joint-scale-envelope-S-v1")))
          meta$correction_uncertainty <- "The main and pilot density contributions vary together at fixed tuning."
        if (family == "npudist" && identical(construction, "cdf-absolute-process-v1"))
          meta$correction_uncertainty <- "The process uses corrected donor contributions at fixed tuning."
        if (family %in% c("npcdens", "npcdist")) {
          if (identical(request$errors, "asymptotic") &&
              isTRUE(meta[["calibration"]] %in% c("gaussian-score", "coordinate-sd")) &&
              isTRUE(correction %in% c("analytic", "jackknife")))
            meta$correction_uncertainty <- "The Gaussian process uses the corrected score at fixed tuning."
          if (identical(request$errors, "bootstrap") &&
              isTRUE(correction %in% c("pairs-score", "density-spacing")))
            meta$correction_uncertainty <- "The pairs calculation includes the correction at fixed tuning."
        }
        if (family == "nplsqreg" && identical(construction, "mixed-median-score"))
          meta$correction_uncertainty <- if (identical(correction, "Within-group response polynomial"))
            "Pairs scores perturb the corrected polynomial with supplied shift and scale fixed." else
            "Pairs scores perturb the local median and residual scale. The fitted transformation cancels."
        if (family == "nplsqreg" && isTRUE(construction %in%
            c("location-scale-linearized-pairs", "location-scale-Gaussian-profile")))
          meta$correction_uncertainty <- if (identical(construction, "location-scale-linearized-pairs"))
            "Pairs frequencies perturb the joint influence of the profiled shift and corrected fit at fixed tuning."
          else
            "The Gaussian process includes the joint influence of the profiled shift and corrected fit at fixed tuning."
        if (family=="nplsqreg" && identical(construction,"location-scale-linearized-wild"))
          meta$wild_multiplier <- meta$resampling_law
        if (family=="nplsqreg" && identical(construction,"location-scale-linearized-wild"))
          meta$correction_uncertainty <- "Wild multipliers perturb the joint influence of the profiled shift and corrected fit at fixed tuning."
        if (family == "npreg" && identical(meta[["construction"]], "iterated")) {
          meta$conditioning <- "Fitted tuning and evaluation grid held fixed."
          meta$correction_uncertainty <- "Complete corrected observation rows include the pilot response contribution."
        }
        if (isTRUE(meta[["structural_band"]]) && family %in% c("npindex","npplreg","npscoef") &&
            !is.null(inf[["structural.pilot"]]))
          meta$correction_uncertainty <- "Includes the structural pilot contribution at fixed tuning."
        if (family %in% c("npcdens","npcdist") &&
            identical(meta[["resampling_law"]], "conditional-pilot") &&
            isTRUE(meta[["correction"]] %in% c("analytic", "jackknife", "lp-response"))) {
          meta$conditioning <- "Predictors, fitted tuning and response pilot law held fixed."
          meta$correction_uncertainty <- "Both terms of the corrected estimate vary with the resampled responses."
        }
      }
      # Publish this at creation. A missing field in an old serialized
      # object cannot establish which resampling operator produced it.
      if (identical(request$errors,"bootstrap") && identical(request$center,"bias-corrected")) {
        if (family %in% c("npreg", "npudens", "npudist") &&
            identical(options[["bias.control", exact = TRUE]][["construction", exact = TRUE]], "legacy"))
          meta$correction_uncertainty <- "Ordinary bootstrap spread. Correction uncertainty is omitted."
        else if (identical(meta[["construction"]], "index-polynomial-wild"))
          meta$correction_uncertainty <- "Common wild multipliers perturb both the link and its polynomial bias estimate."
        else if (identical(meta[["construction"]], "conditional-transport-score"))
          meta$correction_uncertainty <- paste("The pairs score includes the location and donor estimates",
            "and both sides of each displayed difference at fixed tuning.")
        else if (identical(meta[["construction"]], "group-cdf-pairs"))
          meta$correction_uncertainty <- "Pairs scores perturb the full corrected group CDF and both terms of each difference."
        else if (identical(meta[["correction"]],"lp-response"))
          meta$correction_uncertainty <- "Main and pilot response terms vary together at fixed tuning and predictors."
        else if (!length(inf) && family %in% c("npindex","nplsqreg","npcdens","npcdist") &&
                 (family != "nplsqreg" || length(bws[["tau"]]) == 1L ||
                  identical(attr(raw, "np_plot_display", exact = TRUE)[["caption"]][["construction"]],
                            "ordinary-spread"))) {
          meta$correction_uncertainty <- .np_plot_ordinary_note(family)
          if (family %in% c("npcdens", "npcdist") && identical(bws[["regtype"]], "lp") &&
              !identical(bws[["basis"]], "glp"))
            meta$conditioning <- paste("The fitted basis is", bws[["basis"]],
              "and the automatic LP response procedure requires GLP among its conditions.")
        }
      }
      critical <- inf[["critical.by.target"]]
      if (!is.null(critical)) meta$critical_value <- critical[[j]]
      if (identical(inf[["correction"]], "lp-response")) {
        meta$construction <- if (isTRUE(family.request[["response.draws"]]))
          inf[["construction"]] else "lp-response"
        row.info <- inf[["fitted.rows"]]
        if (!is.null(row.info)) {
          meta$fitted_rows <- row.info
          meta$conditioning <- sprintf(
            paste("Fixed predictors, tuning and response pilot law. Bernstein GLP degree %d.",
                  "Maximum fitted ridge %.8g. Constant predictor rows %s. Anchored rows %s."),
            bws$degree, row.info[["max.ridge"]], if (row.info[["constant"]]) "present" else "absent",
            if (row.info[["anchored"]]) "present" else "absent")
        }
        if (identical(meta$construction, "lp-response-direct-ranks"))
          meta$conditioning <- paste(c(meta$conditioning,
            "Direct ranks describe corrected curves drawn from the fitted response pilot.",
            "Whole-grid coverage of the generating surface can fall below nominal."), collapse = " ")
        meta$pilot_bandwidth <- inf[["pilot.bandwidth"]]
        meta$pilot_selection <- if (automatic.response)
          "Local-constant conditional density CV on the fitting rows (pilot seed 42)" else
          "Supplied pilot bandwidths"
      }
      id <- paste0("target_", nrow(targets) + 1L); owner <- paste0("inference_", length(inference) + 1L)
      box <- if (!is.null(publication)) publication$boxplot else .np_plot_data_field(o, "bxp")
      if (quantile && nt > 1L && is.list(box) && is.null(box$stats))
        box <- if (length(box) >= j) box[[j]] else NULL
      if (is.list(box) && !is.null(box$stats)) boxes[[id]] <- box
      quantity <- if (gradient) "derivative" else if (quantile) "quantile" else
        if (family == "npscoef" && request$coef) "coefficient" else switch(family,
          npudens = "density", npudist = "cdf", npcdens = "conditional_density",
          npcdist = "conditional_cdf", "mean")
      variable <- NA_character_
      if (gradient) {
        idx <- if (family == "npindex") j else variable.index
        if (family == "npscoef") idx <- .np_plot_data_field(options, "coef.index", 1L)
        vn <- bws$xnames
        variable <- vn[idx]
        if (length(variable) != 1L || is.na(variable))
          stop("plot derivative has no variable identity", call. = FALSE)
      }
      tau <- if (quantile) o$tau[j] else NA_real_
      label <- if (quantile) paste0(quantity, " (tau=", format(tau), ")") else
        if (gradient) paste0("Derivative: ", variable) else quantity
      multi_index <- integer(); derivative.order <- NA_integer_
      if (gradient) {
        coordinate <- which(names(coordinates$grid) == variable & coordinates$roles == "X")
        categorical <- length(coordinate) == 1L && is.factor(coordinates$grid[[coordinate]])
        if (categorical) {
          quantity <- "contrast"
          label <- paste("Contrast:", variable)
          meta$contrast <- .np_plot_data_contrast(coordinates$grid, coordinate)
          if (family == "npqreg") {
            definition <- .np_plot_quantile_contrast(bws)
            meta$contrast$operation <- definition$operation
            label <- sprintf("%s for %s (tau=%s)", definition$label, variable, format(tau))
          }
        } else {
          continuous <- bws$xnames
          numeric.x <- coordinates$roles == "X" & vapply(coordinates$grid, is.numeric, logical(1L))
          if (any(numeric.x)) continuous <- names(coordinates$grid)[numeric.x]
          derivative.order <- rep_len(as.integer(request$gradient_order), length(continuous))[match(variable, continuous)]
          if (family == "npindex") derivative.order <- 1L
          multi_index <- integer(length(bws$xnames))
          multi_index[match(variable, bws$xnames)] <- derivative.order
        }
      }
      term <- NA_character_
      if (family == "npscoef" && request$coef) {
        coefficient.names <- c("Intercept", bws[["xnames", exact = TRUE]])
        term <- coefficient.names[.np_plot_match_coef_index(
          .np_plot_data_field(options, "coef.index", 1L), length(coefficient.names))]
      }
      targets <- rbind(targets, .np_plot_data_target(id, quantity, label, term = term,
        variable = variable, inference_id = owner, tau = tau,
        order = derivative.order, multi_index = multi_index))
      ref.name <- if (gradient && selected.gc %in% gc) sub("err$", "bias.corrected", selected.gc) else
        if (gradient) "gradient.bias.corrected" else "bias.corrected"
      ref.raw <- o[[ref.name, exact = TRUE]]
      if (!is.null(publication)) ref.raw <- publication$corrected
      if (!is.null(rows)) ref.raw <- rows$corrected
      if (request$center != "bias-corrected") ref.raw <- NULL
      if (length(dim(ref.raw)) == 2L) ref.raw <- ref.raw[, j]
      if (is.null(ref.raw) && quantile && !is.null(o$bias) && request$center == "bias-corrected")
        ref.raw <- estimate[, j] - if (is.matrix(o$bias)) o$bias[, j] else o$bias
      corrected <- .np_plot_data_vector(ref.raw, n, unavailable = TRUE)
      # Only an exact provider SE belongs to its center. A score inversion
      # can publish settings and retain the ordinary fit SE separately.
      se.raw <- .np_plot_data_field(inf, "se")
      provider.se <- !is.null(se.raw)
      if (!provider.se)
        se.raw <- if (!is.null(publication)) publication$std_error else
          o[[".plot_std_error", exact = TRUE]]
      if (is.null(se.raw) && gradient && family %in% c("npcdens", "npcdist") &&
          is.matrix(o$congerr)) se.raw <- o$congerr[, variable.index]
      # The incumbent smooth-coefficient provider exposes mean SEs, not beta
      # SEs. Never label a mean SE as uncertainty for a coefficient curve.
      if (family == "npscoef" && request$coef && !provider.se) se.raw <- NULL
      if (is.matrix(se.raw)) se.raw <- se.raw[, j]
      se <- .np_plot_data_vector(se.raw, n, unavailable = TRUE)
      meta$std_error_reference <- if (provider.se) request$center else "estimate"
      value <- .np_plot_data_values(estimate[, j], id, corrected, se)
      reference <- if (request$center == "bias-corrected") corrected else estimate[, j]
      bands <- list()
      if (request$errors != "none") {
        requested <- if (request$band == "all") c("pointwise", "simultaneous", "bonferroni") else request$band
        available <- inf$bands
        encoding <- "endpoints"
        if (is.null(available)) {
          available <- if (!is.null(publication)) publication$bands else
            .np_plot_data_field(o, ".plot_band_widths", o$band.errors)
          encoding <- "widths"
          if (is.null(publication) && gradient && family %in% c("npcdens", "npcdist") &&
              !is.null(available) && !all(requested %in% names(available)))
            available <- available[[variable.index]]
          if (quantile && !is.null(available)) {
            if (!is.null(publication) || !is.null(o[[".plot_band_widths", exact = TRUE]])) {
              if (!all(requested %in% names(available))) available <- available[[j]]
            } else available <- available[[if (gradient) paste0("gradient", variable.index) else "quantile"]][[j]]
          }
        }
        if (!is.null(available) && all(requested %in% names(available))) {
          bands <- lapply(available[requested], function(a)
            .np_plot_data_endpoints(.np_plot_data_band_matrix(a, j), reference, encoding))
        } else {
          if (length(requested) != 1L)
            stop("all-band plot publication is incomplete at the provider boundary", call. = FALSE)
          error.field <- if (selected.gc %in% gc && gradient) selected.gc else if (quantile) "quanterr" else
            if (gradient) "gerr" else switch(family,npudens="derr",npudist="derr",
              npcdens="conderr",npcdist="conderr","merr")
          error <- o[[error.field, exact = TRUE]]
          encoding <- if (family %in% c("npplreg", "npscoef") && !gradient) "widths" else "offsets"
          # Surfaces historically use positive widths except modern signed UD payloads.
          surface <- isTRUE(request$perspective) && ncol(coordinates$grid) == 2L &&
            all(vapply(coordinates$grid, function(z) length(unique(z)) > 1L, TRUE))
          if (surface && family == "npreg") encoding <- "widths"
          if (surface && family %in% c("npudens", "npudist") && is.null(inf$bands)) encoding <- "widths"
          if (family == "npindex" && gradient) {
            error <- cbind(o$glerr[, j], o$gherr[, j]); encoding <- "endpoints"
          } else if (!is.null(rows)) {
            error <- rows$widths; encoding <- "widths"
          } else if (is.null(error) && all(is.na(estimate[, j]))) {
            error <- matrix(NA_real_, n, 2L)
          } else error <- .np_plot_data_band_matrix(error, j)
          bands[[requested]] <- .np_plot_data_endpoints(error, reference, encoding)
        }
      }
      family_id <- paste0("family_", length(families) + 1L)
      members <- data.frame(panel_id = panel_id, row_id = seq_len(n), target_id = id)
      families[[family_id]] <- list(event = "coverage of the requested finite target rows",
        scope = meta$scope, members = members)
      interval <- .np_plot_data_intervals(bands, id, request$alpha, family_id,
        display.only = identical(meta$coverage_status, "normal-SD variability"))
      if (isTRUE(meta$calibration_details$diagnostic_only) ||
          identical(meta$calibration_details$attainable, FALSE))
        interval$status <- rep("diagnostic_only", nrow(interval))
      if (!is.null(reg.request)) {
        if (identical(recipe[["method"]], "bootstrap") &&
            isTRUE(recipe[["bootstrap"]] %in% c("fixed", "geom"))) {
          block <- inf[["block.selection"]]
          if (identical(block[["method"]], recipe[["bootstrap"]]))
            meta$block_length <- block[["length"]]
        }
        if (isTRUE(reg.request[["ordinary.bootstrap.sd"]])) {
          if (!identical(meta$construction,"ordinary-bootstrap-sd") && !all(interval$status=="undefined"))
            stop("Regression bootstrap did not publish the selected SD construction.",call.=FALSE)
          meta <- .np_plot_family_components(meta,interval,request,family)
        } else meta <- .np_reg_interval_components(meta,recipe,names(bands),reg.request$interval,inf,interval,gradient,n)
        if (identical(recipe$band,"pmzsd")) interval$band[] <- "pointwise"
      } else if (!is.null(family.request)) {
        meta <- .np_plot_family_components(meta, interval, request, family)
        interval$band[interval$band == "pmzsd"] <- "pointwise"
      }
      values <- rbind(values, value); intervals <- rbind(intervals, interval)
      inference[[owner]] <- meta
    }
    }
    display <- list(kind = if (isTRUE(request$perspective) && ncol(coordinates$grid) == 2L &&
      all(vapply(coordinates$grid, function(z) length(unique(z)) > 1L, TRUE))) "surface" else "curve",
      boxplots = boxes)
    display <- .np_plot_data_display(raw, coordinates, display)
    published <- attr(raw, "np_plot_display", exact = TRUE)
    if (!is.null(published$axes)) {
      display <- .np_plot_data_panel_graphics(display, published, family, coordinates,
        targets[seq.int(panel.first, nrow(targets)), , drop = FALSE], bws)
    }
    panels[[panel_id]] <- .np_plot_data_panel(coordinates$grid, coordinates$roles,
      values, intervals, display)
  }
  if (!is.null(family.request)) request <- .np_plot_family_request_record(request, family.request)
  if (!is.null(reg.request)) request <- .np_plot_family_request_record(request, reg.request)
  exclusions <- if (inherits(bws, "pljointbandwidth"))
    lapply(panels, function(p) p$values$row_id[!is.finite(p$values$estimate)])
  .np_plot_data(family, request, panels, targets, inference, families, family_exclusions = exclusions)
}

.np_plot_data_finish <- function(value, bws, options, method, random_seed = 42L) {
  output <- .np_plot_data_field(options, "plot.behavior", "plot")
  if (identical(output, "plot")) {
    if (identical(options$renderer, "rgl")) return(value)
    return(invisible(NULL))
  }
  if (identical(method, .np_plot_compat_dispatch)) method <- .np_plot_engine_for_bws(bws)
  result <- .np_plot_data_from_engine(value, bws, options, method)
  shape <- attr(value, "np.shape.plot", exact = TRUE)
  if (!is.null(shape)) {
    result$diagnostics$shape <- shape$diagnostics
    result$panels[[1L]]$display$shape <- list(estimate = shape$estimate,
      legend = shape$legend, construction = shape$construction, interval_owner = "unrestricted")
    if (!is.null(shape$corrected.fit)) result <- .np_shape_band_finish(result, shape$corrected.fit)
  }
  result$request$random_seed <- random_seed
  support <- attr(value, "np.plot.factor.support", exact = TRUE)
  if (!is.null(support)) result$diagnostics$factor_support <- support
  result
}

.np_plot_data_frame_bands <- function(frame, request) {
  if (request$errors == "none") return(list())
  requested <- if (request$band == "all")
    c("pointwise", "simultaneous", "bonferroni") else request$band
  out <- setNames(vector("list", length(requested)), requested)
  for (band in requested) {
    keys <- paste0(band, c(".lower", ".upper"))
    if (!all(keys %in% names(frame)) && length(requested) == 1L)
      keys <- c("lower", "upper")
    if (!all(keys %in% names(frame)))
      stop("plot frame is missing requested endpoints", call. = FALSE)
    out[[band]] <- as.matrix(frame[keys])
  }
  out
}

.np_plot_data_from_conmode <- function(raw, request, gradients = FALSE, style = list(), interval.request = NULL) {
  legend <- if ("legend" %in% names(style)) style[["legend"]] else TRUE
  style$legend <- NULL
  style <- style[!vapply(style, is.null, logical(1L))]
  panels <- list(); targets <- .np_plot_data_targets(); inference <- families <- list(); exclusions <- list()
  surface <- !is.null(raw$surface) && !is.null(raw$grid)
  frames <- if (surface) list(raw$surface) else raw
  for (i in seq_along(frames)) {
    d <- frames[[i]]; panel_id <- paste0("panel_", i); id <- paste0("target_", i)
    owner <- paste0("inference_", i); family_id <- paste0("family_", i)
    if (!is.data.frame(d)) stop("invalid class-probability plot frame", call. = FALSE)
    if (surface) {
      grid <- data.frame(raw$grid$values[[1L]][d$grid_index1],
                         raw$grid$values[[2L]][d$grid_index2])
      names(grid) <- raw$grid$variables
      if (ncol(raw$held)) grid <- cbind(grid, raw$held[rep(1L, nrow(d)), , drop = FALSE])
      display <- list(kind = "surface", dimensions = raw$grid$dims, coordinates = c("eval_1", "eval_2"))
    } else {
      grid <- attr(d, "plot.grid", exact = TRUE)
      if (is.null(grid)) {
        grid <- data.frame(d$x); names(grid) <- as.character(d$variable[1L])
      }
      display <- list(kind = "curve", coordinates = paste0("eval_", match(as.character(d$variable[1L]), names(grid))))
    }
    exclusions[[panel_id]] <- which(!complete.cases(grid))
    estimate <- d[[if (gradients) "effect" else "probability"]]
    corrected <- if (request$center == "bias-corrected") d$center else rep(NA_real_, nrow(d))
    se <- .np_plot_data_vector(d$stderr, nrow(d), unavailable = TRUE)
    values <- .np_plot_data_values(estimate, id, corrected, se)
    intervals <- .np_plot_data_intervals(.np_plot_data_frame_bands(d, request),
      id, request$alpha, family_id)
    families[[family_id]] <- list(event = "coverage of the requested target rows",
      scope = "finite grid within panel and response level",
      members = data.frame(panel_id = panel_id, row_id = seq_len(nrow(d)), target_id = id))
    level <- if (!is.null(d$level)) as.character(d$level[1L]) else as.character(raw$level)
    quantity <- if (gradients && is.factor(d$x)) "probability_contrast" else
      if (gradients) "probability_derivative" else "class_probability"
    targets <- rbind(targets, .np_plot_data_target(id, quantity,
      paste(quantity, level), variable = if (gradients) as.character(d$variable[1L]) else NA_character_,
      level = level, order = if (gradients && !is.factor(d$x)) 1L else NA_integer_,
      inference_id = owner))
    inference[[owner]] <- .np_plot_data_metadata(
      list(band.calibration = attr(d, "band.calibration", exact = TRUE),
           inference = attr(d,"probability.inference",exact=TRUE)), request)
    if (!is.null(attr(d,"probability.inference",exact=TRUE)) &&
        !identical(inference[[owner]]$construction,"ordinary-bootstrap-sd"))
      inference[[owner]]$correction_uncertainty <-
        if (identical(attr(d,"probability.inference",exact=TRUE)[["construction"]],"class-calibrated-pairs"))
          "Joint linearized pairs for the normalized smoother and affine pilot, calibrated to smoothed Bernoulli variance."
        else if (identical(inference[[owner]]$construction, "class-mixed-score"))
          "Pairs scores perturb the within-group local probability and its fitted design. Limits invert an approximate Bernoulli score with Bennett protection at rare probabilities."
        else if (identical(inference[[owner]]$construction, "class-group-pairs"))
          "Case scores perturb the complete within-group proportion. Binomial inversion protects sparse and pure groups."
        else if (identical(inference[[owner]]$construction,"class-refitted-pairs"))
          "Case frequencies vary both the affine pilot and normalized class residual mean at fixed tuning."
        else "Joint indicator correction with smoothed Bernoulli variance."
    if (identical(inference[[owner]]$construction,"class-refitted-pairs"))
      inference[[owner]]$block_length <- attr(d,"probability.inference",exact=TRUE)[["block.length"]]
    if (isTRUE(inference[[owner]]$resampling_law %in% c("mammen","rademacher")))
      inference[[owner]]$wild_multiplier <- inference[[owner]]$resampling_law
    if (identical(quantity, "probability_contrast"))
      inference[[owner]]$contrast <- .np_plot_data_contrast(grid,
        match(as.character(d$variable[1L]), names(grid)))
    if (length(style)) {
      display$style <- style
      if (!surface && length(frames) > 1L && !is.null(style$main))
        display$style$main <- .np_plot_conmode_panel_title(style$main, names(frames)[i])
    }
    label <- paste0("Pr(Y=", level, "|X=x)")
    defaults <- if (surface) list(main = label, xlab = names(grid)[1L], ylab = names(grid)[2L],
                                  zlab = "Probability") else
      list(main = if (gradients) paste("Effect on", label) else label,
        xlab = as.character(d$variable[1L]),
        ylab = if (gradients) .np_plot_gradient_axis_label(label, as.character(d$variable[1L]),
          categorical = is.factor(d$x)) else "Probability")
    display$graphics_defaults <- defaults
    display$graphics <- utils::modifyList(defaults, style[intersect(names(style), names(defaults))])
    if (!is.null(display$style$main)) display$graphics$main <- display$style$main
    display["legend"] <- list(legend)
    if (request$errors != "none") display$caption <- list(band = request$band)
    if (!is.null(attr(d,"probability.inference",exact=TRUE)))
      display$caption$construction <- .np_class_legend_method(attr(d,"probability.inference",exact=TRUE))
    panels[[panel_id]] <- .np_plot_data_panel(grid, rep("X", ncol(grid)), values, intervals, display)
  }
  .np_plot_data_direct(interval.request, "npconmode", request, panels, targets, inference, families,
                family_exclusions = exclusions)
}

.np_plot_data_from_copula <- function(raw, request, density = FALSE, view = "surface", style = list(), interval.request = NULL) {
  legend <- if ("legend" %in% names(style)) style[["legend"]] else TRUE
  style$legend <- NULL
  style <- style[!vapply(style, is.null, logical(1L))]
  frames <- if (is.data.frame(raw)) setNames(list(raw), view) else raw
  panels <- list(); targets <- .np_plot_data_targets(); inference <- families <- list()
  for (i in seq_along(frames)) {
    d <- frames[[i]]; panel_id <- paste0("panel_", i); id <- paste0("target_", i)
    owner <- paste0("inference_", i); family_id <- paste0("family_", i)
    if (!is.data.frame(d) || !all(c("u1", "u2") %in% names(d)))
      stop("invalid copula plot coordinates", call. = FALSE)
    empirical <- identical(names(frames)[i], "empirical")
    this.density <- density || identical(names(frames)[i], "density")
    grid <- d[c("u1", "u2")]
    estimate <- if (empirical) rep(NA_real_, nrow(d)) else d$copula
    corrected <- if (!empirical && request$center == "bias-corrected") d$center else rep(NA_real_, nrow(d))
    values <- .np_plot_data_values(estimate, id, corrected)
    if (empirical) values$status <- "display_only"
    bands <- if (empirical) list() else .np_plot_data_frame_bands(d, request)
    intervals <- .np_plot_data_intervals(bands, id, request$alpha, family_id)
    quantity <- if (empirical) "empirical_probability_pair" else
      if (this.density) "copula_density" else "copula_cdf"
    targets <- rbind(targets, .np_plot_data_target(id, quantity, inference_id = owner))
    families[[family_id]] <- list(event = "coverage of the requested target rows",
      scope = "finite probability grid", members = data.frame(panel_id = panel_id,
        row_id = seq_len(nrow(d)), target_id = id))
    inference[[owner]] <- .np_plot_data_metadata(
      list(band.calibration = attr(d, "band.calibration", exact = TRUE)), request)
    if (empirical) inference[[owner]]$errors <- "none"
    display <- list(kind = if (empirical || view == "sample") "scatter" else "surface",
      view = if (view == "all") if (this.density) "surface" else if (empirical) "empirical" else "contour" else view)
    panel.style <- style
    panel.style$copula_zlim <- NULL
    # The contour and perspective in the four-view plot share one numerical grid.
    if (view == "all" && !this.density && !empirical)
      display$companion_surface <- list(theta = style$theta, phi = style$phi,
        col = style$col, border = style$border, zlim = style$copula_zlim,
        zlab = "Copula", main = "Copula")
    surface <- display$kind == "surface" && !display$view %in% c("contour", "image")
    if (!surface) panel.style[c("phi", "theta", "zlab", "border", "zlim")] <- NULL
    if (!surface && display$view != "image") panel.style$col <- NULL
    if (display$view == "image" && is.null(panel.style$col))
      panel.style$col <- grDevices::hcl.colors(100L, palette = "viridis")
    if (empirical) panel.style$cex <- .np_plot_cex("copula_pair")
    limits <- intersect(names(panel.style), c("xlim", "ylim", "zlim"))
    if (length(limits)) display$style <- panel.style[limits]
    label <- if (this.density) "Copula Density" else "Copula"
    defaults <- list(xlab = "u1", ylab = "u2", main = .npcopula_default_plot_main(label, display$view))
    if (surface) defaults$zlab <- label
    display$graphics_defaults <- defaults
    display$graphics <- utils::modifyList(defaults, panel.style[setdiff(names(panel.style), limits)])
    display["legend"] <- list(legend)
    if (!empirical && request$errors != "none") display$caption <- list(band = request$band)
    panels[[panel_id]] <- .np_plot_data_panel(grid, rep("probability", 2L), values, intervals, display)
  }
  .np_plot_data_direct(interval.request, "npcopula", request, panels, targets, inference, families)
}

.np_plot_data_from_iv <- function(spec, variable) {
  grid <- data.frame(spec$curve.args$x)
  names(grid) <- variable
  id <- "target_1"
  target <- .np_plot_data_target(id, if (spec$gradients) "structural_derivative" else "structural_mean",
    variable = if (spec$gradients) names(grid) else NA_character_,
    order = if (spec$gradients) 1L else NA_integer_)
  display <- list(kind = "iv", curve_args = spec$curve.args[setdiff(names(spec$curve.args), c("x", "y"))],
    frame_args = spec$frame.args, continuous = spec$continuous,
    overlay = if (spec$overlay) data.frame(x = spec$overlay.x, y = spec$overlay.y) else NULL,
    overlay_args = spec$overlay.args, rug = if (spec$rug) spec$rug.x else NULL)
  panel <- .np_plot_data_panel(grid, "Z", .np_plot_data_values(spec$curve.args$y, id),
    .np_plot_data_empty_intervals(), display)
  request <- list(errors = "none", gradients = spec$gradients)
  if (length(spec$conditioning)) request$conditioning <- spec$conditioning
  if (!is.null(spec$shape)) {
    panel$display$iv_constraint <- spec$shape
    target$label <- paste(if (spec$shape$enforced) "Shape-constrained" else "Tilted",
                          if (spec$gradients) "structural derivative" else "structural function")
  }
  .np_plot_data(spec$family, request, list(panel_1 = panel), target)
}

.np_plot_data_direct <- function(interval.request, family, request, panels, targets,
                                 inference, families, family_exclusions = list()) {
  if (!is.null(interval.request)) {
    for (pid in names(panels)) {
      tab <- panels[[pid]]$intervals
      for (tid in unique(tab$target_id)) {
        owner <- targets$inference_id[match(tid, targets$target_id)]
        if (family == "npconmode" && is.null(inference[[owner]]$correction_uncertainty) && identical(request$errors,"bootstrap") &&
            identical(request$center,"bias-corrected"))
          inference[[owner]]$correction_uncertainty <-
            .np_plot_ordinary_note(family)
        inference[[owner]] <- .np_plot_family_components(inference[[owner]],
          tab[tab$target_id == tid, , drop = FALSE], request, family)
      }
      tab$band[tab$band == "pmzsd"] <- "pointwise"
      panels[[pid]]$intervals <- tab
    }
    request <- .np_plot_family_request_record(request, interval.request)
  }
  .np_plot_data(family, request, panels, targets, inference, families,
                family_exclusions = family_exclusions)
}

# Convert the owner's native axis identities to panel-local graphics. This runs
# only when materializing a saved result. Statistical target labels stay intact.
.np_plot_data_panel_graphics <- function(display, published, family, coords, targets, bws) {
  cols <- display$columns
  roles <- coords$roles
  axes <- names(coords$grid)
  for (role in unique(roles)) {
    i <- which(roles == role)
    labels <- published$axes[[role]]
    if (length(labels) == length(i)) {
      use <- !is.na(labels) & nzchar(labels)
      axes[i[use]] <- labels[use]
    }
  }
  style <- published$style
  surface <- identical(display$kind, "surface") && length(cols) == 2L
  defaults <- list(main = "")
  if (surface) {
    defaults$xlab <- axes[cols[1L]]
    defaults$ylab <- axes[cols[2L]]
    defaults$zlab <- published$surface_label[1L]
    if (is.null(style$zlim)) defaults$zlim <- published$surface_zlim
  } else {
    col <- cols[1L]
    z <- identical(roles[col], "Z")
    defaults$xlab <- axes[col]
    labels <- published$value_label
    ylabels <- lapply(seq_len(nrow(targets)), function(i) {
      t <- targets[i, , drop = FALSE]
      base <- labels[1L]
      slope <- t$quantity %in% c("derivative", "contrast")
      if (family == "npreg") {
        base <- .np_plot_regression_section_ylab(base, t$variable, slope,
          t$quantity == "contrast", t$order)
      } else if (family == "npqreg" && t$quantity == "contrast") {
        base <- .np_plot_quantile_contrast(bws)$label
      } else if (slope && family != "npscoef") {
        predictor <- t$variable
        j <- match(predictor, bws$xnames)
        design <- bws[["index.design", exact = TRUE]]
        if (family == "npindex" && !is.null(design) && isTRUE(design$factor.columns[j]))
          predictor <- paste0(predictor, " (contrast)")
        base <- .np_plot_gradient_axis_label(base, predictor,
          order = if (is.na(t$order)) 1L else t$order, categorical = t$quantity == "contrast")
      }
      base
    })
    defaults$ylab <- ylabels[[1L]]
    if (length(ylabels) > 1L) display$target_ylab <- setNames(ylabels, targets$target_id)
  }
  if (!surface && !is.null(published$common_ylim)) defaults$ylim <- published$common_ylim
  display$graphics_defaults <- defaults
  graphics <- defaults
  keys <- c(names(defaults), "sub", "xlim", "ylim", if (surface) "zlim")
  for (key in keys) {
    source <- if (!surface && z && key == "xlab") "zlab" else
      if (!surface && z && key == "xlim") "zlim" else key
    if (!is.null(style[[source]])) graphics[[key]] <- style[[source]]
  }
  display$graphics <- graphics
  display["legend"] <- published["legend"]
  display$caption <- published$caption
  display
}
