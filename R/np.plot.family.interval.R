# The public boundary selects an existing provider. Keep literal density
# calibration names until the kernel-specific selector has inspected them.
.np_plot_interval_families <- c(
  plot.npdensity = "npudens", plot.bandwidth = "npudens",
  plot.npdistribution = "npudist", plot.dbandwidth = "npudist",
  plot.condensity = "npcdens", plot.conbandwidth = "npcdens",
  plot.condistribution = "npcdist", plot.condbandwidth = "npcdist",
  plot.plregression = "npplreg", plot.plbandwidth = "npplreg",
  plot.pljointregression = "npplreg", plot.pljointbandwidth = "npplreg",
  plot.singleindex = "npindex", plot.sibandwidth = "npindex",
  plot.smoothcoefficient = "npscoef", plot.scbandwidth = "npscoef",
  plot.qregression = "npqreg", plot.lsqregression = "nplsqreg",
  plot.conmode = "npconmode", plot.npcopula = "npcopula"
)

# Select a published construction by target. Its existing provider owns
# the precise kernel, probability, resampling and model admission checks.
.np_plot_quantile_default <- function(bws, gradients, errors, tau) {
  if (identical(errors, "asymptotic")) {
    if (!gradients) return("score-envelope")
    return(NULL)
  }
  if (bws$xncon < bws$xndim) return("rank-envelope")
  if (gradients) return("smoothing-envelope")
  if (identical(bws$type, "fixed") && bws$cxkerorder == 2L &&
      (identical(bws$regtype, "lc") || isTRUE(bws$degree == 0L)))
    return("score-envelope")
  # The Gaussian generalized-neighbour upper quartile has a refitted
  # rank band, but no qualified polynomial inversion bracket.
  if (identical(bws$cxkertype, "beta") ||
      (identical(bws$type, "generalized_nn") && identical(bws$cxkertype, "gaussian") &&
       bws$cxkerorder == 2L && (identical(bws$regtype,"lc") || isTRUE(bws$degree == 0L)) &&
       any(tau %in% .75) && all(tau %in% c(.5,.75)))) return("rank-envelope")
  "cdf-inversion"
}

.np_plot_family_interval_request <- function(dots, family, structural.bands = FALSE,
                                             quantile.bws = NULL) {
  supplied <- as.character(intersect(names(dots), c("interval", "band", "boot.control", "random.seed")))
  interval <- dots[["interval", exact = TRUE]]
  band <- dots[["band", exact = TRUE]]
  control <- dots[["boot.control", exact = TRUE]]
  if ("plot.errors.boot.calibration" %in% names(dots))
    stop("replace plot.errors.boot.calibration with the plot interval argument", call. = FALSE)
  if (inherits(control, "np_boot_control") && "calibration" %in% names(control)) {
    old <- .np_plot_boot_calibration(control)
    marginal <- family %in% c("npudens", "npudist")
    replacement <- if (marginal) switch(old,
      absolute = if (family == "npudens") old else "symmetric-sd",
      `separate-tails` = if (family == "npudens") old else "asymmetric-sd",
      `percentile-tails` = if (family == "npudens") old,
      `symmetric-sd` =, `asymmetric-sd` = old,
      `tail-envelope` = "asymmetric-sd-envelope",
      `smoothed-percentile` = "outer-calibrated-percentile")
    else if (family %in% c("npcdens", "npcdist") && old %in% c("symmetric-sd", "asymmetric-sd")) old
    action <- if (old == "default") "omit interval to retain the default"
      else if (old == "legacy" && marginal)
        sprintf("use bias.control=np_%s_bias_control(construction='legacy')", substring(family, 3L))
      else if (!is.null(replacement)) sprintf("use interval='%s' where supported", replacement)
      else if (old %in% c("symmetric-sd", "absolute"))
        "for a simultaneous asymptotic band use errors='asymptotic', band='simultaneous', interval='symmetric-sd'"
      else sprintf("the previous calibration '%s' is unavailable for %s", old, family)
    stop(sprintf("rebuild boot.control without its calibration field. %s", action), call. = FALSE)
  }
  if (is.character(band) && length(band) == 1L && !is.na(band) && band == "pmzsd")
    stop("use interval='normal-sd', band='pointwise' in place of band='pmzsd'", call. = FALSE)
  if (!is.null(interval) && is.character(interval)) interval <- as.character(interval)
  if (family == "npcdist" && isTRUE(dots[["quantreg"]])) family <- "npqreg"
  if (family == "npqreg" && !identical(dots[["quantreg"]], FALSE) &&
      identical(dots[["center"]], "bias-corrected") &&
      isTRUE(dots[["errors"]] %in% c("bootstrap", "asymptotic")) &&
      is.null(interval) && is.null(dots[["bias.control"]]) && !is.null(quantile.bws))
    interval <- .np_plot_quantile_default(quantile.bws, isTRUE(dots[["gradients"]]), dots[["errors"]], dots[["tau"]])
  if (family == "nplsqreg" && is.null(interval) &&
      identical(dots[["errors", exact = TRUE]], "asymptotic") &&
      identical(dots[["center", exact = TRUE]], "bias-corrected") &&
      is.null(dots[["bias.control", exact = TRUE]]))
    interval <- "symmetric-sd"
  dots$interval <- NULL
  dots$.np.interval.request <- list(interval = interval, supplied = supplied)
  if (is.null(interval)) return(dots)
  choices <- c("normal-sd", "percentile", "symmetric-sd", "asymmetric-sd",
               "asymmetric-sd-envelope", "outer-calibrated-percentile")
  if (family == "npudens") choices <- c(choices, "smoothed-sd")
  if (family != "npcopula") choices <- c(choices, "sd")
  if (family %in% c("npudens", "npudist", "npcdens", "npcdist"))
    choices <- c(choices, "reference-pairs")
  if (family %in% c("npudist", "npqreg")) choices <- c(choices, "score-envelope")
  if (family %in% c("npqreg","nplsqreg")) choices <- c(choices, "smoothing-envelope")
  if (family %in% c("nplsqreg", "npqreg")) choices <- c(choices, "rank-envelope")
  if (family == "nplsqreg") choices <- c(choices, "basic-envelope", "basic-local-envelope")
  if (family == "npqreg") choices <- c(choices, "cdf-inversion")
  if (family == "npudens")
    choices <- c(choices, "absolute", "separate-tails", "percentile-tails")
  if (!is.character(interval) || length(interval) != 1L || is.na(interval) ||
      !interval %in% choices)
    stop(sprintf("unsupported interval construction for %s", family), call. = FALSE)
  method <- .np_plot_scalar_match(.np_plot_data_field(dots, "errors", "none"),
                                  c("none", "asymptotic", "bootstrap"), "errors")
  if (method == "none")
    stop("an explicit interval requires bootstrap or asymptotic errors", call. = FALSE)
  scope <- if (!"band" %in% supplied) "pointwise" else
    .np_plot_scalar_match(band, c("pointwise", "simultaneous", "bonferroni", "all"), "band")
  if (!"band" %in% supplied && isTRUE(dots[["bootstrap", exact = TRUE]] %in%
      c("smoothed-q6", "smoothed-beta-binomial")))
    stop("this smoothed density bootstrap requires an explicit band scope", call. = FALSE)
  if (is.null(scope)) stop("an explicit interval requires a valid band scope", call. = FALSE)
  corrected <- identical(.np_plot_scalar_match(.np_plot_data_field(dots, "center", "estimate"),
                                                c("estimate", "bias-corrected"), "center"), "bias-corrected")
  bias <- dots[["bias.control", exact = TRUE]]
  if (!is.null(bias) && !is.list(bias))
    stop("bias.control must be created by the corresponding family constructor", call. = FALSE)
  if (corrected && method == "bootstrap" && interval == "percentile" &&
      ((family == "npudens" && inherits(bias, "np_udens_bias_control")) ||
       (family == "npudist" && inherits(bias, "np_udist_bias_control"))) &&
      identical(bias[["construction", exact = TRUE]], "legacy"))
    .np_plot_percentile_correction_error()
  if (family == "npqreg" && corrected && method == "bootstrap" &&
      interval %in% c("sd","percentile") && is.null(bias) && !identical(dots[["quantreg"]], FALSE) &&
      !isTRUE(dots[["proper"]]) &&
      (is.null(dots[["bootstrap"]]) || isTRUE(dots[["bootstrap"]] %in% c("inid","fixed","geom"))) &&
      .np_plot_quantile_root_eligible(quantile.bws, .np_plot_data_field(dots, "tau", .5))) {
    dots$.np.interval.request$median.roots <- TRUE
    dots$band <- scope
    return(dots)
  }
  if (interval == "smoothed-sd") {
    if (!corrected || !is.null(bias) || !.np_marginal_draw_eligible(quantile.bws) ||
        !method %in% c("asymptotic", "bootstrap") ||
        (!is.null(dots[["bootstrap"]]) && !identical(dots[["bootstrap"]], "inid")))
      stop("smoothed-sd requires a bias-corrected scalar density with fixed, unbounded Gaussian2 smoothing and Gaussian errors or independent pairs.", call. = FALSE)
    dots$.np.interval.request$marginal.draws <- TRUE
    dots$band <- scope
    return(dots)
  }
  if (corrected && family %in% c("npudens","npudist") && is.null(bias) &&
      interval %in% c("sd","percentile") && .np_marginal_draw_eligible(quantile.bws) &&
      ((method == "asymptotic" && interval == "sd") ||
       (method == "bootstrap" && (is.null(dots[["bootstrap"]]) ||
          isTRUE(dots[["bootstrap"]] %in% c("inid","fixed","geom")))))) {
    dots$.np.interval.request$marginal.draws <- TRUE
    dots$band <- scope
    return(dots)
  }
  if (corrected && method == "bootstrap" && interval == "percentile" &&
      family %in% c("npcdens", "npcdist") && !is.null(quantile.bws) &&
      inherits(bias, "np_conditional_bias_control") &&
      .np_conditional_lc_default_model(quantile.bws, dots) &&
      !any(vapply(dots[intersect(names(dots), c("proper", "gradients", "factor.boxplot"))], isTRUE, logical(1))) &&
      identical(.np_plot_data_field(dots, "bootstrap", "inid"), "inid")) {
    protected <- if (family == "npcdens") "density-spacing" else "pairs-score"
    if (identical(bias, np_conditional_bias_control(protected)))
      stop(sprintf(paste("The %s construction includes protection beyond empirical percentiles.",
                         "To use it, omit interval and specify band='%s'."), protected, scope),
           call. = FALSE)
  }
  if (corrected && interval == "sd" && method == "asymptotic" &&
      family %in% c("npcdens","npcdist") && !is.null(quantile.bws) &&
      .np_conditional_lc_default_model(quantile.bws, dots) &&
      !any(vapply(dots[intersect(names(dots), c("gradients","proper","factor.boxplot"))], isTRUE, logical(1))) &&
      identical(bias, np_conditional_bias_control(if (family == "npcdens") "jackknife" else "analytic"))) {
    dots$.np.interval.request$conditional.gaussian.sd <- TRUE
    dots$band <- scope
    return(dots)
  }
  specialized <- corrected && (family %in% c("npudens", "npudist") ||
                    inherits(bias, "np_conditional_bias_control")) &&
    !identical(bias[["construction", exact = TRUE]], "legacy")
  if (corrected && method == "bootstrap" && interval %in% c("sd", "percentile") &&
      family %in% c("npcdens", "npcdist") && !is.null(quantile.bws) &&
      .np_conditional_lp_eligible(quantile.bws, explicit = !is.null(bias)) &&
      (is.null(bias) || (inherits(bias, "np_conditional_bias_control") &&
                         identical(bias[["construction"]], "lp-response"))) &&
      !any(c("boot.control", "plot.errors.boot.method", "plot.errors.boot.wild",
             "plot.errors.boot.nonfixed", "plot.errors.boot.blocklen", "plot.errors.boot.calibration") %in% names(dots)) &&
      !any(vapply(dots[intersect(names(dots), c("proper","quantreg","gradients","factor.boxplot"))], isTRUE, logical(1))) &&
      (is.null(dots[["bootstrap"]]) || identical(dots[["bootstrap"]], "conditional-pilot"))) {
    if (!is.null(bias[["simultaneous"]]) && scope != "pointwise")
      stop("The explicit conditional-response interval conflicts with the supplied simultaneous safeguard.", call.=FALSE)
    dots$.np.interval.request$response.draws <- TRUE
    dots$.np.interval.request$law.supplied <- "bootstrap" %in% names(dots)
    dots$band <- scope
    return(dots)
  }
  calibration <- NULL
  if (interval == "sd") {
    if (!corrected) {
      if (method=="bootstrap" &&
          (family %in% c("npudens","npudist","npcdens","npcdist","npindex","npconmode") ||
           (family %in% c("npplreg","npscoef") && !isTRUE(dots[["coef"]]) &&
            !inherits(quantile.bws,"pljointbandwidth")) ||
           (family=="nplsqreg" && inherits(quantile.bws,"lsqregressionbandwidth")) ||
           (family=="npqreg" && length(.np_plot_data_field(dots,"tau",.5))==1L)) &&
          is.null(bias) && !isTRUE(dots[["proper"]])) {
        dots$.np.interval.request$ordinary.bootstrap.sd <- TRUE
        dots$band <- scope
        return(dots)
      }
      dots$.np.interval.request <- .np_plot_ordinary_sd_request(dots$.np.interval.request, method, scope)
      dots$band <- if (method == "bootstrap") "pmzsd" else scope
      return(dots)
    }
    index.scale <- family == "npindex" && .np_index_moving_pilot(quantile.bws) &&
      (length(quantile.bws[["beta"]]) == 1L || method == "asymptotic" ||
       is.null(dots[["bootstrap"]]) || identical(dots[["bootstrap"]],"wild"))
    if (structural.bands && (family %in% c("npplreg","npscoef") || index.scale) && is.null(bias)) {
      dots$.np.interval.request$structural.sd <- TRUE
      dots$band <- scope
      return(dots)
    }
    available <- family == "npconmode" || (family == "nplsqreg" && is.null(bias))
  } else if (interval == "normal-sd") {
    available <- scope == "pointwise" || (method == "asymptotic" && !specialized && scope == "bonferroni")
    if (scope == "pointwise") scope <- "pmzsd"
  } else if (interval %in% c("percentile", "reference-pairs")) {
    marginal.pairs <- family == "npudist" && corrected &&
      (is.null(bias) || identical(bias, np_udist_bias_control()))
    if (family == "npudens" && corrected && (identical(bias, np_udens_bias_control("nearest-pairs")) ||
        (scope=="pointwise" && identical(bias, np_udens_bias_control("transformed-pilot")))))
      marginal.pairs <- TRUE
    if (corrected && ((family == "npudens" && (identical(bias, np_udens_bias_control("categorical-extrapolation")) ||
                                                identical(bias, np_udens_bias_control("bounded-polynomial")) ||
                                                identical(bias, np_udens_bias_control("pilot-range")))) ||
                      (family == "npudist" && (identical(bias, np_udist_bias_control("categorical-extrapolation")) ||
                                                identical(bias, np_udist_bias_control("bounded-polynomial")) ||
                                                identical(bias, np_udist_bias_control("block-reference")) ||
                                                identical(bias, np_udist_bias_control("orthant-envelope"))))))
      marginal.pairs <- TRUE
    # The expert pairs calibration can combine resample quantiles with a
    # score interval, a pilot displacement or a maximum over coordinates.
    provider <- bias[["construction", exact = TRUE]]
    conditional.reference <- inherits(bias, "np_conditional_bias_control") &&
      ((family == "npcdens" && isTRUE(provider %in% c("density-spacing", "smoothed-density"))) ||
       (family == "npcdist" && identical(provider, "smoothed-variance")) ||
       (family %in% c("npcdens", "npcdist") && isTRUE(provider %in%
          c("pairs-score", "slope-score", "nearest-pairs", "stratified-pairs",
            "bounded-response", "block-reference"))))
    reference <- corrected && method == "bootstrap" && (marginal.pairs || conditional.reference)
    if (interval == "reference-pairs" && !reference)
      stop("reference-pairs requires a supported corrected density or distribution pairs construction",
           call. = FALSE)
    if (reference && interval == "percentile")
      stop("This construction adds a reference interval or a process maximum. Use interval='reference-pairs' for its calibrated limits.",
           call. = FALSE)
    if (marginal.pairs) calibration <- "pairs-percentile"
    available <- method == "bootstrap" && (!specialized || marginal.pairs || conditional.reference)
  } else if (interval %in% c("smoothing-envelope","rank-envelope")) {
    if (family == "nplsqreg" && method=="bootstrap") calibration <- interval
    available <- (method == "bootstrap" || (family=="nplsqreg" && interval=="smoothing-envelope" &&
      method=="asymptotic")) && corrected && is.null(bias) &&
      (family == "nplsqreg" || (family == "npqreg" &&
        (interval == "rank-envelope" || isTRUE(dots[["gradients", exact=TRUE]]))))
  } else if (interval == "cdf-inversion") {
    available <- family == "npqreg" && corrected && ((is.null(bias) && method == "bootstrap") ||
      (inherits(bias, "np_conditional_bias_control") &&
      ((method == "bootstrap" && bias$construction %in% c("nearest-pairs", "pairs-score",
          "stratified-pairs", "bounded-response", "block-reference")) ||
       (method == "asymptotic" && bias$construction %in% c("nearest-jackknife",
          "jackknife", "bounded-response")))))
  } else if (interval == "score-envelope") {
    if (family == "npqreg") {
      available <- corrected && method %in% c("asymptotic", "bootstrap") && is.null(bias)
      if (method == "bootstrap") calibration <- "score-envelope"
    } else {
      available <- corrected && method == "asymptotic" &&
        (is.null(bias) || identical(bias, np_udist_bias_control()) ||
           identical(bias, np_udist_bias_control(calibration = "score-envelope")))
      if (available) dots$bias.control <- np_udist_bias_control(calibration = "score-envelope")
    }
  } else if (method == "asymptotic") {
    available <- interval == "symmetric-sd" && (specialized || scope == "simultaneous" ||
      (family=="nplsqreg" && corrected && is.null(bias)))
    if (identical(bias[["calibration", exact = TRUE]], "score-envelope")) available <- FALSE
  } else {
    available <- (structural.bands && interval %in% c("symmetric-sd", "asymmetric-sd")) ||
      specialized || (family == "nplsqreg" && corrected && is.null(bias) &&
      interval %in% c("symmetric-sd", "asymmetric-sd", "asymmetric-sd-envelope",
                    "basic-envelope", "basic-local-envelope", "outer-calibrated-percentile"))
    calibration <- switch(interval, `asymmetric-sd-envelope` = "tail-envelope",
                          `outer-calibrated-percentile` = "smoothed-percentile", interval)
  }
  if (!available)
    stop(sprintf("interval='%s' is unavailable for this %s center, errors and band", interval, family),
         call. = FALSE)
  dots$band <- scope
  if (!is.null(calibration)) dots[["plot.errors.boot.calibration"]] <- calibration
  dots
}

.np_plot_cdf_has_score <- function(settings) {
  isTRUE(settings[["construction"]] %in%
           c("cdf-absolute-process-v1", "cdf-score-envelope-v1",
             "cdf-separate-tails-v1", "cdf-tail-envelope-v1")) &&
    isTRUE(settings[["marginal.calibration"]] %in%
             c("signed-contribution score envelope", "side-specific signed-contribution score envelope"))
}

# Describe the final CDF limits separately from the requested calibration.
.np_plot_cdf_score_component <- function(meta, key) {
  signed <- !identical(meta[["construction"]], "cdf-absolute-process-v1")
  pairs <- identical(meta[["calibration"]], "pairs-percentile")
  hull <- identical(meta[["construction"]], "cdf-tail-envelope-v1")
  tails <- identical(meta[["construction"]], "cdf-separate-tails-v1") || hull
  marginal <- if (pairs) "corrected CDF percentiles" else if (tails)
    "signed tail limits" else if (identical(meta[["errors"]], "asymptotic"))
      "Gaussian marginal limits" else "absolute bootstrap displacement limits"
  size <- meta[["calibration_details"]][["marginal_calibration"]][["size"]]
  if (isTRUE(size == 0L))
    return(list(method = "exact support", endpoint = "deterministic CDF support limits"))
  if (isTRUE(size == 1L)) key <- "pointwise"
  endpoint <- switch(key,
    pointwise = paste(marginal, "enlarged to include the marginal score interval"),
    simultaneous = if (signed)
      "side-specific CDF radii enclosing the process and score-protected pointwise limits" else
      "common absolute CDF radius enclosing the process and score-protected pointwise limits",
    bonferroni = paste("Bonferroni", marginal, "enlarged to include the simultaneous limits"))
  if (hull) endpoint <- paste(endpoint, "and the absolute-process envelope")
  list(method = if (pairs && key != "simultaneous") "score-protected percentiles" else
         if (signed) "side-specific score envelope" else "score-protected absolute process",
       endpoint = endpoint)
}

# A pairs calibration can use empirical quantiles as one ingredient of a
# protected interval. A saved construction must identify the actual provider.
.np_plot_protected_pairs <- function(method, family, meta) {
  if (!identical(method, "percentile")) return(method)
  if (identical(family, "npcdens") && identical(meta[["correction"]], "density-spacing") &&
      identical(meta[["calibration"]], "pairs-percentile"))
    return("spacing-protected pairs")
  if (identical(family, "npcdist") && identical(meta[["correction"]], "pairs-score") &&
      identical(meta[["calibration"]], "percentile") &&
      identical(meta[["primary"]], "fixed-X sharp-score envelope and basic inid pairs companion"))
    return("score-protected pairs")
  method
}

# Publish components alongside provider-specific diagnostics. Historical result
# readers operate on the original objects and never enter this construction path.
# Use the emitted provider identity and the band actually returned. The literal
# selector can have two different owners across density kernels.
# Narrow a generic description only when the owner identifies the
# calculation. Older saved plots can have the same generic wording.
.np_plot_percentile_endpoint <- function(endpoint, family, meta, scope) {
  if (!identical(endpoint, "empirical bootstrap curve quantiles")) return(endpoint)
  note <- meta[["correction_uncertainty"]]
  construction <- meta[["construction"]]
  ranks <- if (identical(scope, "simultaneous")) "joint rank limits" else "quantiles"
  if (is.character(note) && identical(note, .np_plot_ordinary_note(family))) {
    if (identical(family, "npconmode"))
      return(paste("ordinary bootstrap", ranks, "shifted by the corrected minus original estimate"))
    if (family %in% c("npcdens", "npcdist", "npindex", "nplsqreg"))
      return(paste("ordinary bootstrap", ranks, "shifted by the corrected estimate minus the bootstrap mean"))
  }
  if (identical(family, "npconmode") && identical(construction, "class-refitted-pairs"))
    return(paste("refitted case-weighted class probabilities, empirical", ranks))
  if (identical(family, "npconmode") && identical(construction, "class-indicator-affine"))
    return(paste("class indicator multiplier", ranks))
  if (identical(family, "npindex") && isTRUE(meta[["structural_band"]])) {
    law <- meta[["resampling_law"]]
    variance <- meta[["studentization"]]
    if (!is.character(variance) || length(variance) != 1L || is.na(variance)) return(endpoint)
    variance <- sub(" without a Bernoulli companion$", "", variance)
    estimated <- is.list(meta[["direction_refits"]]) &&
      length(meta[["direction_refits"]][["refits"]]) == 1L
    if (estimated && identical(law, "wild") &&
        identical(variance, "delete-one covariance of the corrected link and direction"))
      return(paste("wild multiplier", ranks,
        "of corrected delete-one influences with the direction re-estimated at each deletion"))
    if (!estimated && identical(law, "wild") && length(construction) == 1L &&
        is.character(construction) && isTRUE(startsWith(construction, "debiased kernel link with unit direction")) &&
        variance %in% c("delete-one covariance of the corrected link and direction",
                        "wild multipliers on corrected unit-direction delete-one influences"))
      return(paste("wild multiplier", ranks, "of corrected delete-one influences at a known unit direction"))
    if (estimated && isTRUE(law %in% c("inid", "fixed", "geom")) &&
        identical(variance, "resampled direction and corrected link"))
      return(paste("empirical", ranks,
        "of corrected curves with the direction re-estimated in each resample"))
  }
  if (identical(family, "nplsqreg") &&
      isTRUE(construction %in% c("location-scale-linearized-pairs", "location-scale-linearized-wild")))
    return(paste("linearized location-scale bootstrap", ranks))
  endpoint
}

.np_plot_family_components <- function(meta, intervals, request, family) {
  parts <- list()
  actual <- meta$calibration
  if (is.null(actual)) actual <- meta$primary
  construction <- if (is.null(meta$construction)) "" else meta$construction
  if (family == "nplsqreg" && identical(construction, "regression-calibrated-residual-percentile-E1-E6")) {
    recipe <- list(iterated=TRUE, method="bootstrap", calibration="smoothed-percentile")
    return(.np_reg_interval_components(meta, recipe, unique(intervals$band),
      "outer-calibrated-percentile", meta, intervals, isTRUE(request$gradients),
      length(unique(intervals$row_id))))
  }
  for (key in unique(intervals$band)) {
    public <- if (key == "pmzsd") "pointwise" else key
    states <- unique(intervals$status[intervals$band == key])
    normal <- key == "pmzsd" || (identical(request$errors, "asymptotic") &&
      key %in% c("pointwise", "bonferroni") && !nzchar(construction) &&
      is.null(meta$correction))
    method <- if (identical(states, "undefined")) {
      NA_character_
    } else if (family == "npindex" && identical(construction, "index-polynomial-wild")) {
      "Studentized corrected wild"
    } else if (identical(construction, "conditional-transport-score")) {
      "conditional pairs score"
    } else if (family == "npcdist" && identical(construction, "group-cdf-pairs")) {
      "DKW-protected pairs"
    } else if (family == "nplsqreg" && identical(construction, "mixed-median-score")) {
      actual
    } else if (family == "npconmode" && identical(construction, "class-mixed-score")) {
      "pairs score inversion"
    } else if (family == "npconmode" && identical(construction, "class-group-pairs")) {
      "binomial-protected pairs"
    } else if (identical(construction,"ordinary-bootstrap-sd")) {
      "sd"
    } else if (isTRUE(construction %in% c("conditional-median-refitted-roots","conditional-median-refitted-derivatives")) &&
               isTRUE(actual %in% c("sd","percentile"))) {
      actual
    } else if (isTRUE(meta[["structural_band"]]) && identical(actual,"sd")) {
      "sd"
    } else if (identical(construction, "donor-smoothed-sd")) {
      "sd"
    } else if (isTRUE(meta$correction %in% c("lp-response","corrected-donor")) &&
               isTRUE(actual %in% c("sd","percentile"))) {
      actual
    } else if (normal) {
      "normal-sd"
    } else if (identical(actual,"coordinate-sd") && family %in% c("npcdens","npcdist")) {
      "sd"
    } else if (identical(meta$correction,"pairs-score") && isTRUE(actual %in% c("symmetric-sd","asymmetric-sd"))) {
      actual
    } else if (family %in% c("npconmode","nplsqreg") && identical(actual,"percentile") &&
               isTRUE(construction %in% c("class-indicator-affine","class-refitted-pairs","location-scale-linearized-pairs",
                                         "location-scale-linearized-wild"))) {
      "percentile"
    } else if (identical(meta$correction, "pairs-score") || identical(actual, "pairs-percentile") ||
               ((family %in% c("npplreg", "npscoef") ||
                 (family == "npindex" && isTRUE(meta[["structural_band"]]))) &&
                identical(actual, "percentile"))) {
      "percentile"
    } else if (isTRUE(actual %in% c("cdf-inversion", "smoothing-envelope", "rank-envelope"))) {
      actual
    } else if (identical(actual, "score-envelope")) {
      "score-envelope"
    } else if (construction %in% c("density-calibrated-unshifted-smoothed-percentile-v2",
                                    "cdf-calibrated-unshifted-smoothed-percentile-v1")) {
      "outer-calibrated-percentile"
    } else if (identical(request$errors, "asymptotic")) {
      if (identical(actual, "normal-quantile") ||
          (identical(actual, "Gaussian maximum and normal quantiles") && key != "simultaneous"))
        "normal-sd" else "symmetric-sd"
    } else if (family == "nplsqreg" && isTRUE(actual %in% c("basic-envelope", "basic-local-envelope"))) {
      actual
    } else if (identical(actual, "tail-envelope")) {
      "asymmetric-sd-envelope"
    } else if (isTRUE(actual %in% c("absolute", "symmetric-sd"))) {
      "symmetric-sd"
    } else if (isTRUE(actual %in% c("separate-tails", "percentile-tails", "asymmetric-sd"))) {
      if (identical(actual, "percentile-tails") ||
          (family == "npudens" && identical(actual, "separate-tails"))) actual else "asymmetric-sd"
    } else if (construction %in% c("cdf-absolute-process-v1", "cdf-bc-v1")) {
      "symmetric-sd"
    } else if (construction == "density-bc-v2-signed") {
      "asymmetric-sd"
    } else if (!nzchar(construction)) {
      "percentile"
    } else {
      # Some historical controls identify their construction only by provider.
      # Retain that identity rather than inferring a named selector.
      construction
    }
    resolution <- meta$resolution
    if (is.data.frame(resolution) && "band" %in% names(resolution))
      resolution <- resolution[resolution$band == key, , drop = FALSE]
    endpoint <- meta$endpoint_construction
    if (isTRUE(construction %in% c("conditional-median-refitted-roots","conditional-median-refitted-derivatives"))) {
      endpoint <- if (actual=="percentile") switch(key,
        pointwise="Empirical quantiles of the corrected median refits",
        simultaneous="Joint ranks of the corrected median curves",
        bonferroni="Bonferroni-adjusted quantiles of the corrected median refits") else switch(key,
        pointwise="Marginal absolute critical value times corrected median SD",
        simultaneous="Joint maximum critical value times corrected median SD",
        bonferroni="Bonferroni absolute critical value with joint protection, times corrected median SD")
      if (identical(construction,"conditional-median-refitted-derivatives"))
        endpoint <- sub("median", "median derivative", endpoint, fixed=TRUE)
    }
    if (isTRUE(meta[["structural_band"]]) && identical(actual,"sd")) {
      endpoint <- if (request$errors=="asymptotic" && family=="npindex") switch(key,
        pointwise="Normal critical value times corrected delete-one SD",
        simultaneous="Gaussian finite-grid critical value times corrected delete-one SD",
        bonferroni="Bonferroni normal critical value times corrected delete-one SD") else if (request$errors=="asymptotic") switch(key,
        pointwise="Normal critical value times structural sandwich SD",
        simultaneous="Gaussian finite-grid critical value times structural sandwich SD",
        bonferroni="Bonferroni normal critical value times structural sandwich SD") else switch(key,
        pointwise="Marginal absolute critical value times corrected structural draw SD",
        simultaneous="Joint maximum critical value times corrected structural draw SD",
        bonferroni="Bonferroni absolute critical value with joint protection, times corrected structural draw SD")
    }
    if (identical(meta$correction, "corrected-donor")) {
      endpoint <- if (actual == "percentile") switch(key,
        pointwise = "Empirical marginal ranks of corrected donor resamples",
        simultaneous = "Joint inclusive ranks of corrected donor resamples",
        bonferroni = "Bonferroni ranks of corrected donor resamples") else if (request$errors=="asymptotic") switch(key,
        pointwise = "Normal critical value times corrected donor SD",
        simultaneous = "Gaussian maximum critical value bounded by pointwise and Bonferroni normal values, times corrected donor SD",
        bonferroni = "Bonferroni normal critical value times corrected donor SD") else switch(key,
        pointwise = "Marginal absolute standardized quantile times corrected resampling SD",
        simultaneous = "Maximum absolute standardized quantile times corrected resampling SD",
        bonferroni = "Bonferroni absolute standardized quantile with joint protection, times corrected resampling SD")
    }
    if (identical(construction, "donor-smoothed-sd"))
      endpoint <- sub("times corrected (donor|resampling) SD$", "times smoothed population SD", endpoint)
    if (identical(meta$correction, "smoothed-density")) {
      scoped <- meta$calibration_details$critical_components$endpoint[[key]]
      if (!is.null(scoped)) endpoint <- scoped
    }
    method <- .np_plot_protected_pairs(method, family, meta)
    if (identical(request[["interval"]], "reference-pairs") && identical(method, "percentile"))
      method <- "reference-pairs"
    if (identical(actual, "coordinate-sd"))
      endpoint <- switch(key,
        pointwise="Normal critical value times corrected coordinate SD",
        simultaneous="Gaussian finite-grid maximum times corrected coordinate SD",
        bonferroni="Adjusted normal critical value with Gaussian joint protection times corrected coordinate SD")
    calibration <- actual
    studentization <- meta$studentization
    if (identical(construction,"ordinary-bootstrap-sd")) {
      endpoint <- switch(key,
        pointwise="Normal critical value times bootstrap SD",
        simultaneous="Maximum absolute studentized bootstrap deviation, with normal pointwise protection",
        bonferroni="Bonferroni normal critical value times bootstrap SD, with joint maximum protection")
    }
    if (family %in% c("npcdens", "npcdist") && identical(actual, "gaussian-score") &&
        isTRUE(meta[["correction"]] %in% c("analytic", "jackknife"))) {
      endpoint <- switch(key,
        pointwise = "normal limits enlarged by the marginal range score",
        simultaneous = "Gaussian grid maximum with marginal range protection",
        bonferroni = "adjusted normal limits including the protected simulated simultaneous band")
      if (identical(meta[["correction"]], "analytic"))
        studentization <- if (key == "pointwise") "coordinate SD" else "maximum SD within predictor slice"
    }
    # The joint CDF safeguard does not studentize the marginal ranks.
    if (identical(meta[["correction"]], "lp-response") &&
        is.data.frame(resolution) && nrow(resolution) == 1L && "endpoint" %in% names(resolution)) {
      endpoint <- resolution[["endpoint"]]
      if (isTRUE(resolution[["limited"]]))
        endpoint <- paste0(endpoint, " (limited finite-draw resolution)")
      if (key == "pointwise" && !identical(actual, "sd")) studentization <- NULL
    }
    # These providers calibrate a pointwise score even when band was omitted.
    if (normal && !is.na(method) &&
        !(construction %in% c("group-cdf-pairs", "index-polynomial-wild",
                             "conditional-transport-score", "mixed-median-score"))) {
      calibration <- "normal critical value"
      endpoint <- "center plus or minus a normal critical value times the marginal scale"
    } else if (is.null(endpoint) && !is.na(method)) {
      endpoint <- switch(method,
        percentile = "empirical bootstrap curve quantiles",
        `reference-pairs` = "provider-calibrated pairs limits",
        `symmetric-sd` = "symmetric absolute-process bounds",
        `separate-tails` =, `asymmetric-sd` = "signed process limits",
        `asymmetric-sd-envelope` = "hull of signed and absolute process bounds",
        `score-envelope` = "process bounds with marginal score protection",
        NULL)
    }
    if (is.null(studentization) && identical(meta$critical_units, "CDF"))
      studentization <- "absolute CDF displacement without a studentizing divisor"
    if (family == "npudist" && !normal && !is.na(method) &&
        !is.null(meta[["calibration_details"]][["marginal_calibration"]])) {
      final <- .np_plot_cdf_score_component(meta, key)
      method <- final$method
      endpoint <- final$endpoint
    }
    if (family == "npudist" && identical(construction, "cdf-absolute-process-v1") &&
        isTRUE(meta[["calibration_details"]][["lag_adjustment"]][["folded.lag"]]) &&
        key %in% c("simultaneous", "bonferroni")) {
      method <- "block maximum with folded rank check"
      endpoint <- if (key == "simultaneous")
        "Absolute block maximum with a folded rank check for extra lag variance" else
        "Bonferroni limits enclosing the joint band with the folded rank check"
    }
    if (identical(method, "percentile"))
      endpoint <- .np_plot_percentile_endpoint(endpoint, family, meta, public)
    if (identical(construction, "joint-wild-pilot")) {
      normal.bound <- identical(meta$calibration, "normal bound")
      method <- if (normal.bound) "normal bound" else "split ranks"
      calibration <- meta$calibration
      endpoint <- if (normal.bound) "Normal quantile times the sum of fit and correction SDs" else
        "Fit limits plus the larger absolute correction limit at separate tail allocations"
      studentization <- NULL
    }
    parts[[public]] <- list(interval = method, calibration = calibration, status = states,
      endpoint_construction = endpoint, studentization = studentization, resolution = resolution,
      critical_value = if (identical(construction,"ordinary-bootstrap-sd"))
        unname(meta$calibration_details$critical_components$multipliers[[key]])
      else if (key == "simultaneous") meta$critical_value else NULL)
  }
  meta$components <- parts
  meta
}

# Select the existing sampling-scale provider; retain the caller's spelling for replay.
.np_plot_ordinary_sd_request <- function(request, method, scope) {
  if (method == "bootstrap" && scope != "pointwise")
    stop("Estimate-centered bootstrap interval='sd' currently supports pointwise limits.", call. = FALSE)
  request["interval"] <- list(if (method == "bootstrap") "normal-sd" else NULL)
  request$requested_interval <- "sd"
  request
}

.np_plot_family_request_record <- function(request, selection) {
  if (identical(request$band, "pmzsd")) request$band <- "pointwise"
  request["interval"] <- list(if (is.null(selection$requested_interval)) selection$interval else selection$requested_interval)
  request$supplied <- union(setdiff(request$supplied, c("band", "interval", "boot.control", "random.seed")), selection$supplied)
  request
}
