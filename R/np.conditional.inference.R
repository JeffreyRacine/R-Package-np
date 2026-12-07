# Explicit experimental conditional inference; incumbent NULL controls are unchanged.
np_conditional_bias_control <- function(construction = c("analytic", "jackknife", "jackknife-mp1", "pairs-score", "nearest-pairs", "stratified-pairs", "nearest-jackknife", "slope-score", "bounded-response", "block-reference", "density-spacing", "smoothed-variance", "smoothed-density", "lp-response"),
                                        pointwise = NULL, simultaneous = NULL, block.check = NULL,
                                        cdf.constraint = NULL, pilot.bandwidth = NULL) {
  construction <- match.arg(construction)
  if (identical(construction, "lp-response")) {
    if (inherits(pilot.bandwidth, c("conbandwidth", "condbandwidth"))) {
      b <- pilot.bandwidth
      if (!identical(b$regtype, "lc") || !identical(b$type, "fixed") ||
          b$xndim != 1L || b$xncon != 1L || b$yndim != 1L || b$yncon != 1L ||
          b$cxkertype != "gaussian" || b$cykertype != "gaussian" || b$cxkerorder != 2L ||
          b$cykerorder != 2L || b$cxkerbound != "none" || b$cykerbound != "none")
        stop("lp-response requires an unbounded fixed Gaussian2 local-constant pilot", call. = FALSE)
      pilot.bandwidth <- setNames(c(.npcdhat_physical_bandwidth(b, "x"),
                                    .npcdhat_physical_bandwidth(b, "y")), c("x", "y"))
    }
    if (!is.numeric(pilot.bandwidth) || !is.null(dim(pilot.bandwidth)) ||
        !identical(names(pilot.bandwidth), c("x", "y")) ||
        any(!is.finite(pilot.bandwidth) | pilot.bandwidth <= 0) ||
        !is.null(pointwise) || !is.null(block.check) || !is.null(cdf.constraint))
      stop("lp-response requires separate positive physical pilot bandwidths named x and y", call. = FALSE)
    control <- list(construction = construction,
                    pilot.bandwidth = setNames(as.double(pilot.bandwidth), c("x", "y")),
                    version = 9L)
    if (!is.null(simultaneous)) {
      if (!identical(simultaneous, "slice-bonferroni"))
        stop("lp-response admits only simultaneous='slice-bonferroni' or NULL", call. = FALSE)
      control$simultaneous <- simultaneous
    }
    return(structure(control, class = "np_conditional_bias_control"))
  }
  if (!is.null(pilot.bandwidth))
    stop("pilot.bandwidth requires construction = 'lp-response'", call. = FALSE)
  if (!is.null(cdf.constraint)) {
    if (!identical(cdf.constraint, "raw-sd") || !identical(construction, "nearest-pairs") ||
        !is.null(pointwise) || !is.null(simultaneous) || !is.null(block.check))
      stop("cdf.constraint = 'raw-sd' requires nearest-pairs with its standard scope controls", call. = FALSE)
    return(structure(list(construction = construction, cdf.constraint = cdf.constraint,
                          version = 8L), class = "np_conditional_bias_control"))
  }
  if (!is.null(block.check)) {
    if (!identical(construction, "block-reference") ||
        !is.null(pointwise) || !is.null(simultaneous) ||
        !(identical(block.check, "full-law") || identical(block.check, "realized")))
      stop("block.check requires block-reference and either 'full-law' or 'realized'", call. = FALSE)
    if (identical(block.check, "realized"))
      return(structure(list(construction = construction, block.check = block.check, version = 7L),
                       class = "np_conditional_bias_control"))
  }
  if (!is.null(pointwise) &&
      !(identical(construction, "pairs-score") && identical(pointwise, "local-wilson")))
    stop("pointwise = 'local-wilson' requires construction = 'pairs-score'", call. = FALSE)
  if (identical(simultaneous, "scale-sensitivity")) {
    if (!identical(construction, "pairs-score") || !is.null(pointwise))
      stop("scale-sensitivity requires pairs-score with its default pointwise construction", call. = FALSE)
    return(structure(list(construction = construction, pointwise = NULL,
                          simultaneous = simultaneous, version = 6L),
                     class = "np_conditional_bias_control"))
  }
  if (identical(simultaneous, "design-envelope")) {
    if (!identical(construction, "pairs-score"))
      stop("design-envelope requires pairs-score", call. = FALSE)
    version <- if (is.null(pointwise)) 4L else 5L
    return(structure(list(construction = construction, pointwise = pointwise,
                          simultaneous = simultaneous, version = version),
                     class = "np_conditional_bias_control"))
  }
  if (!is.null(simultaneous)) {
    if (!(identical(construction, "pairs-score") && identical(simultaneous, "rms-envelope")))
      stop("simultaneous = 'rms-envelope' requires construction = 'pairs-score'", call. = FALSE)
    return(structure(list(construction = construction, pointwise = pointwise,
                          simultaneous = simultaneous, version = 3L),
                     class = "np_conditional_bias_control"))
  }
  if (is.null(pointwise))
    return(structure(list(construction = construction, version = 1L),
                     class = "np_conditional_bias_control"))
  structure(list(construction = construction, pointwise = pointwise, version = 2L),
            class = "np_conditional_bias_control")
}

# A fixed beta predictor evaluates a density on the fitted physical interval.
.np_conditional_finite_beta_x <- function(bws) {
  identical(bws$cxkertype, "beta") && bws$cxkerbound %in% c("fixed", "range") &&
    length(bws$cxkerlb) == 1L && length(bws$cxkerub) == 1L &&
    all(is.finite(c(bws$cxkerlb, bws$cxkerub))) && bws$cxkerlb < bws$cxkerub
}

# Conditional levels with one continuous X and Y use the native scalar
# owner for both an LC request and an explicit all-zero LP request.
.np_conditional_scalar_level <- function(bws, spec, require.lc.label = FALSE, profile = FALSE) {
  if (identical(spec$reg.engine, "lc"))
    return(!require.lc.label || identical(bws[["regtype"]], "lc"))
  if (!identical(bws[["regtype"]], "lp") || any(spec$degree.engine != 0L) ||
      (!(profile && bws$xndim == 2L && bws$xncon >= 1L) &&
       !(bws$xndim == 1L && bws$xncon == 1L)) ||
      bws$yndim != 1L || bws$yncon != 1L)
    return(FALSE)
  canonical <- npValidatedConditionalRegSpec(bws, where = "conditional level bands")
  npIsCanonicalLp0Spec(canonical, bws$xncon)
}

# Ordered profiles with Gaussian predictors and a beta response on declared bounds.
.np_conditional_ordered_beta_profile <- function(bws) {
  bws$type %in% c("generalized_nn", "adaptive_nn") &&
    identical(bws$cykertype, "beta") && identical(bws$cxkertype, "gaussian") &&
    identical(bws$cxkerbound, "none") && !any(is.finite(c(bws$cxkerlb, bws$cxkerub))) &&
    .np_conditional_fixed_profile_support(bws, "y") && is.finite(bws$cykerub-bws$cykerlb)
}

.np_conditional_ordered_uniform_cdf <- function(bws, cdf) {
  cdf && identical(bws$type, "generalized_nn") &&
    identical(bws$cxkertype, "uniform") && identical(bws$cykertype, "uniform") &&
    identical(bws$cxkerbound, "none") && identical(bws$cykerbound, "none") &&
    !any(is.finite(c(bws$cxkerlb, bws$cxkerub, bws$cykerlb, bws$cykerub)))
}

.np_conditional_ordered_uniform_scopes <- function(calibration) {
  if (identical(calibration, "asymmetric-sd"))
    return(c("pointwise", "simultaneous", "bonferroni", "all"))
  if (identical(calibration, "default"))
    return(c("pointwise", "simultaneous"))
  "pointwise"
}

.np_conditional_ordered_bounded_gaussian <- function(bws, cdf) {
  bws$type %in% c("generalized_nn", "adaptive_nn") && identical(bws$cxkertype, "gaussian") &&
    identical(bws$cykerbound, "none") && !any(is.finite(c(bws$cykerlb, bws$cykerub))) &&
    (!identical(bws$cxkerbound, "range") || all(is.finite(c(bws$cxkerlb, bws$cxkerub)))) &&
    .np_conditional_bounded_radial_x2(bws, gaussian = TRUE, cdf = cdf)
}

.np_conditional_ordered_bounded_x_profile <- function(bws) {
  gaussian.y <- identical(bws$cykertype, "gaussian") && identical(bws$cykerbound, "none") &&
    !any(is.finite(c(bws$cykerlb, bws$cykerub)))
  if (!bws$type %in% c("generalized_nn", "adaptive_nn") || !identical(bws$cxkertype, "gaussian") ||
      (!gaussian.y && !.np_conditional_fixed_profile_support(bws, "y")) ||
      (identical(bws$cykertype, "beta") && !is.finite(bws$cykerub - bws$cykerlb)))
    return(FALSE)
  if (!bws$cxkerbound %in% c("fixed", "range")) return(FALSE)
  lower <- bws[["cxkerlb"]]
  upper <- bws[["cxkerub"]]
  if (length(lower) != 2L || length(upper) != 2L || anyNA(c(lower, upper)) || any(lower >= upper))
    return(FALSE)
  finite <- is.finite(lower) & is.finite(upper)
  # The other Gaussian geometries retain their existing bounded-Gaussian route.
  if (gaussian.y) return(identical(bws$cxkerbound, "fixed") && sum(finite) == 1L)
  if (all(finite)) return(TRUE)
  if (!identical(bws$cxkerbound, "fixed")) return(FALSE)
  if (all(xor(is.finite(lower), is.finite(upper)))) return(TRUE)
  identical(bws$cykertype, "epanechnikov") && sum(finite) == 1L
}

.np_conditional_ordered_profile_kernels <- function(bws, cdf, law, calibration, band) {
  if (.np_conditional_ordered_beta_profile(bws)) return(TRUE)
  if (.np_conditional_ordered_bounded_gaussian(bws, cdf)) return(TRUE)
  if (.np_conditional_ordered_bounded_x_profile(bws)) return(TRUE)
  if (.np_conditional_ordered_uniform_cdf(bws, cdf))
    return(band %in% .np_conditional_ordered_uniform_scopes(calibration))
  if (!identical(bws$cxkerbound, "none") || !identical(bws$cykerbound, "none") ||
      any(is.finite(c(bws$cxkerlb, bws$cxkerub, bws$cykerlb, bws$cykerub))))
    return(FALSE)
  ((identical(bws$cxkertype, "gaussian") && identical(bws$cykertype, "gaussian")) ||
  .np_conditional_central_radial_blocks(bws, cdf, law) ||
  (identical(bws$cxkertype, "epanechnikov") && identical(bws$cykertype, "gaussian") &&
   ((identical(bws$type, "adaptive_nn") && (cdf || identical(law, "fixed"))) ||
    (identical(bws$type, "generalized_nn") && (!cdf || identical(law, "geom"))))) ||
  (identical(bws$type, "fixed") &&
   bws$cxkertype %in% c("gaussian", "epanechnikov", "uniform") &&
   bws$cykertype %in% c("gaussian", "epanechnikov", "uniform")))
}

# Additional central two-predictor block profiles beyond the Gaussian-response routes.
.np_conditional_central_radial_blocks <- function(bws, cdf, law) {
  adaptive <- identical(bws$type, "adaptive_nn")
  if ((!adaptive && !identical(bws$type, "generalized_nn")) ||
      !law %in% c("fixed", "geom") || (!cdf && adaptive && law != "fixed") ||
      !identical(bws$cxkerbound, "none") || !identical(bws$cykerbound, "none"))
    return(FALSE)
  if (identical(bws$cxkertype, "uniform"))
    return(!cdf && adaptive && bws$cykertype %in% c("gaussian", "epanechnikov"))
  if (!bws$cykertype %in% c("epanechnikov", "uniform"))
    return(FALSE)
  identical(bws$cxkertype, "gaussian") ||
    (identical(bws$cxkertype, "epanechnikov") && (!cdf || adaptive || law == "geom"))
}

.np_conditional_fixed_profile_support <- function(bws, axis) {
  if (axis == "x") {
    kernel <- bws$cxkertype
    support <- bws$cxkerbound
    lower <- bws$cxkerlb
    upper <- bws$cxkerub
    dimensions <- 2L
    radial <- identical(kernel, "gaussian")
  } else {
    kernel <- bws$cykertype
    support <- bws$cykerbound
    lower <- bws$cykerlb
    upper <- bws$cykerub
    dimensions <- 1L
    radial <- kernel %in% c("epanechnikov", "uniform")
  }
  if (radial)
    return(identical(support, "none") && !any(is.finite(c(lower, upper))))
  identical(kernel, "beta") && identical(support, "fixed") &&
    length(lower) == dimensions && length(upper) == dimensions &&
    all(is.finite(c(lower, upper))) && all(lower < upper)
}

.np_conditional_partial_profile_scopes <- function(x, y, cdf) {
  if (cdf && identical(x, "uniform")) {
    if (identical(y, "uniform")) return(c("pointwise", "bonferroni"))
    if (y %in% c("epanechnikov", "beta")) return("pointwise")
  }
  if (!cdf) {
    if (identical(x, "epanechnikov") && identical(y, "uniform"))
      return(c("pointwise", "bonferroni"))
    if (identical(x, "uniform") && identical(y, "epanechnikov"))
      return("pointwise")
  }
  character(0L)
}

.np_conditional_fixed_profile_level <- function(bws) {
  if (identical(bws[["regtype"]], "lc")) return(TRUE)
  if (!identical(bws[["regtype"]], "lp")) return(FALSE)
  spec <- npValidatedConditionalRegSpec(bws, where = "fixed conditional level bands")
  npIsCanonicalLp0Spec(spec, bws$xncon)
}

# Scope checks for two bounded radial predictors in fixed-bandwidth LC profiles.
.np_conditional_bounded_profile_scopes <- function(bws, cdf) {
  x <- bws$cxkertype
  y <- bws$cykertype
  lower <- bws$cxkerlb
  upper <- bws$cxkerub
  if (length(lower) != 2L || length(upper) != 2L ||
      anyNA(c(lower, upper)) || any(lower >= upper))
    return(character())
  finite <- all(is.finite(c(lower, upper)))
  one.sided <- identical(bws$cxkerbound, "fixed") &&
    all(xor(is.finite(lower), is.finite(upper)))
  if (!finite && !one.sided)
    return(character())
  partial <- c("pointwise", "bonferroni")
  full <- c(partial, "simultaneous", "all")
  if (.np_conditional_bounded_response_profile(bws)) {
    if (cdf || y %in% c("gaussian", "epanechnikov", "uniform") || !all(is.finite(c(bws$cykerlb, bws$cykerub))))
      return(full)
    return(character())
  }
  valid.y <- if (identical(y, "gaussian"))
    identical(bws$cykerbound, "none") && !any(is.finite(c(bws$cykerlb, bws$cykerub)))
  else .np_conditional_fixed_profile_support(bws, "y")
  if (!valid.y)
    return(character())
  if (identical(x, "gaussian")) {
    if (one.sided && !cdf && identical(y, "uniform")) return(partial)
    return(full)
  }
  if (finite && !cdf && identical(x, "epanechnikov")) {
    if (identical(y, "beta")) return(full)
    if (identical(y, "uniform")) return(partial)
  }
  if (finite && cdf && identical(x, "uniform")) {
    if (identical(y, "uniform")) return(partial)
    if (identical(y, "beta")) return("pointwise")
  }
  character()
}

# Declared or fitted radial response support, with two continuous Gaussian predictors.
.np_conditional_bounded_response_profile <- function(bws) {
  bws$cykerbound %in% c("fixed", "range") && bws$cxkerbound %in% c("none", "fixed", "range") &&
    identical(bws$cxkertype, "gaussian") && bws$xncon == 2L && bws$xndim == 2L &&
    bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") &&
    length(bws$cykerlb) == 1L && length(bws$cykerub) == 1L &&
    !anyNA(c(bws$cykerlb, bws$cykerub)) && bws$cykerlb < bws$cykerub &&
    (if (identical(bws$cykerbound, "range")) all(is.finite(c(bws$cykerlb, bws$cykerub)))
     else any(is.finite(c(bws$cykerlb, bws$cykerub)))) &&
    (!identical(bws$cxkerbound, "none") || !any(is.finite(c(bws$cxkerlb, bws$cxkerub))))
}

.np_conditional_fixed_profile_kernels <- function(bws, cdf, band = "all") {
  x <- bws$cxkertype
  y <- bws$cykertype
  if (bws$cxkerbound %in% c("fixed", "range") && !identical(x, "beta"))
    return(band %in% .np_conditional_bounded_profile_scopes(bws, cdf))
  if (.np_conditional_bounded_response_profile(bws)) return(TRUE)
  if (x %in% c("epanechnikov", "uniform")) {
    full <- !cdf && (identical(y, "beta") ||
      (identical(x, "epanechnikov") && identical(y, "epanechnikov")))
    return((full || band %in% .np_conditional_partial_profile_scopes(x, y, cdf)) &&
           identical(bws$cxkerbound, "none") &&
           !any(is.finite(c(bws$cxkerlb, bws$cxkerub))) &&
           .np_conditional_fixed_profile_support(bws, "y"))
  }
  (cdf || identical(x, "beta") || identical(y, "beta")) &&
    .np_conditional_fixed_profile_support(bws, "x") &&
    .np_conditional_fixed_profile_support(bws, "y")
}

.np_conditional_lc_default_model <- function(bws, dots) {
  cdf <- inherits(bws, "condbandwidth")
  if ((!cdf && isTRUE(dots[["proper", exact = TRUE]])) ||
      !identical(bws[["regtype"]], "lc") || !identical(bws[["type"]], "fixed") ||
      !isTRUE(bws[["xncon"]] == 1L && bws[["xndim"]] == 1L &&
              bws[["yncon"]] == 1L && bws[["yndim"]] == 1L) ||
      !identical(bws[["cxkertype"]], "gaussian") || !identical(bws[["cykertype"]], "gaussian") ||
      !isTRUE(bws[["cxkerorder"]] == 2L && bws[["cykerorder"]] == 2L) ||
      !identical(bws[["cxkerbound"]], "none") || !identical(bws[["cykerbound"]], "none") ||
      any(is.finite(c(bws[["cxkerlb"]], bws[["cxkerub"]], bws[["cykerlb"]], bws[["cykerub"]]))))
    return(FALSE)
  TRUE
}

.np_conditional_default <- function(bws, dots) {
  if (!identical(dots[["center"]], "bias-corrected") ||
      !is.null(dots[["bias.control"]]) || isTRUE(dots[["gradients"]]) ||
      isTRUE(dots[["quantreg"]]) || isTRUE(dots[["factor.boxplot"]]))
    return(dots)
  interval <- dots[["interval"]]
  if (identical(dots[["errors"]], "bootstrap"))
    return(.np_conditional_percentile_default(bws, dots))
  if (!identical(dots[["errors"]], "asymptotic") ||
      !(is.null(interval) || isTRUE(interval %in% c("normal-sd", "sd"))) ||
      isTRUE(dots[["proper"]]) || !.np_conditional_lc_default_model(bws, dots))
    return(dots)
  dots$bias.control <- np_conditional_bias_control(
    if (inherits(bws, "condbandwidth")) "analytic" else "jackknife")
  dots
}

# Resolve the ordinary corrected percentile request before bootstrap controls
# and MPI plot ownership are normalized. An omitted band and interval is normal-SD.
.np_conditional_percentile_default <- function(bws, dots) {
  if (!is.null(dots[["bias.control", exact = TRUE]]) ||
      !identical(as.character(dots[["center", exact = TRUE]]), "bias-corrected") ||
      !identical(as.character(dots[["errors", exact = TRUE]]), "bootstrap"))
    return(dots)
  interval <- dots[["interval", exact = TRUE]]
  band <- dots[["band", exact = TRUE]]
  if (is.null(interval) && !isTRUE(as.character(band) %in% c("pointwise", "simultaneous", "bonferroni", "all")))
    return(dots)
  if ((!is.null(interval) && !isTRUE(as.character(interval) %in% c("percentile", "reference-pairs"))) ||
      !identical(as.character(.np_plot_data_field(dots, "bootstrap", "inid")), "inid") ||
      isTRUE(dots[["gradients", exact = TRUE]]) || isTRUE(dots[["quantreg", exact = TRUE]]) ||
      isTRUE(dots[["factor.boxplot", exact = TRUE]]))
    return(dots)

  boot <- dots[["boot.control", exact = TRUE]]
  if (inherits(boot, "np_boot_control") &&
      (identical(boot[["nonfixed", exact = TRUE]], "frozen") ||
       !is.null(boot[["blocklen", exact = TRUE]])))
    return(dots)

  if (!.np_conditional_lc_default_model(bws, dots)) return(dots)
  cdf <- inherits(bws, "condbandwidth")
  dots$bias.control <- np_conditional_bias_control(if (cdf) "pairs-score" else "density-spacing")
  dots
}

# Explicit response inference uses the fitted row in its original basis.
# Changing an omitted resampling law requires separate coverage qualification.
.np_conditional_lp_eligible <- function(bws, explicit = FALSE) {
  linear <- (explicit || inherits(bws, "condbandwidth")) && isTRUE(bws$regtype %in% c("ll", "lp")) &&
    identical(bws$basis, "glp") && length(bws$degree) == 1L && isTRUE(bws$degree == 1L)
  bernstein <- identical(bws$regtype, "lp") && identical(bws$basis, "glp") &&
    isTRUE(bws$bernstein.basis) && length(bws$degree) == 1L &&
    (bws$degree %in% 1:2 || (inherits(bws, "condbandwidth") && isTRUE(bws$degree == 3L)))
  (linear || bernstein) &&
    bws$type == "fixed" && bws$xndim == 1L && bws$xncon == 1L &&
    bws$yndim == 1L && bws$yncon == 1L &&
    bws$cxkertype == "gaussian" && bws$cykertype == "gaussian" &&
    bws$cxkerorder == 2L && bws$cykerorder == 2L &&
    bws$cxkerbound == "none" && bws$cykerbound == "none"
}

.np_conditional_response_default <- function(bws, dots, request) {
  overrides <- c("bias.control", "plot.errors.boot.method", "plot.errors.boot.calibration",
                 "plot.errors.boot.nonfixed", "plot.errors.boot.blocklen", "plot.errors.boot.wild",
                 "gaussian.draws")
  identical(dots[["plot.errors.method"]], "bootstrap") &&
    identical(dots[["plot.errors.center"]], "bias-corrected") &&
    (is.null(dots[["plot.errors.type"]]) ||
     isTRUE(dots[["plot.errors.type"]] %in% c("pmzsd", "pointwise", "simultaneous", "bonferroni", "all"))) &&
    !any(overrides %in% names(dots)) &&
    (identical(request$interval, "normal-sd") ||
     (is.null(request$interval) && !"interval" %in% request$supplied)) &&
    !"boot.control" %in% request$supplied &&
    !isTRUE(dots[["proper"]]) && !isTRUE(dots[["gradients"]]) &&
    !isTRUE(dots[["quantreg"]]) && !isTRUE(dots[["plot.bxp"]]) &&
    (isTRUE(.np_conditional_lp_eligible(bws)) ||
     ((is.null(dots[["plot.errors.type"]]) || identical(dots[["plot.errors.type"]], "pmzsd")) &&
      .np_conditional_lc_default_model(bws, dots)))
}

# Resolve once on the training data, before forming panels. Only the LP
# response process uses the actual fitted predictor row at flat kernels.
.np_conditional_response_control <- function(bws, x, y, perspective, neval) {
  polynomial <- isTRUE(bws$regtype %in% c("ll", "lp"))
  if (!.np_conditional_response_eligible(bws, x, y, fitted.x = polynomial))
    return(NULL)
  if (!polynomial) return(np_conditional_bias_control("analytic"))
  .np_conditional_lp_default_control(x, y, perspective, neval, inherits(bws, "condbandwidth"))
}

.np_conditional_response_eligible <- function(bws, x, y, fitted.x = FALSE) {
  .np_conditional_pairs_kernel_guard(bws, x, y, x, y,
    .npcdhat_physical_bandwidth(bws, "x"), .npcdhat_physical_bandwidth(bws, "y"),
    "conditional response bootstrap", fitted.x = fitted.x, eligibility.only = TRUE)
}

.np_conditional_control <- function(control, bws, cdf, method, center,
                                    calibration, law, gradients, quantreg, proper, gradient.order = 1L,
                                    band = "all") {
  if (is.null(control)) {
    if (identical(law, "conditional-pilot"))
      stop('bootstrap="conditional-pilot" requires np_conditional_bias_control()', call. = FALSE)
    return(FALSE)
  }
  simultaneous <- if (is.list(control)) control[["simultaneous", exact = TRUE]]
  pointwise <- if (is.list(control)) control[["pointwise", exact = TRUE]]
  cdf.constraint <- if (is.list(control)) control[["cdf.constraint", exact = TRUE]]
  block.check <- if (is.list(control)) control[["block.check", exact = TRUE]]
  if (!inherits(control, "np_conditional_bias_control") ||
      !is.list(control) || !identical(control[["construction", exact = TRUE]] %in%
        c("analytic", "jackknife", "jackknife-mp1", "pairs-score", "nearest-pairs", "stratified-pairs", "nearest-jackknife", "slope-score", "bounded-response", "block-reference", "density-spacing", "smoothed-variance", "smoothed-density", "lp-response"), TRUE) ||
      (!is.null(pointwise) && !(identical(pointwise, "local-wilson") &&
        identical(control[["construction", exact = TRUE]], "pairs-score"))) ||
      (!is.null(simultaneous) &&
       !(identical(control[["construction", exact = TRUE]], "lp-response") &&
         identical(simultaneous, "slice-bonferroni")) &&
       !((identical(simultaneous, "rms-envelope") || identical(simultaneous, "design-envelope") ||
                                    identical(simultaneous, "scale-sensitivity")) &&
        identical(control[["construction", exact = TRUE]], "pairs-score"))) ||
      !identical(control, np_conditional_bias_control(control[["construction", exact = TRUE]], pointwise, simultaneous, block.check, cdf.constraint, control[["pilot.bandwidth", exact = TRUE]])))
    stop("invalid np_conditional_bias_control object", call. = FALSE)
  if (!identical(center, "bias-corrected") ||
      !method %in% c("bootstrap", "asymptotic"))
    stop('conditional bias.control requires center="bias-corrected" and errors="asymptotic" or "bootstrap"', call. = FALSE)
  if (identical(control$construction, "lp-response")) {
    if (!is.null(simultaneous) && !cdf)
      stop("slice-bonferroni requires a conditional CDF", call. = FALSE)
    if (gradients || quantreg || proper || !identical(method, "bootstrap") ||
        !identical(law, "conditional-pilot") ||
        !(isTRUE(calibration %in% c("symmetric-sd","response-sd","response-percentile")) ||
          (identical(band, "pmzsd") && identical(calibration, "default"))) ||
        !band %in% c("pmzsd", "pointwise", "simultaneous", "bonferroni", "all") || !.np_conditional_lp_eligible(bws, explicit = TRUE))
      stop("lp-response requires fixed unbounded Gaussian2 local-linear, GLP(1) or Bernstein GLP(2) density or CDF levels, or Bernstein GLP(3) CDF levels, one continuous X and Y, and conditional-pilot symmetric-sd pointwise, simultaneous, Bonferroni or all bands, or pointwise normal-sd", call. = FALSE)
    if (isTRUE(bws$degree == 3L) && !identical(simultaneous, "slice-bonferroni"))
      stop('Cubic lp-response requires simultaneous="slice-bonferroni" in np_conditional_bias_control()', call. = FALSE)
    return(TRUE)
  }
  if (identical(control$construction, "smoothed-density")) {
    spec <- npConditionalRegEngineSpec(bws, where="conditional density smoothed variance")
    paired <- identical(method, "bootstrap") && law %in% c("inid","fixed","geom")
    beta <- identical(bws$cykertype,"beta") && identical(bws$cykerbound,"fixed") &&
      all(is.finite(c(bws$cykerlb,bws$cykerub))) &&
      (identical(method,"asymptotic") || (paired && identical(law,"inid")))
    known.response <- (identical(method,"asymptotic") ||
      (paired && identical(law,"inid") && all(is.finite(c(bws$cykerlb,bws$cykerub))))) &&
      identical(bws$cykerbound,"fixed") &&
      any(is.finite(c(bws$cykerlb,bws$cykerub))) && identical(bws$cxkerbound,"fixed") &&
      all(is.finite(c(bws$cxkerlb,bws$cxkerub)))
    if (isTRUE(cdf) || (!identical(method, "asymptotic") && !paired) ||
        calibration != "default" || isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) ||
        !.np_conditional_scalar_level(bws,spec) || bws$type != "fixed" ||
        bws$xndim != 1L || bws$xncon != 1L || bws$yndim != 1L || bws$yncon != 1L ||
        bws$cxkertype != "gaussian" || (bws$cykertype != "gaussian" && !beta) ||
        bws$cxkerorder != 2L || bws$cykerorder != 2L ||
        !(identical(bws$cxkerbound,"none") ||
          (identical(bws$cxkerbound,"fixed") && any(is.finite(c(bws$cxkerlb,bws$cxkerub))))) ||
        (!identical(bws$cykerbound,"none") && !known.response && !beta))
      stop("smoothed-density requires asymptotic or pairs-bootstrap fixed-bandwidth local-constant density levels with second-order Gaussian kernels, an unbounded response and an unbounded predictor or known fixed support; asymptotic pointwise intervals also admit known response limits with a finite known predictor support, iid pairs also admit two finite Gaussian supports, and beta responses require declared finite response support and asymptotic or iid-pairs inference", call.=FALSE)
    return(TRUE)
  }
  if (identical(control$construction, "smoothed-variance")) {
    spec <- npConditionalRegEngineSpec(bws, where="conditional CDF smoothed variance")
    radial <- bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") &&
      bws$cxkerbound %in% c("none", "fixed", "range") && bws$cykerbound == "none"
    finite.x <- bws$cxkerbound == "fixed" && all(is.finite(c(bws$cxkerlb, bws$cxkerub)))
    bounded.y <- bws$cykerbound %in% c("fixed", "range")
    beta.pairs <- identical(bws$cykertype,"beta") && (identical(bws$cxkerbound,"none") || finite.x) &&
      identical(bws$cykerbound,"fixed") && all(is.finite(c(bws$cykerlb,bws$cykerub)))
    half.x.beta.point <- identical(method,"asymptotic") && identical(bws$cxkerbound,"fixed") &&
      sum(is.finite(c(bws$cxkerlb,bws$cxkerub))) == 1L && identical(bws$cykerbound,"fixed")
    beta <- bws$cykertype == "beta" && (finite.x || beta.pairs || half.x.beta.point) && bounded.y &&
      all(is.finite(c(bws$cykerlb, bws$cykerub)))
    truncated <- bws$cykertype == "gaussian" && finite.x && bounded.y &&
      any(is.finite(c(bws$cykerlb, bws$cykerub)))
    paired <- identical(method,"bootstrap") && identical(law,"inid") &&
      (identical(bws$cxkerbound,"none") ||
       (identical(bws$cxkerbound,"fixed") && any(is.finite(c(bws$cxkerlb,bws$cxkerub))))) &&
      (beta.pairs || (identical(bws$cykertype,"gaussian") &&
       (identical(bws$cykerbound,"none") || (truncated && identical(bws$cykerbound,"fixed")))))
    if (identical(method,"bootstrap") && !paired)
      stop("smoothed-variance bootstrap requires iid pairs with Gaussian2 X: use an unbounded Gaussian2 response with unbounded or known fixed support for X, a known response support with finite fixed X limits for Gaussian2 Y, or a known finite beta response with unbounded or known finite Gaussian X support",call.=FALSE)
    if (!isTRUE(cdf) || (!identical(method,"asymptotic") && !paired) || calibration != "default" ||
        isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) || bws$type != "fixed" ||
        !.np_conditional_scalar_level(bws, spec) || bws$xndim != 1L || bws$xncon != 1L ||
        bws$yndim != 1L || bws$yncon != 1L || bws$cxkertype != "gaussian" ||
        bws$cxkerorder != 2L || bws$cykerorder != 2L || !(radial || beta || truncated))
      stop("smoothed-variance requires asymptotic pointwise normal-SD intervals for fixed local-constant CDF levels with Gaussian2 X; use whole-line radial Y, a known finite X support with bounded Gaussian2 or finite beta2 Y, or whole-line or known half-line X with declared finite beta2 Y", call.=FALSE)
    return(TRUE)
  }
  if (identical(control$construction, "jackknife") &&
      ((isTRUE(cdf) && bws$xndim %in% c(1L, 2L) && bws$xncon == 0L) ||
       (!cdf && .np_conditional_strata_density_profile(bws))))
    return(.np_conditional_strata_admit(bws,method,law,calibration,gradients,quantreg,proper,cdf,gaussian=TRUE))
  if (isTRUE(cdf) && identical(control$construction, "jackknife")) {
    spec <- npConditionalRegEngineSpec(bws, where="conditional CDF jackknife")
    radial.y <- bws$cykertype %in% c("gaussian", "epanechnikov", "uniform")
    radial.x <- bws$cxkertype %in% c("gaussian", "epanechnikov", "uniform") &&
      bws$cxkerbound %in% c("none", "fixed", "range")
    if (!identical(method, "asymptotic") || !identical(calibration, "default") ||
        isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) ||
        !identical(bws$type, "fixed") || !.np_conditional_scalar_level(bws, spec) ||
        bws$xndim != 1L || bws$xncon != 1L || bws$yndim != 1L || bws$yncon != 1L ||
        bws$cxkerorder != 2L || bws$cykerorder != 2L || !identical(bws$cykerbound, "none") ||
        (!radial.y || !(radial.x || .np_conditional_finite_beta_x(bws))))
      stop("CDF jackknife requires fixed local-constant levels, Gaussian SD intervals, and an unbounded second-order response: use a radial response with a radial X, or a radial response with beta X on a declared or fitted finite interval", call.=FALSE)
    return(TRUE)
  }
  if (identical(control$construction,"block-reference")) {
    if (identical(block.check, "realized") &&
        !(identical(bws$type, "adaptive_nn") && identical(law, "fixed") &&
          identical(calibration, "default") && bws$xndim == 2L && bws$xncon == 2L &&
          identical(bws$cxkertype, "gaussian") && identical(bws$cykertype, "beta") &&
          identical(bws$cxkerbound, "fixed") && identical(bws$cykerbound, "fixed") &&
          all(is.finite(c(bws$cxkerlb, bws$cxkerub, bws$cykerlb, bws$cykerub)))))
      stop("realized block checks require fixed-block adaptive-NN percentile bands with two Gaussian predictors and a beta response on declared finite supports", call. = FALSE)
    spec <- npConditionalRegEngineSpec(bws,where="conditional ordered-pairs intervals")
    nearest <- bws$type %in% c("adaptive_nn","generalized_nn")
    profile <- bws$xndim == 2L && bws$xncon == 2L &&
      (identical(bws$type, "fixed") || (nearest &&
       (cdf || identical(bws$type, "generalized_nn") || identical(law, "fixed")))) &&
      .np_conditional_scalar_level(bws, spec, require.lc.label = TRUE,
                                   profile = identical(bws$type, "fixed")) &&
      .np_conditional_ordered_profile_kernels(bws, cdf, law, calibration, band)
    beta.y <- identical(bws$cykertype,"beta") && bws$cykerbound %in% c("fixed","range")
    compact.x <- bws$cxkertype %in% c("epanechnikov","uniform") &&
      (identical(bws$type,"fixed") ||
       (nearest && (bws$cykertype %in% c("gaussian","epanechnikov","uniform") ||
                    beta.y)))
    beta.x <- .np_conditional_finite_beta_x(bws) &&
      (bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") || beta.y)
    radial.beta.y <- bws$cxkertype %in% c("gaussian","epanechnikov","uniform")
    beta.response <- beta.y && (radial.beta.y || beta.x) && (nearest || identical(bws$type,"fixed"))
    if (isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) || method!="bootstrap" ||
        !law %in% c("fixed","geom") || !calibration %in% c("default","symmetric-sd","asymmetric-sd") ||
        (!identical(bws$type,"fixed") && !nearest) ||
        (!profile && (bws$xndim!=1L || bws$xncon!=1L || !.np_conditional_scalar_level(bws, spec))) || bws$yndim!=1L || bws$yncon!=1L ||
        (!identical(bws$cxkertype,"gaussian") && !compact.x && !beta.x) || (!beta.response && !bws$cykertype %in% c("gaussian","epanechnikov","uniform")) ||
        bws$cxkerorder!=2L || bws$cykerorder!=2L)
      stop("block-reference requires fixed or geometric pairs percentiles or paired SD intervals for LC levels with Gaussian2 X and Gaussian2, Epanechnikov2 or uniform Y; fixed bandwidths also support compact radial X; nearest-neighbour fits also support Epanechnikov2 or uniform X with a radial Y on its fitted support, while beta2 X on declared or fitted finite bounds admits second-order radial Y on its fitted support for fixed or nearest-neighbour fits; beta2 responses support radial X on its fitted support or beta2 X on declared or fitted finite bounds for either nearest-neighbour bandwidth or fixed widths",call.=FALSE)
    return(TRUE)
  }
  if (identical(control$construction, "density-spacing")) {
    spec <- npConditionalRegEngineSpec(bws, where = "conditional density spacing")
    paired.sd <- identical(method,"bootstrap") && identical(law,"inid") &&
      calibration %in% c("symmetric-sd","asymmetric-sd")
    compact.x <- bws$cxkertype %in% c("epanechnikov", "uniform") && bws$cykerorder == 2L
    beta.x <- bws$cykerorder == 2L && .np_conditional_finite_beta_x(bws)
    kernel.ok <- bws$cykertype %in% c("gaussian","epanechnikov") ||
      (bws$cykerorder == 2L && identical(bws$cykertype, "uniform"))
    if (cdf || isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) ||
        (!paired.sd && calibration != "default") || (method == "bootstrap" && law != "inid") ||
        bws$type != "fixed" || !.np_conditional_scalar_level(bws, spec) ||
        bws$xndim != 1L || bws$xncon != 1L || bws$yndim != 1L || bws$yncon != 1L ||
        (!beta.x && !compact.x && bws$cxkertype != "gaussian") || bws$cxkerorder != 2L ||
        !kernel.ok || !bws$cykerorder %in% c(2L,4L,6L,8L) ||
        (bws$cykerorder != 2L && any(is.finite(c(bws$cxkerlb, bws$cxkerub)))) ||
        any(is.finite(c(bws$cykerlb, bws$cykerub))))
      stop("density-spacing requires unbounded fixed-bandwidth LC conditional density levels with a Gaussian2 predictor, a Gaussian, Epanechnikov or second-order uniform response for Gaussian SD, iid pairs percentiles or iid pairs SD intervals; Epanechnikov2, uniform or finite beta2 predictors admit unbounded second-order radial responses; radial predictor bounds are supported at response order two", call. = FALSE)
    return(TRUE)
  }
  if (identical(control$construction,"bounded-response")) {
    finite.support <- function(lo,hi)
      length(lo)==1L && length(hi)==1L && is.finite(lo) && is.finite(hi) && lo<hi
    beta.response <- identical(bws$cykertype,"beta") && finite.support(bws$cykerlb,bws$cykerub)
    beta.x <- .np_conditional_finite_beta_x(bws)
    spec <- npConditionalRegEngineSpec(bws,where="bounded conditional response")
    pairs.sd <- method=="bootstrap" && calibration %in% c("symmetric-sd","asymmetric-sd")
    if (isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) ||
        (!identical(calibration,"default") && !pairs.sd) || (method=="bootstrap" && !identical(law,"inid")) ||
        !identical(bws$type,"fixed") || !.np_conditional_scalar_level(bws, spec) ||
        bws$xndim!=1L || bws$xncon!=1L || bws$yndim!=1L || bws$yncon!=1L ||
        (!beta.x && !bws$cxkertype %in% c("gaussian","epanechnikov","uniform")) ||
        (!beta.response && !bws$cykertype %in% c("gaussian","epanechnikov","uniform")) ||
        bws$cxkerorder!=2L || bws$cykerorder!=2L || !bws$cykerbound %in% c("fixed","range") ||
        !any(is.finite(c(bws$cykerlb,bws$cykerub))))
      stop("bounded-response requires a fixed local-constant conditional density or CDF with Gaussian2, Epanechnikov2 or uniform X, a bounded Gaussian2, Epanechnikov2, uniform or finite beta2 response, and Gaussian SD or independent pairs percentile or SD intervals; these responses also allow beta conditioning on declared or fitted finite support",call.=FALSE)
    return(TRUE)
  }
  if (identical(control$construction,"slope-score")) {
    spec <- npConditionalRegEngineSpec(bws,where="conditional CDF derivative inference")
    lc.slope <- identical(spec$reg.engine, "lc") ||
      (npGlpDegree0FirstDerivativeLcOk(spec$reg.engine, spec$degree.engine,
                                      gradient.order, bws$xncon) &&
         .np_conditional_scalar_level(bws, spec))
    nearest <- isTRUE(cdf) && bws$type %in% c("adaptive_nn","generalized_nn") &&
      identical(method,"bootstrap") && identical(law,"inid") &&
      bws$cykerbound %in% c("fixed","range") && any(is.finite(c(bws$cykerlb,bws$cykerub)))
    if (!inherits(bws,if(isTRUE(cdf)) "condbandwidth" else "conbandwidth") ||
        !isTRUE(gradients) || length(gradient.order)!=1L || gradient.order!=1L ||
        isTRUE(quantreg) || isTRUE(proper) || !(identical(method,"asymptotic") || (identical(method,"bootstrap") && identical(law,"inid"))) ||
        !identical(calibration,"default") || (!nearest && !identical(bws$type,"fixed")) ||
        !lc.slope || bws$xndim!=1L || bws$xncon!=1L ||
        bws$yndim!=1L || bws$yncon!=1L || !identical(bws$cxkertype,"gaussian") ||
        !bws$cykertype %in% c("gaussian","epanechnikov","uniform") ||
        bws$cxkerorder!=2L || bws$cykerorder!=2L ||
        (!nearest && any(is.finite(c(bws$cxkerlb,bws$cxkerub,bws$cykerlb,bws$cykerub)))))
      stop("slope-score requires a first X derivative of a fixed unbounded local-constant conditional density or CDF, Gaussian2 X and Gaussian2, Epanechnikov2 or uniform Y, and asymptotic SD or independent pairs percentile inference",call.=FALSE)
    return(TRUE)
  }
  if (identical(control$construction,"nearest-jackknife")) {
    if (!identical(method, "asymptotic") || !identical(calibration, "default"))
      stop("nearest-jackknife requires asymptotic symmetric SD bands for conditional density or CDF levels", call. = FALSE)
    return(.np_conditional_ann_admit(bws,method,law,calibration,gradients,quantreg,proper,gaussian=TRUE,cdf=cdf))
  }
  if (identical(control$construction, "stratified-pairs"))
    return(.np_conditional_strata_admit(bws,method,law,calibration,gradients,quantreg,proper,cdf))
  if (!is.null(cdf.constraint)) {
    if (!isTRUE(cdf) || !isTRUE(proper) || !identical(bws$regtype, "lc") ||
        bws$xndim != 1L || !identical(bws$cxkertype, "gaussian") ||
        !identical(bws$cykertype, "gaussian") ||
        !identical(bws$cxkerbound, "none") || !identical(bws$cykerbound, "none") ||
        !calibration %in% c("symmetric-sd", "asymmetric-sd") ||
        !band %in% c("pointwise", "simultaneous", "bonferroni", "all"))
      stop("cdf.constraint = 'raw-sd' requires a proper local-constant CDF with unbounded Gaussian2 X and Y and independent nearest-pairs SD bands", call. = FALSE)
    # The shape constraint acts on the confidence limits after the raw pairs calculation.
    return(.np_conditional_ann_admit(bws, method, law, calibration, gradients, quantreg, proper = FALSE, cdf = TRUE))
  }
  if (identical(control$construction, "nearest-pairs"))
    return(.np_conditional_ann_admit(bws, method, law, calibration, gradients, quantreg, proper, cdf=cdf))
  if (identical(control$construction, "pairs-score") &&
      bws$xndim == 2L && bws$xncon == 2L && bws$yndim == 1L && bws$yncon == 1L &&
      identical(bws$type, "fixed") &&
      bws$cxkerorder == 2L && bws$cykerorder == 2L &&
      identical(method, "bootstrap") && identical(law, "inid") && identical(calibration, "default") &&
      is.null(pointwise) && is.null(simultaneous) && !isTRUE(gradients) && !isTRUE(quantreg) && !isTRUE(proper) &&
      .np_conditional_fixed_profile_kernels(bws, isTRUE(cdf), band) &&
      .np_conditional_fixed_profile_level(bws))
    return(TRUE)
  if (identical(control$construction, "pairs-score") && bws$xndim == 2L &&
      identical(bws$cxkertype, "beta") && bws$xncon == 2L &&
      identical(bws$type, "fixed") &&
      bws$yndim == 1L && bws$yncon == 1L && identical(bws$cykertype, "gaussian") &&
      bws$cxkerorder == 2L && bws$cykerorder == 2L &&
      identical(bws$cxkerbound, "fixed") && identical(bws$cykerbound, "none") &&
      length(bws$cxkerlb) == 2L && length(bws$cxkerub) == 2L &&
      all(is.finite(c(bws$cxkerlb, bws$cxkerub))) && all(bws$cxkerlb < bws$cxkerub) &&
      identical(method, "bootstrap") && identical(law, "inid") && identical(calibration, "default") &&
      is.null(pointwise) && is.null(simultaneous) && !isTRUE(gradients) && !isTRUE(quantreg) && !isTRUE(proper) &&
      .np_conditional_fixed_profile_level(bws))
    return(TRUE)
  if (identical(cdf, FALSE) && identical(control$construction, "pairs-score"))
    return(.np_conditional_pdf_pairs_admit(bws, method, law, calibration, gradients,
                                           quantreg, proper, pointwise, simultaneous))
  if (identical(simultaneous, "scale-sensitivity"))
    stop("scale-sensitivity is qualified for conditional density pairs bands only", call. = FALSE)
  if (identical(simultaneous, "design-envelope")) {
    spec <- npConditionalRegEngineSpec(bws, where = "conditional CDF design envelope")
    local.constant <- .np_conditional_scalar_level(bws, spec, require.lc.label = TRUE)
    if (!cdf || method != "bootstrap" || !identical(law, "inid") ||
        !identical(calibration, "default") || isTRUE(gradients) || isTRUE(quantreg) || isTRUE(proper) ||
        !local.constant ||
        bws$xndim != 1L || bws$xncon != 1L || bws$yndim != 1L || bws$yncon != 1L ||
        !identical(bws$type, "fixed") || !identical(bws$cxkertype, "gaussian") ||
        !identical(bws$cykertype, "gaussian") || bws$cxkerorder != 2L || bws$cykerorder != 2L ||
        any(is.finite(c(bws$cxkerlb, bws$cxkerub, bws$cykerlb, bws$cykerub))))
      stop("design-envelope requires conditional CDF levels, inid percentile pairs, one continuous X and Y, and fixed unbounded Gaussian2 local-constant fits", call. = FALSE)
    return(TRUE)
  }
  compact.response <- identical(control$construction, "pairs-score") && bws$cykertype %in% c("epanechnikov", "uniform")
  beta.response <- identical(control$construction, "pairs-score") && identical(bws$cykertype, "beta") &&
    identical(bws$cykerbound, "fixed") && length(bws$cykerlb) == 1L && length(bws$cykerub) == 1L &&
    is.finite(bws$cykerlb) && is.finite(bws$cykerub) && bws$cykerlb < bws$cykerub
  beta.radial.percentile <- (compact.response || identical(bws$cykertype, "gaussian")) && identical(calibration, "default") &&
    is.null(pointwise) && is.null(simultaneous) && identical(bws$cykerbound, "none")
  beta.conditioning <- identical(control$construction, "pairs-score") &&
    .np_conditional_finite_beta_x(bws) &&
    (identical(bws$cxkerbound, "fixed") ||
     (beta.radial.percentile && !isTRUE(proper))) &&
    bws$cykerorder == 2L && (identical(bws$cykertype, "gaussian") || beta.response || beta.radial.percentile)
  # Each target's Gaussian X normalization cancels in its local-constant
  # ratio at every physical bandwidth and for each set of pairs counts.
  bounded.x <- identical(control$construction, "pairs-score") &&
    identical(bws$cxkertype, "gaussian") && bws$xndim == 1L && bws$xncon == 1L &&
    bws$cykerorder == 2L && !beta.response && is.null(simultaneous)
  higher.response <- identical(control$construction, "pairs-score") &&
    bws$cykertype %in% c("gaussian", "epanechnikov") && bws$cykerorder %in% c(4L, 6L, 8L)
  profiles <- identical(control$construction, "pairs-score") && bws$xndim == 2L &&
    bws$xncon >= 1L && identical(bws$cxkertype, "gaussian") &&
    identical(bws$cykertype, "gaussian") && bws$cykerorder == 2L &&
    (bws$xnuno == 0L || identical(bws$uxkertype, "aitchisonaitken")) &&
    (bws$xnord == 0L || identical(bws$oxkertype, "liracine"))
  spec <- npConditionalRegEngineSpec(bws, where = "conditional bias inference")
  paired.sd <- identical(control$construction, "pairs-score") &&
    calibration %in% c("symmetric-sd", "asymmetric-sd") &&
    .np_conditional_scalar_level(bws, spec, require.lc.label = TRUE) && bws$xndim == 1L &&
    bws$cykerorder == 2L && bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") &&
    !any(is.finite(c(bws$cykerlb, bws$cykerub))) &&
    (.np_conditional_finite_beta_x(bws) ||
     identical(bws$cxkertype, "gaussian") ||
     bws$cxkertype %in% c("epanechnikov", "uniform")) &&
    is.null(pointwise) && is.null(simultaneous) && !isTRUE(proper)
  compact.x <- identical(simultaneous, "rms-envelope") && bws$xndim == 1L &&
    bws$xncon == 1L && identical(bws$cxkertype, "epanechnikov") &&
    identical(bws$cykertype, "gaussian") && bws$cykerorder == 2L
  if (!is.null(simultaneous) && !profiles && !compact.x)
    stop("rms-envelope requires a qualified two-predictor profile or one Epanechnikov conditioning kernel", call. = FALSE)
  shape.allowed <- isTRUE(cdf) && identical(control$construction,"pairs-score") &&
    is.null(pointwise) && is.null(simultaneous) && bws$xndim==1L &&
    ((identical(bws$cxkertype,"gaussian") &&
      (bws$cykertype %in% c("gaussian", "epanechnikov", "uniform") ||
       (beta.response && identical(bws$cxkerbound,"none")))) ||
     (beta.conditioning && identical(bws$cxkerbound,"fixed") &&
      (beta.response || (identical(calibration,"default") && identical(bws$cykertype,"gaussian") &&
                         identical(bws$cykerbound,"none"))))) &&
    bws$cykerorder==2L &&
    !(identical(bws$cykertype,"gaussian") && sum(is.finite(c(bws$cxkerlb,bws$cxkerub)))==1L)
  if (isTRUE(gradients) || isTRUE(quantreg) || (isTRUE(proper) && !shape.allowed) ||
      !.np_conditional_scalar_level(bws, spec, profile = profiles) || (!profiles && bws$xndim != 1L) || bws$yndim != 1L ||
      (!profiles && bws$xncon != 1L) || bws$yncon != 1L || !identical(bws$type, "fixed") ||
      (!identical(bws$cxkertype, "gaussian") && !beta.conditioning && !compact.x && !paired.sd) || (!identical(bws$cykertype, "gaussian") && !compact.response && !beta.response) ||
      bws$cxkerorder != 2L || (bws$cykerorder != 2L && !higher.response) ||
      (!beta.conditioning && !bounded.x && !paired.sd && any(is.finite(c(bws$cxkerlb, bws$cxkerub)))) ||
      (!beta.response && any(is.finite(c(bws$cykerlb, bws$cykerub)))))
    stop(if (identical(control$construction, "pairs-score"))
      "conditional CDF pairs-score requires LC, one continuous X and Y, fixed Gaussian2 X (bounded X requires a second-order radial response) and Gaussian or Epanechnikov orders 2/4/6/8, uniform or known-support beta2 Y, or known-support beta2 X with an unbounded radial or known-support beta2 response, or one additional Gaussian2/AA-unordered/Li-Racine-ordered X with Gaussian2 Y, or iid paired SD with bounded or unbounded radial X for the same qualified second-order response kernels or finite beta2 X and an unbounded second-order radial response, or the RMS envelope with one Epanechnikov2 X and Gaussian2 Y, no gradients or quantiles; proper projection requires Gaussian2 X with a whole-line second-order radial response, or known finite-support beta2 Y with unbounded Gaussian2 X or known finite-support beta2 X; a half-line predictor requires an Epanechnikov or uniform response"
    else "conditional bias inference requires LC, one continuous X and Y, fixed unbounded Gaussian2 kernels, no gradients or quantiles; proper projection requires the unbounded Gaussian2 pair", call. = FALSE)
  if (identical(control$construction, "pairs-score")) {

    if (!cdf || method != "bootstrap" || !identical(law, "inid") ||
        !(identical(calibration,"default") || isTRUE(paired.sd)))
      stop('pairs-score requires conditional CDF, bootstrap="inid" and percentile intervals, or a qualified whole-line second-order SD interval', call. = FALSE)
    return(TRUE)
  }
  if (identical(control$construction,"jackknife-mp1")) {
    if (cdf || method!="bootstrap" || !identical(law,"conditional-pilot") ||
        !identical(calibration,"asymmetric-sd"))
      stop('jackknife-mp1 requires density bootstrap, bootstrap="conditional-pilot" and interval="asymmetric-sd"',call.=FALSE)
    return(TRUE)
  }
  construction <- if (!cdf && method == "asymptotic") "jackknife" else "analytic"
  if (!identical(control$construction, construction))
    stop(sprintf('this conditional inference route requires construction="%s"', construction), call. = FALSE)
  if (method == "bootstrap" && (!identical(law, "conditional-pilot") ||
      !(identical(band, "pmzsd") && identical(calibration, "default")) &&
      !calibration %in% c("symmetric-sd", "asymmetric-sd")))
    stop('conditional bootstrap requires explicit bootstrap="conditional-pilot" and interval="symmetric-sd" or interval="asymmetric-sd"', call. = FALSE)
  TRUE
}

# Analytic moments grow quadratically in the number of response targets.
# Pairs draws use only donor weights, numerators and the returned root matrix.
.np_conditional_grid_admit <- function(m, ny, pairs.score) {
  cap <- if (pairs.score) c(2500L, 50L) else c(256L, 25L)
  if (m < 1L || m > cap[1L] || ny > cap[2L])
    stop(sprintf("experimental conditional inference supports at most %d target points and %d distinct response targets; reduce neval explicitly",
                 cap[1L], cap[2L]), call. = FALSE)
}

.np_conditional_dense_bytes <- function(n, m, nx, ny, B) {
  within.old.grid <- m <= 256L && ny <= 25L
  if (within.old.grid)
    8 * (4*n*(3*ny+1)^2 + 12*n*(nx+ny) +
      2*n*B + 8*m*B + 12*m*m + 12*n*128 + 256*n)
  else Inf
}

.np_conditional_workspace <- function(x, y, grid, h, B, pairs.score = FALSE) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y) || length(x) < 3L ||
      !is.data.frame(grid) || !identical(names(grid), c("x", "y")) ||
      !is.numeric(grid$x) || !is.numeric(grid$y) || length(h) != 2L ||
      any(!is.finite(c(x, y, unlist(grid), h))) || any(h <= 0))
    stop("invalid fixed conditional inference inputs", call. = FALSE)
  B <- .np_plot_gaussian_integer(B, "conditional inference draws")
  if (B < 2L) stop("conditional inference requires at least 2 draws", call.=FALSE)
  n <- length(x); m <- nrow(grid); ny <- length(unique(grid$y)); nx <- length(unique(grid$x))
  .np_conditional_grid_admit(m, ny, pairs.score)
  limit <- 256 * 1024^2
  bytes <- .np_conditional_dense_bytes(n, m, nx, ny, B)
  if (pairs.score && bytes > limit) {
    # The pairs provider builds donor and draw matrices, not analytic moments.
    # Preserve the reported budget on old admissions; use the same pairs bound
    # for any other candidate so shrinking a successful grid cannot refuse it.
    bytes <- 8 * (24 * n * m + 3 * n * B + 12 * m * B + 12 * n * 128 + 256 * n)
  }
  if (pairs.score && bytes > limit) {
    if (B > 9999L)
      stop("conditional pairs numerical workspace exceeds the 256 MiB budget and tiling supports at most 9,999 draws; reduce the grid or draws explicitly", call. = FALSE)
    allocation <- .np_conditional_pairs_allocation(n, m, B)
    if (!is.null(allocation)) return(allocation)
  }
  if (!is.finite(bytes) || bytes > limit)
    stop("conditional inference numerical workspace exceeds the 256 MiB budget; reduce the requested grid or draws explicitly", call. = FALSE)
  list(B = B, estimated.bytes = bytes)
}

# Same donor order and logical blocks as the reference; no worker RNG needed.
.np_conditional_tasks <- function(z, B, gaussian = FALSE) {
  starts <- seq.int(1L, B, by = 128L)
  tasks <- vector("list", length(starts))
  for (a in seq_along(starts)) {
    first <- starts[a]; size <- min(128L, B-first+1L)
    if (gaussian) value <- matrix(stats::rnorm(z$m*size), z$m, size) else {
      donor <- matrix(0L, size, z$n)
      for (i in seq.int(1L, z$n, by = 32L)) {
        ii <- i:min(z$n, i+31L); p <- .np_conditional_den_probabilities(z, ii)
        for (j in seq_along(ii)) donor[, ii[j]] <- sample.int(z$n, size, TRUE, p[j, ])
      }
      value <- matrix(z$y[t(donor)], z$n, size) + sqrt(2)*z$h[2]*matrix(stats::rnorm(z$n*size), z$n, size)
    }
    tasks[[a]] <- list(start = first, bsz = size, value = value)
  }
  # Deterministic transport may consume a tag draw. Keep the statistical stream
  # at the end of this complete bank, just as the serial conditional owner does.
  attr(tasks, "rng_final_state") <- get(".Random.seed", envir = .GlobalEnv,
                                       inherits = FALSE)
  tasks
}

.np_conditional_root_block <- function(task, plan, family) {
  if (identical(family, "lp-response")) return(.np_conditional_lp_response_block(task, plan))
  if (family == "jackknife-mp1") return(.np_conditional_mp1_block(task,plan))
  if (family == "stratified-pairs") return(.np_conditional_strata_block(task,plan))
  if (family == "generalized-pairs") return(.np_conditional_gnn_block(task, plan))
  if (family == "paired-ratio-max") return(.np_conditional_pairs_ratio_max(task, plan))
  if (family == "nearest-pairs") return(.np_conditional_ann_block(task, plan))
  if (family == "slope-pairs") return(.np_cdf_slope_pairs_block(task,plan))
  if (family == "nn-slope-pairs") return(.np_cdf_nn_slope_block(task,plan))
  if (family == "pairs-score") return(.np_conditional_pairs_block(task, plan))
  # Each task owns complete draws. Only this calibration can discard the
  # site coordinates before gathering. Other Gaussian callers need them.
  if (identical(family, "gaussian-maximum")) {
    z <- abs(plan[["factor"]] %*% task[["value"]]) / plan[["scale"]]
    return(matrix(matrixStats::colMaxs(z, useNames=FALSE), ncol=1L))
  }
  if (family == "gaussian") return(t(plan$factor %*% task$value))
  if (family == "cdf") return(t(.np_conditional_cp_apply(plan, task$value)))
  z <- plan$z; Y <- task$value; out <- matrix(0, z$m, task$bsz)
  for (j in seq_len(z$ny)) {
    v <- (z$gy[j]-Y)/z$h[2]; K <- stats::dnorm(v)/z$h[2]
    R <- crossprod(z$A, K-plan$mean[,j]) + crossprod(z$D, v*v*K-plan$mean[,z$ny+j])
    ii <- which(z$iy == j); out[ii, ] <- R[z$ix[ii], , drop=FALSE]
  }
  t(out)
}

.np_conditional_dispatch <- function(tasks, plan, family, m) {
  # Coordinator-generated plain response/innovation blocks preserve the exact
  # serial stream and require no worker-side RNG replay or public refitting.
  worker <- function(task, plan, family) .np_conditional_root_block(task,plan,family)
  bindings<-list(.np_conditional_root_block=.np_conditional_root_block,
    .np_conditional_cp_apply=.np_conditional_cp_apply)
  if (identical(family, "lp-response")) bindings$.np_conditional_lp_response_block <- .np_conditional_lp_response_block
  if (identical(family,"stratified-pairs")) bindings$.np_conditional_strata_block <- .np_conditional_strata_block
  if (identical(family, "paired-ratio-max"))
    bindings$.np_conditional_pairs_ratio_max <- .np_conditional_pairs_ratio_max
  if (identical(family, "nearest-pairs"))
    bindings <- c(bindings, list(.np_conditional_ann_block = .np_conditional_ann_block,
      .np_conditional_ann_donors = .np_conditional_ann_donors,
      .np_conditional_ann_layer = .np_conditional_ann_layer, .np_marginal_nn_radius = .np_marginal_nn_radius))
  if (identical(family, "slope-pairs")) bindings$.np_cdf_slope_pairs_block <- .np_cdf_slope_pairs_block
  if (identical(family, "nn-slope-pairs")) bindings$.np_cdf_nn_slope_block <- .np_cdf_nn_slope_block
  if (identical(family, "pairs-score")) bindings$.np_conditional_pairs_block <- .np_conditional_pairs_block
  if (identical(family,"jackknife-mp1")) bindings<-c(bindings,list(
    .np_conditional_mp1_block=.np_conditional_mp1_block,
    .np_conditional_mp1_variance=.np_conditional_mp1_variance,
    .np_conditional_mp1_between=.np_conditional_mp1_between,
    .np_conditional_den_probabilities=.np_conditional_den_probabilities))
  label <- plan[["tile.label"]]
  if (is.null(label)) label <- "Conditional inference"
  out <- .npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out=m,
    what="conditional inference", profile.where="mpi.applyLB:conditional-inference",
    progress.label=label, progress.unit="rep",
    required.bindings=bindings, plan=plan, family=family)
  t(out)
}

# Audit the covariance on the scale entering the simulated maximum. A
# tiny absolute error before standardization can dominate a tail coordinate.
# Check both triangles even when inputs have small antisymmetric roundoff.
# Avoid copying the complete factor for every block by reusing row tiles.
.np_conditional_factor_ok <- function(C,F,scale) {
  m <- nrow(C)
  tol <- sqrt(.Machine$double.eps)
  block <- 256L
  for (first in seq.int(1L,m,by=block)) {
    i <- first:min(m,first+block-1L)
    A <- F[i,,drop=FALSE]
    for (other in seq.int(1L,first,by=block)) {
      j <- other:min(m,other+block-1L)
      a <- if (other==first) tcrossprod(A) else tcrossprod(A,F[j,,drop=FALSE])
      delta <- a-C[i,j,drop=FALSE]
      if (!isTRUE(max(abs(t(delta/scale[i])/scale[j]))<=tol)) return(FALSE)
      if (other!=first) {
        delta <- t(a)-C[j,i,drop=FALSE]
        if (!isTRUE(max(abs(t(delta/scale[j])/scale[i]))<=tol)) return(FALSE)
      }
    }
  }
  TRUE
}

.np_conditional_factor <- function(C, scale) {
  factor <- function(M) {
    e <- eigen(M, symmetric=TRUE)
    if (min(e$values) < -max(e$values)*1e-10) stop("conditional pilot covariance is not positive semidefinite", call.=FALSE)
    sweep(e$vectors, 2L, sqrt(pmax(e$values, 0)), `*`)
  }
  # Preserve both the original PSD check and the seeded draw basis
  # whenever it reproduces the covariance used for calibration.
  F <- factor(C)
  if (.np_conditional_factor_ok(C,F,scale)) return(F)
  F <- factor(t(C/scale)/scale)*scale
  if (!.np_conditional_factor_ok(C,F,scale))
    stop("could not reproduce conditional pilot covariance on the calibration scale", call.=FALSE)
  F
}

.np_conditional_gaussian <- function(center, C, group, B, alpha, distinct, cdf) {
  s <- sqrt(diag(C))
  if (any(!is.finite(s)) || any(s <= 0)) stop("nonpositive conditional pilot variance", call.=FALSE)
  scale <- unname(vapply(split(s, group), max, 0.0)[as.character(group)])
  # Copies of a target share one simulated coordinate and one hypothesis.
  size <- sum(distinct)
  if (size < nrow(C)) C <- C[distinct, distinct, drop=FALSE]
  F <- .np_conditional_factor(C,scale[distinct])
  # Chunk only at complete RNG blocks. Retain one maximum per draw.
  maxima <- numeric(B)
  batch <- as.integer(128L * max(1L, floor(2^22 / (128 * size))))
  for (first in seq.int(1L, B, by=batch)) {
    ii <- first:min(B, first+batch-1L)
    tasks <- .np_conditional_tasks(list(m=size), length(ii), gaussian=TRUE)
    maxima[ii] <- .np_conditional_dispatch(tasks, list(factor=F, scale=scale[distinct]),
                                            "gaussian-maximum", 1L)
  }
  critical <- max(stats::qnorm(1-alpha/2), as.numeric(stats::quantile(maxima, 1-alpha, type=1L)))
  make <- function(w) cbind(lower=center-w, upper=center+w)
  bands <- list(pointwise=make(stats::qnorm(1-alpha/2)*s), simultaneous=make(critical*scale),
    bonferroni=make(if(cdf) max(critical,stats::qnorm(1-alpha/(2*size)))*scale else pmax(stats::qnorm(1-alpha/(2*size))*s,critical*scale)))
  list(center=center, se=s, scale=scale, critical=critical, bands=bands)
}

.np_conditional_inference <- function(x, y, grid, h, cdf, method, calibration,
                                      B=9999L, alpha=.05, cdf.centers=NULL, construction=NULL, response.kernel="gaussian", pointwise=NULL, response.bounds=NULL, response.order=2L, conditioning.bounds=NULL, simultaneous=NULL, shape=NULL) {
  allocation <- .np_conditional_workspace(x, y, grid, h, B, identical(construction, "pairs-score"))
  B <- allocation$B
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("alpha must lie in (0, 0.5)", call.=FALSE)
  if (identical(construction, "pairs-score")) {
    if (identical(cdf, FALSE)) {
      if (method != "bootstrap" || !identical(calibration, "default") ||
          !response.kernel %in% c("epanechnikov", "uniform") || response.order != 2L ||
          !is.null(pointwise) || !is.null(response.bounds) || !is.null(conditioning.bounds) ||
          (!is.null(simultaneous) && !identical(simultaneous, "scale-sensitivity")) ||
          (identical(response.kernel, "uniform") && !identical(simultaneous, "scale-sensitivity")))
        stop("invalid conditional density pairs-score inputs", call. = FALSE)
      .np_conditional_runtime_admit(length(x), B)
      return(.np_conditional_pairs_score(x, y, grid, h, B, alpha, NULL, allocation$estimated.bytes,
        allocation[["tile.size"]], response.kernel, simultaneous = simultaneous, density = TRUE))
    }
    if (!isTRUE(cdf) || method != "bootstrap" || !identical(calibration, "default") ||
        !is.matrix(cdf.centers) || !identical(dim(cdf.centers), c(nrow(grid), if (!is.null(conditioning.bounds) || response.order > 2L || response.kernel %in% c("epanechnikov", "uniform", "beta")) 1L else 2L)) ||
        any(!is.finite(cdf.centers[, 1L])))
      stop("invalid conditional CDF pairs-score inputs", call. = FALSE)
    .np_conditional_runtime_admit(length(x), B)
    return(.np_conditional_pairs_score(x, y, grid, h, B, alpha, cdf.centers[, 1L],
                                       allocation$estimated.bytes, allocation[["tile.size"]], response.kernel, pointwise, response.bounds, response.order, conditioning.bounds, simultaneous=simultaneous, shape=shape))
  }
  if (!is.logical(cdf) || length(cdf)!=1L || is.na(cdf) ||
      !method %in% c("asymptotic", "bootstrap") ||
      (method=="bootstrap" && !calibration %in% c("symmetric-sd", "asymmetric-sd")))
    stop("invalid conditional inference method", call.=FALSE)
  if (identical(construction,"jackknife-mp1")) {
    if (cdf || method!="bootstrap" || !identical(calibration,"asymmetric-sd"))
      stop("invalid MP1 inference route",call.=FALSE)
    .np_conditional_mp1_workspace(x,y,grid,h,B)
    .np_conditional_runtime_admit(length(x),B)
    return(.np_conditional_mp1_inference(x,y,grid,h,B,alpha))
  }
  .np_conditional_runtime_admit(length(x),B)
  distinct <- .np_conditional_profile_rows(grid)$first
  family.size <- sum(distinct)
  if (cdf) {
    z <- .np_conditional_context(x,y,grid,h)
    if (!is.matrix(cdf.centers) || !identical(dim(cdf.centers), c(nrow(grid),2L)) ||
        any(!is.finite(cdf.centers))) stop("CDF inference requires native-compatible centers", call.=FALSE)
    center <- cdf.centers[,2L]; original <- cdf.centers[,1L]
    coordinate <- identical(calibration, "coordinate-sd") && method == "asymptotic"
    if (!coordinate) bounds <- .np_conditional_weighted_range(x,grid,h[1L])
    if (method=="asymptotic") {
      mm <- .np_conditional_moments(z,sqrt(2),96L)
      covariance <- .np_conditional_conditional_cov(z,mm,"analytic")
      group <- if (coordinate) seq_len(z$m) else grid$x
      base <- .np_conditional_gaussian(center,covariance,group,B,alpha,distinct,TRUE)
      out <- if (coordinate) base else .np_conditional_range_envelope(base,grid$x,bounds,"sharp-score",alpha)
    } else {
      plan <- .np_conditional_cp_plan(z,B,256*1024^2)
      roots <- .np_conditional_dispatch(.np_conditional_tasks(z,B),plan,"cdf",z$m)
      base <- .np_conditional_bootstrap_slice(center,roots,grid$x,calibration,alpha,family.size)
      out <- .np_conditional_bootstrap_score(base,grid$x,bounds,calibration,alpha)
      covariance <- NULL
    }
  } else {
    z <- .np_conditional_den_context(x,y,grid,h)
    ctr <- .np_conditional_den_center(z); original <- ctr$original
    if (method=="asymptotic") {
      z <- .np_conditional_jack_context(z); center <- .np_conditional_jack_center(z)
      p <- .np_conditional_jack_pilot(z); covariance <- p$covariance
      base <- .np_conditional_gaussian(center,covariance,seq_len(z$m),B,alpha,distinct,FALSE)
      out <- if (identical(calibration, "coordinate-sd")) base else
        .np_conditional_marginal_guard(base,.np_conditional_jack_range(z),
        list(range_interval=.np_conditional_range_interval),alpha)
    } else {
      center <- ctr$corrected; p <- .np_conditional_den_pilot(z)
      roots <- .np_conditional_dispatch(.np_conditional_tasks(z,B),list(z=z,mean=p$mean),"density",z$m)
      base <- .np_conditional_bootstrap_slice(center,roots,grid$x,calibration,alpha,family.size)
      out <- .np_conditional_bootstrap_score(base,grid$x,.np_conditional_den_range(z),calibration,alpha)
      covariance <- NULL
    }
  }
  out$original <- original; out$se <- base$se; out$scale <- base$scale
  out$covariance <- covariance
  out$covariance.provenance <- if(method=="asymptotic") "complete conditional-pilot moments, including correction cross terms" else "complete corrected conditional-pilot roots; empirical marginal scales and family extremes"
  out$alpha <- alpha; out$B <- B
  out$law <- "conditional-pilot"; out$correction <- if(!cdf && method=="asymptotic") "jackknife" else "analytic"
  out$calibration <- if(method=="asymptotic") "gaussian-score" else calibration
  out$physical.bandwidth <- h; out$grid <- grid
  out$scope <- "experimental LC; one continuous X and Y; fixed Gaussian2; requested finite target family"
  out$estimated.numerical.bytes <- allocation$estimated.bytes
  out$resolution.limited <- method=="bootstrap" && B*alpha/(2*family.size)<1
  out
}

# Native-compatible original/analytic CDF centers. The fixed-X covariance and
# response law retain their frozen Gaussian moment owners. In particular this
# must not replace the native integral by pnorm: the native approximation depends
# on its computational route, and the retained coverage cases used that center.
.np_conditional_pairs_kernel_guard <- function(bws, x, y, ex, ey, hx, hy, target, wide.compact.x=FALSE, allow.flat.x=FALSE, fitted.x=FALSE, eligibility.only=FALSE) {
  if (npLogicalOption("np.largeh",TRUE)) {
    tol <- getOption("np.largeh.rel.tol",1e-3)
    if (!is.numeric(tol) || length(tol)!=1L || !is.finite(tol) || tol<=0 || tol>=.1)
      stop("invalid np.largeh.rel.tol",call.=FALSE)
    t <- sqrt(-2*log(1-tol))
    tx <- if (wide.compact.x) switch(bws$cxkertype, uniform=1-32*.Machine$double.eps,
      epanechnikov=sqrt(tol), t) else t
    ty <- switch(bws$cykertype, uniform = 1, epanechnikov = sqrt(tol), t)
    # The new response-kernel route uses both ordinary and sqrt(2)-wide ratios.
    enlargement <- if (wide.compact.x || identical(bws$cxkertype, "beta") || bws$cykerorder > 2L || bws$cykertype %in% c("epanechnikov", "uniform", "beta")) sqrt(2) else 1
    xrange <- if (identical(bws$cxkertype, "beta")) Inf else diff(range(x[[1L]], ex[[1L]]))
    if (allow.flat.x && xrange < (hx / sqrt(2)) * tx * (1 - 32*.Machine$double.eps)) {
      # At the narrowest pilot every possible pair of donor and target is
      # within the native constant-kernel radius, including in every resample.
      return(TRUE)
    }
    if((!fitted.x && !identical(bws$cxkertype, "beta") && xrange<=enlargement*hx*tx) ||
       (bws$cykerorder == 2L && !identical(bws$cykertype, "beta") && diff(range(y[[1L]],ey[[1L]]))<=enlargement*hy*ty)) {
      if (eligibility.only) return(FALSE)
      stop(paste("experimental conditional", target, "inference does not admit the near-constant kernel substitution"), call. = FALSE)
    }
  }
  if (eligibility.only) TRUE
}

.np_conditional_cdf_centers <- function(bws, x, y, ex, ey) {
  hx <- .npcdhat_physical_bandwidth(bws,"x"); hy <- .npcdhat_physical_bandwidth(bws,"y")
  .np_conditional_pairs_kernel_guard(bws, x, y, ex, ey, hx, hy, "CDF")
  K <- .np_conditional_literal_density_matrix(.npcdhat_make_xkbw(bws,x),x,ex,"normal")
  G <- .np_conditional_literal_density_matrix(.npcdhat_make_ybw(bws,y),y,ey,"integral")
  if (identical(bws$cxkertype, "beta") || bws$cykerorder > 2L || bws$cykertype %in% c("epanechnikov", "uniform", "beta")) {
    mass <- rowSums(K)
    if (any(!is.finite(mass)) || any(mass <= 0))
      stop("conditional CDF denominator is undefined", call. = FALSE)
    return(cbind(original = rowSums(K * G) / mass))
  }
  u <- outer(ex[[1L]],x[[1L]],"-")/hx; v <- outer(ey[[1L]],y[[1L]],"-")/hy
  a <- (u^2-1)/2; R <- -v*stats::dnorm(v)/2
  g0 <- G[,1L]; r0 <- R[,1L]; g <- G-g0; rr <- R-r0; ds <- rowSums(K)
  if(any(!is.finite(ds)) || any(ds<=0)) stop("conditional CDF denominator is undefined",call.=FALSE)
  theta <- rowSums(K*g)/ds; ar <- rowSums(K*(a*g+rr))/ds; cr <- rowSums(K*a)/ds
  cbind(original=g0+theta,analytic=g0-r0+theta-ar+theta*cr)
}

# Both conditional plot engines use the same construction to name a band.
.np_conditional_display_construction <- function(control, calibration, bws=NULL) {
  if (identical(control[["cdf.constraint", exact = TRUE]], "raw-sd"))
    return("shape-constrained-sd")
  if (identical(control[["pointwise", exact = TRUE]], "local-wilson"))
    return("pairs-local-wilson")
  construction <- control[["construction", exact = TRUE]]
  if (identical(calibration, "coordinate-sd"))
    return("conditional-gaussian-coordinate-sd")
  if (identical(construction,"lp-response") && isTRUE(calibration %in% c("response-sd","response-percentile")))
    return(if (calibration == "response-sd") "lp-response-coordinate-sd" else "lp-response-direct-ranks")
  if (identical(construction, "lp-response") &&
      identical(control[["simultaneous", exact = TRUE]], "slice-bonferroni"))
    return("lp-response-slice")
  if (identical(construction, "lp-response"))
    return(if (inherits(bws, "condbandwidth")) "lp-response-cdf" else construction)
  if (identical(construction, "jackknife") && inherits(bws, "condbandwidth"))
    return("cdf-jackknife")
  if (identical(construction, "jackknife") && inherits(bws,"conbandwidth") &&
      .np_conditional_strata_density_profile(bws))
    return("stratified-density-jackknife")
  if (identical(construction,"density-spacing") && isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd")))
    return("density-spacing-sd")
  if (identical(construction,"pairs-score") && isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd")))
    return("pairs-score-sd")
  if (identical(construction, "block-reference") && calibration %in% c("symmetric-sd","asymmetric-sd"))
    return(paste0("block-",calibration))
  if (identical(construction,"nearest-jackknife") && !is.null(bws) &&
      !identical(bws$cykertype,"beta") && any(is.finite(c(bws$cykerlb,bws$cykerub))))
    return("bounded-nearest-jackknife")
  if (identical(construction, "nearest-pairs") && isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd")) &&
      !is.null(bws) && any(is.finite(c(bws$cykerlb,bws$cykerub))) &&
      (!identical(bws$cykertype,"beta") || (inherits(bws,"condbandwidth") && identical(bws$cykerbound,"range"))))
    return(paste0("bounded-nearest-",calibration))
  if (identical(construction, "nearest-pairs") && identical(calibration,"asymmetric-sd"))
    return("nearest-directional-sd")
  if (identical(construction, "nearest-pairs") && identical(calibration, "symmetric-sd"))
    return("nearest-sd")
  if (construction %in% c("pairs-score", "stratified-pairs", "nearest-pairs",
                          "nearest-jackknife", "slope-score", "bounded-response", "block-reference", "density-spacing", "smoothed-variance", "smoothed-density"))
    return(construction)
  "conditional-pilot"
}

.np_conditional_plot_interval <- function(bws, x, y, ex, ey, cdf, method,
                                          calibration, B, alpha, band, construction=NULL, pointwise=NULL, simultaneous=NULL, proper.control=NULL, law=NULL, blocklen=NULL, block.automatic=FALSE, block.check=NULL,
                                          cdf.constraint=NULL, pilot.bandwidth=NULL) {
  .np_plot_corrected_activity_run("Preparing conditional inference", {
  ex <- toFrame(ex); ey <- toFrame(ey)
  if (identical(construction, "pairs-score") && ncol(x)==1L &&
      identical(bws$cxkertype, "gaussian") && !identical(bws$cxkerbound, "none") &&
      any(ex[[1L]] < bws$cxkerlb[1L] | ex[[1L]] > bws$cxkerub[1L]))
    stop("conditional pairs-score targets must lie inside the fitted conditioning support", call.=FALSE)
  scalar.gaussian.density <- !cdf && identical(construction, "pairs-score") &&
    ncol(x) == 1L && identical(bws$cykertype, "gaussian")
  if (scalar.gaussian.density && !identical(band, "pointwise"))
    stop("scalar Gaussian conditional density pairs-score is qualified for pointwise percentile intervals; use density-spacing for joint bands", call. = FALSE)
  shape <- if (!is.null(proper.control)) .np_conditional_cdf_shape_plan(ex,ey,proper.control)
  selection <- NULL
  if (isTRUE(construction %in% c("block-reference","smoothed-density")) &&
      identical(method,"bootstrap") && isTRUE(law %in% c("fixed","geom"))) {
    selection <- .np_udist_bc_block_request(x,law,blocklen)
    if (identical(block.check, "realized")) selection$block.check <- block.check
    if (block.automatic && !is.null(blocklen)) {
      selection$automatic <- TRUE
      selection$source <- "b.star(xdat, round=TRUE)[1,1]"
      selection$owner <- "shared plot normalization"
    }
  }
  if (identical(construction, "lp-response")) {
    a <- .np_conditional_lp_response(bws, x, y, ex, ey, cdf, pilot.bandwidth, B, alpha, band,
      guarded = identical(simultaneous, "slice-bonferroni"), calibration = calibration)
  } else if (identical(construction, "smoothed-density")) {
    a <- .np_conditional_smooth_density(bws, x, y, ex, ey, alpha, band, B,
                                        paired=identical(method, "bootstrap"), block.selection=selection)
  } else if (identical(construction, "smoothed-variance")) {
    a <- .np_conditional_smooth_cdf(bws, x, y, ex, ey, alpha, pairs.draws=if (identical(method,"bootstrap")) B)
  } else if (identical(construction,"block-reference")) {
    if (length(law)!=1L || !law %in% c("fixed","geom"))
      stop("conditional block reference requires the requested pairs law",call.=FALSE)
    grid <- data.frame(x=ex[[1L]],y=ey[[1L]])
    if (ncol(x) == 2L) grid$x2 <- ex[[2L]]
    a <- if (!identical(bws$type,"fixed"))
      .np_conditional_ann_inference(bws,x[[1L]],y[[1L]],grid,B,alpha,cdf,band=band,block.selection=selection,
        other.x=if (ncol(x) == 2L) x[[2L]], paired.sd=calibration %in% c("symmetric-sd","asymmetric-sd"),asymmetric=identical(calibration,"asymmetric-sd"))
    else .np_conditional_time_reference(bws,x[[1L]],y[[1L]],grid,B,alpha,band,selection,cdf,calibration,
      other.x=if (ncol(x) == 2L) x[[2L]])
  } else if (isTRUE(cdf) && identical(construction,"pairs-score") &&
             (isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd")) ||
              (bws$xndim == 1L && identical(bws$cxkertype, "beta") && identical(calibration, "default") &&
               (bws$cykertype %in% c("epanechnikov", "uniform") ||
                (identical(bws$cxkerbound, "range") && identical(bws$cykertype, "gaussian")))))) {
    a <- .np_conditional_bounded_response(bws,x[[1L]],y[[1L]],data.frame(x=ex[[1L]],y=ey[[1L]]),
      B,alpha,band,method,cdf,calibration=calibration,score.cdf=TRUE)
  } else if (identical(construction, "jackknife") &&
             ((isTRUE(cdf) && bws$xndim %in% c(1L, 2L) && bws$xncon == 0L) ||
              (!cdf && .np_conditional_strata_density_profile(bws)))) {
    a <- .np_conditional_strata_inference(bws,x,y,ex,ey,B,alpha,cdf,gaussian=TRUE,band=band)
  } else if (isTRUE(cdf) && identical(construction, "jackknife")) {
    a <- .np_conditional_bounded_response(bws, x[[1L]], y[[1L]],
      data.frame(x=ex[[1L]], y=ey[[1L]]), B, alpha, band, method, cdf, cdf.jackknife=TRUE)
  } else if (isTRUE(construction %in% c("bounded-response","density-spacing"))) {
    a <- .np_conditional_bounded_response(bws,x[[1L]],y[[1L]],data.frame(x=ex[[1L]],y=ey[[1L]]),B,alpha,band,method,cdf,
      density.spacing=identical(construction,"density-spacing"),calibration=calibration)
  } else if (identical(construction,"slope-score")) {
    grid <- data.frame(x=ex[[1L]],y=ey[[1L]])
    a <- if (identical(bws$type,"fixed"))
      .np_cdf_slope_inference(bws,x[[1L]],y[[1L]],grid,B,alpha,band,pairs=identical(method,"bootstrap"),density=!cdf)
    else .np_cdf_nn_slope_inference(bws,x[[1L]],y[[1L]],grid,B,alpha,band)
  } else if (identical(construction, "stratified-pairs")) {
    a <- .np_conditional_strata_inference(bws,x,y,ex,ey,B,alpha,cdf)
  } else if (isTRUE(construction %in% c("nearest-pairs","nearest-jackknife"))) {
    grid <- data.frame(x = ex[[1L]], y = ey[[1L]])
    if (ncol(x) == 2L) grid$x2 <- ex[[2L]]
    a <- .np_conditional_ann_inference(bws, x[[1L]], y[[1L]], grid, B, alpha, cdf,
      other.x = if (ncol(x) == 2L) x[[2L]],
      gaussian=identical(construction,"nearest-jackknife"),band=band,
      paired.sd=identical(method,"bootstrap") && isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd")),
      asymmetric=identical(calibration,"asymmetric-sd"),
      shape=if (is.null(cdf.constraint)) shape)
    if (!is.null(cdf.constraint))
      a <- .np_conditional_cdf_shape_raw_sd(a, shape)
  } else if (identical(construction, "pairs-score") &&
      (scalar.gaussian.density || ncol(x) == 2L || identical(simultaneous, "rms-envelope"))) {
    a <- .np_conditional_profile_inference(bws, x, y, ex, ey, B, alpha, pointwise, simultaneous, density = !cdf, band = band)
  } else {
    grid <- data.frame(x=ex[[1L]], y=ey[[1L]])
    h <- c(.npcdhat_physical_bandwidth(bws,"x"), .npcdhat_physical_bandwidth(bws,"y"))
    coordinate <- identical(calibration, "coordinate-sd") && method == "asymptotic"
    normal <- identical(band, "pmzsd") || (coordinate && identical(band, "pointwise"))
    lc.gaussian <- method == "asymptotic" &&
      identical(construction, if (cdf) "analytic" else "jackknife")
    if (normal && (lc.gaussian || (method == "bootstrap" && identical(construction, "analytic")))) {
      cc <- if (cdf) .np_conditional_normal_centers(bws, x, y, ex, ey)
      a <- .np_conditional_normal_grid(x[[1L]], y[[1L]], grid, h, B, alpha, cc, method == "bootstrap")
    } else if (lc.gaussian && .np_conditional_dense_bytes(nrow(x), nrow(grid),
        length(unique(grid$x)), length(unique(grid$y)), B) > 256*1024^2) {
      .np_conditional_grid_admit(nrow(grid), length(unique(grid$y)), TRUE)
      cc <- if (cdf) .np_conditional_normal_centers(bws, x, y, ex, ey)
      a <- .np_conditional_lc_gaussian(x[[1L]], y[[1L]], grid, h, B, alpha, cc, FALSE,
                                       coordinate = coordinate)
    } else {
      .np_conditional_workspace(x[[1L]], y[[1L]], grid, h, B, identical(construction, "pairs-score"))
      if (!cdf && identical(construction, "pairs-score"))
        .np_conditional_pairs_kernel_guard(bws, x, y, ex, ey, h[1L], h[2L], "density")
      cc <- if(cdf) .np_conditional_cdf_centers(bws,x,y,ex,ey) else NULL
      a <- .np_conditional_inference(x[[1L]],y[[1L]],grid,h,cdf,method,calibration,B,alpha,cc,construction,response.kernel=bws$cykertype,pointwise=pointwise,
                                     response.bounds=if (identical(bws$cykertype, "beta")) c(bws$cykerlb, bws$cykerub), response.order=bws$cykerorder,
                                     conditioning.bounds=if (identical(bws$cxkertype, "beta")) c(bws$cxkerlb, bws$cxkerub),
                                     simultaneous=simultaneous,shape=shape)
    }
  }
  if (identical(calibration, "coordinate-sd")) {
    if (band == "pointwise") names(a$bands) <- "pointwise"
    a$calibration <- "coordinate-sd"
    a$construction <- "conditional-gaussian-coordinate-sd"
    a$studentization <- "coordinate SD from the complete corrected covariance"
  }
  if (isTRUE(a$resolution.limited)) {
    if (identical(construction, "lp-response")) {
      limited <- a$resolution$band[a$resolution$limited]
      .np_warning(sprintf("LP response %s tails have limited finite-draw resolution on this grid. Increase B for finer resolution.",
                          paste(limited, collapse = " and ")))
    } else if (scalar.gaussian.density || identical(a$resolution.scope, "pointwise")) {
      .np_warning("Pointwise pairs tails have limited finite-draw resolution; increase B for better tail resolution")
    } else if (identical(construction, "density-spacing")) {
      .np_warning("Density-spacing pairs tails have limited finite-draw resolution on the requested grid; increase B for finer tail resolution")
    } else if (identical(simultaneous, "design-envelope")) {
      if (band %in% c("all", "bonferroni"))
        .np_warning(sprintf(paste("Bonferroni tails on %d targets use order statistics",
          "%d and %d of %d. The empirical tails cannot resolve the requested probability;",
          "the reported limits include the simultaneous band."),
          a$resolution$family.size, a$resolution$lower.index, a$resolution$upper.index, B))
    } else {
      .np_warning(paste(a$law, "Bonferroni tails have limited finite-draw resolution; increase B for better tail resolution"))
    }
  }
  widths <- lapply(a$bands,function(v)cbind(lower=a$center-v[,1L],upper=v[,2L]-a$center,center=a$center))
  chosen <- if(band=="all") "simultaneous" else band
  list(err=widths[[chosen]], all.err=widths, inference=a)
  })
}

.np_conditional_plot_fields <- function(object, interval, band) {
  a <- interval$inference; object$inference <- a
  if (isTRUE(a$projection.applied)) {
    object$proper.requested <- object$proper.applied <- TRUE
    object$proper.status <- if (is.null(a[["proper.status", exact = TRUE]]))
      "corrected center and bootstrap replicates projected" else a[["proper.status", exact = TRUE]]
    object$proper.method <- "isotonic"
  }
  object$bias.corrected <- a$center; object$bias <- a$original-a$center
  chosen <- if(band=="all") "simultaneous" else band
  object$conderr <- sweep(a$bands[[chosen]],1L,a$center,`-`)
  object
}

.np_conditional_runtime_admit <- function(n,B) {
  .npRmpi_bootstrap_fanout_enabled(n=n,B=B,chunk.size=128L,what="conditional inference")
  invisible(NULL)
}
