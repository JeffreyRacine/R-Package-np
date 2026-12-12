# Private distribution-specific inference controls; no regression pilot state.
np_udist_bias_control <- function(construction = c("joint-process", "cdf", "legacy", "categorical-extrapolation", "bounded-polynomial", "orthant-envelope", "nearest-pairs", "block-reference", "nearest-jackknife"),
                                   calibration = c("default", "score-envelope", "boundary-rank")) {
  construction <- match.arg(construction)
  calibration <- match.arg(calibration)
  if (identical(calibration, "default"))
    return(structure(list(construction = construction, version = 1L),
                     class = "np_udist_bias_control"))
  if (!identical(construction, "joint-process"))
    stop(paste(calibration, "requires the joint-process CDF construction"), call. = FALSE)
  structure(list(construction = construction, calibration = calibration, version = 2L),
            class = "np_udist_bias_control")
}

.np_udist_plot_prepare <- function(control, bws, x, center, method, bootstrap, band, blocklen = NULL, block.automatic = FALSE, calibration = NULL) {
  if (isTRUE(calibration %in% c("donor-sd","donor-percentile")))
    return(.np_marginal_draw_prepare(bws, x, method, bootstrap, calibration, blocklen,
                                     block.automatic, density=FALSE))
  if (identical(control,np_udist_bias_control("nearest-jackknife"))) {
    normal <- identical(band,"pmzsd")
    if (!identical(center,"bias-corrected") || !identical(method,"asymptotic") ||
        !(is.null(calibration) || identical(calibration,"default")) || (normal && identical(bws$ckertype,"beta")))
      stop("nearest-jackknife requires asymptotic corrected CDF levels with symmetric bands or radial pointwise normal-SD",call.=FALSE)
    state <- .np_udist_nn_percentile_prepare(bws,x)
    state$nn.symmetric <- TRUE
    state$plot.calibration <- if (normal) "normal-quantile" else "symmetric-sd"
    state$plot.law <- "gaussian"
    return(state)
  }
  if (identical(control, np_udist_bias_control("nearest-pairs"))) {
    normal <- identical(band,"pmzsd") && (is.null(calibration) || identical(calibration,"default"))
    envelope <- !identical(band,"pmzsd") && identical(calibration,"tail-envelope")
    symmetric <- !identical(band,"pmzsd") && identical(calibration,"symmetric-sd")
    if (!identical(center,"bias-corrected") || !identical(method,"bootstrap") ||
        !identical(bootstrap,"inid") || !(normal || envelope || symmetric) ||
        (normal && identical(bws$ckertype,"beta")))
      stop("nearest-pairs CDF standard errors require iid corrected bootstrap, an explicit symmetric SD or asymmetric SD envelope, or radial pointwise normal-SD",call.=FALSE)
    state <- .np_udist_nn_percentile_prepare(bws,x)
    if (symmetric) {
      state$nn.symmetric <- TRUE
      state$plot.calibration <- "symmetric-sd"
      return(state)
    }
    state$nn.sd <- TRUE
    state$plot.calibration <- if (normal) "normal-quantile" else "tail-envelope"
    return(state)
  }
  if (identical(control,np_udist_bias_control("block-reference"))) {
    normal <- identical(band,"pmzsd") && (is.null(calibration) || identical(calibration,"default"))
    if (normal && !(bws$type %in% c("fixed","generalized_nn","adaptive_nn") && isTRUE(bws$ckerorder==2L) &&
        is.data.frame(x) && ncol(x)==1L && is.numeric(x[[1L]]) &&
        ((identical(bws$ckertype,"beta") && identical(bws$ckerbound,"fixed")) ||
         (bws$ckertype %in% c("gaussian","epanechnikov","uniform") && identical(bws$ckerbound,"none")))))
      stop("block-reference normal-SD requires a scalar second-order CDF on unbounded radial or known beta support",call.=FALSE)
    sd.band <- isTRUE(calibration %in% c("symmetric-sd","asymmetric-sd"))
    joint <- identical(bws$type,"fixed") && is.data.frame(x) && ncol(x) %in% 2:5
    joint.nn <- bws$type %in% c("adaptive_nn","generalized_nn") && is.data.frame(x) && ncol(x)==2L
    higher.nn <- !joint.nn && bws$type %in% c("adaptive_nn","generalized_nn") &&
      bws$ckerorder %in% c(4L,6L,8L) && identical(bws$ckerbound,"none") &&
      bws$ckertype %in% c("gaussian","epanechnikov")
    bounded.fixed <- identical(bws$type,"fixed") && isTRUE(bws$ckerorder==2L) &&
      bws$ckerbound %in% c("fixed","range") && any(is.finite(c(bws$ckerlb,bws$ckerub))) &&
      !(identical(bws$ckertype,"beta") && identical(bws$ckerbound,"fixed"))
    bounded.nn <- bws$type %in% c("adaptive_nn","generalized_nn") && isTRUE(bws$ckerorder==2L) &&
      ((bws$ckertype %in% c("gaussian","epanechnikov","uniform") && bws$ckerbound %in% c("fixed","range")) ||
        (identical(bws$ckertype,"beta") && identical(bws$ckerbound,"range")))
    if (!identical(center,"bias-corrected") || !identical(method,"bootstrap") ||
        !bootstrap %in% c("fixed","geom") || (!normal && !sd.band && !identical(calibration,"pairs-percentile")) ||
        !bws$type %in% c("fixed","generalized_nn","adaptive_nn") || !is.data.frame(x) ||
        (!joint && !joint.nn && (ncol(x)!=1L || !is.numeric(x[[1L]]))))
      stop("block-reference requires corrected scalar CDF paired intervals with fixed or geometric blocks",call.=FALSE)
    if (!joint && !joint.nn && sd.band && (identical(band,"pmzsd") || (bws$ckerorder!=2L && !higher.nn) ||
        !bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta") ||
        (!bounded.fixed && !bounded.nn && !identical(bws$ckerbound,if (bws$ckertype=="beta") "fixed" else "none"))))
      stop("ordered CDF SD bands require a second-order unbounded kernel or known-support beta",call.=FALSE)
    state <- if (joint.nn) {
      if (identical(band,"pmzsd"))
        stop("bivariate nearest-neighbour block CDF bands require a calibrated coverage scope",call.=FALSE)
      z <- .np_udist_joint_nn_prepare(bws,x,calibration)
      z$block.joint.cdf <- TRUE
      z
    } else if (joint) {
      if (identical(band,"pmzsd") || !isTRUE(bws$ckerorder==2L))
        stop("joint CDF block envelopes require second-order kernels and a coverage scope",call.=FALSE)
      if (!all(vapply(x,is.numeric,logical(1))) && (is.null(blocklen) || isTRUE(block.automatic)))
        stop("mixed joint CDF block envelopes require an explicit block length",call.=FALSE)
      z <- .np_udist_orthant_fixed_geometry(bws,x)
      z$block.joint.cdf <- TRUE
      z
    } else if (bounded.fixed) {
      z <- .np_udist_orthant_fixed_geometry(bws,x,block.cdf=TRUE)
      z$block.fixed.cdf <- TRUE
      z
    } else if (higher.nn) {
      if (identical(band,"pmzsd"))
        stop("higher-order block CDF intervals require a calibrated coverage scope",call.=FALSE)
      z <- .np_udist_nn_percentile_prepare(bws,x,higher=TRUE)
      z$block.kernel.order <- bws$ckerorder
      z
    } else if (bounded.nn) {
      z <- .np_udist_nn_percentile_prepare(bws,x,bounded=TRUE)
      z$block.nn.cdf <- TRUE
      z$known <- identical(bws$ckerbound,"fixed")
      z
    } else if (identical(bws$type, "fixed")) .np_udist_bc_prepare(bws,x,allow.compact=TRUE)
      else .np_udist_nn_percentile_prepare(bws,x)
    state$plot.law <- bootstrap
    state$plot.block.selection <- .np_udist_bc_block_request(x,bootstrap,blocklen)
    if (isTRUE(block.automatic) && !is.null(blocklen)) {
      state$plot.block.selection$automatic <- TRUE
      state$plot.block.selection$source <- "b.star(xdat, round=TRUE)[1,1]"
      state$plot.block.selection$owner <- "shared plot normalization"
    }
    state$plot.calibration <- calibration
    if (normal) state$block.point <- TRUE
    state$block.reference <- TRUE
    return(state)
  }
  if (identical(control, np_udist_bias_control("orthant-envelope")))
    return(.np_udist_orthant_prepare(bws, x, center, method, bootstrap, calibration, band))
  if (identical(control, np_udist_bias_control("bounded-polynomial")))
    return(.np_udist_finite_prepare(bws, x, center, method, bootstrap, calibration))
  if (identical(control, np_udist_bias_control("categorical-extrapolation")))
    return(.np_categorical_plot_prepare(bws, x, TRUE, method, bootstrap, center, calibration))
  omitted <- is.null(control) && is.null(calibration)
  requested <- calibration
  control <- .np_plot_legacy_bias_control(calibration, control, "distribution", center, method)
  if (identical(calibration, "legacy")) calibration <- NULL
  calibration <- .np_plot_calibration_method(calibration, "distribution")
  if (identical(calibration, "default")) calibration <- NULL
  if (!is.null(calibration) && (!is.character(calibration) || length(calibration) != 1L ||
      is.na(calibration) || !calibration %in% c("absolute", "separate-tails", "tail-envelope", "smoothed-percentile", "pairs-percentile") ||
      !identical(center, "bias-corrected") || !identical(method, "bootstrap") ||
      !bootstrap %in% c("inid", "fixed", "geom") ||
      !band %in% c("pointwise", "simultaneous", "bonferroni", "all")))
    stop("explicit CDF calibration requires corrected joint-process bootstrap empirical bands", call. = FALSE)
  if (is.null(control)) {
    if (!identical(center, "bias-corrected")) return(NULL)
    control <- np_udist_bias_control()
  }
  construction <- if (is.list(control)) control[["construction", exact = TRUE]] else NULL
  control.calibration <- if (is.list(control)) control[["calibration", exact = TRUE]] else NULL
  if (is.null(control.calibration)) control.calibration <- "default"
  if (!is.character(control.calibration) || length(control.calibration) != 1L ||
      is.na(control.calibration) || !control.calibration %in% c("default", "score-envelope", "boundary-rank"))
    stop("bias.control must be created by np_udist_bias_control()", call. = FALSE)
  if (!inherits(control, "np_udist_bias_control") || length(construction) != 1L ||
      !is.character(construction) || is.na(construction) ||
      !construction %in% c("joint-process", "cdf", "legacy") ||
      !identical(control, np_udist_bias_control(construction, control.calibration)))
    stop("bias.control must be created by np_udist_bias_control()", call. = FALSE)
  if (!identical(center, "bias-corrected") || !method %in% c("asymptotic", "bootstrap"))
    stop("distribution bias.control requires center='bias-corrected' and asymptotic or bootstrap errors", call. = FALSE)
  if (!is.null(calibration) && !identical(construction, "joint-process"))
    stop("explicit CDF calibration requires the joint-process construction", call. = FALSE)
  if (identical(control.calibration, "score-envelope") &&
      (!identical(method, "asymptotic") || !is.null(calibration) ||
       !band %in% c("pointwise", "simultaneous", "bonferroni", "all")))
    stop("CDF score-envelope requires asymptotic empirical bands without bootstrap calibration", call. = FALSE)
  if (identical(construction, "legacy")) {
    if (!identical(method, "bootstrap"))
      stop("legacy distribution bias correction requires errors='bootstrap'", call. = FALSE)
    return(NULL)
  }
  nearest <- !identical(bws[["type", exact = TRUE]], "fixed")
  if (nearest && identical(calibration, "pairs-percentile") &&
      identical(construction, "joint-process") && identical(control.calibration, "default") &&
      identical(bootstrap, "inid") && identical(method, "bootstrap") && band != "pmzsd")
    return(.np_udist_nn_percentile_prepare(bws, x))
  if (nearest && !identical(construction, "joint-process"))
    stop("explicit cdf construction for nearest-neighbor bandwidths remains unqualified", call. = FALSE)
  if (nearest && identical(method, "bootstrap") && !bootstrap %in% c("inid", "fixed", "geom"))
    stop("selected nearest-neighbor CDF bootstrap law remains unqualified", call. = FALSE)
  if (identical(method, "bootstrap") &&
      !bootstrap %in% if (construction == "joint-process") c("inid", "fixed", "geom") else "inid")
    stop("selected bootstrap law is not qualified for this distribution construction", call. = FALSE)
  if (!band %in% c("pmzsd", "pointwise", "simultaneous", "bonferroni", "all"))
    stop("unsupported bias-corrected distribution band", call. = FALSE)
  if (identical(calibration, "smoothed-percentile") &&
      (ncol(x) != 1L || !is.numeric(x[[1L]]) || !identical(bws$type, "fixed")))
    stop("CDF smoothed-percentile requires a fixed univariate numeric fit", call.=FALSE)
  fixed.pairs <- !nearest && identical(method, "bootstrap") && identical(bootstrap, "inid") &&
    band != "pmzsd" && (is.null(calibration) || calibration %in% c("absolute", "pairs-percentile"))
  allow.compact <- identical(construction, "joint-process") && identical(control.calibration, "default") &&
    ((identical(method, "asymptotic") && is.null(calibration)) || fixed.pairs)
  if (identical(bws[["ckertype", exact = TRUE]], "beta") && identical(band, "pmzsd"))
    stop("beta corrected CDF normal-SD intervals are unqualified; request a score-protected pointwise, simultaneous or Bonferroni band", call. = FALSE)
  halfline <- identical(control.calibration, "boundary-rank")
  if (halfline && (!identical(method, "asymptotic") || !is.null(calibration) ||
      identical(band, "pmzsd")))
    stop("boundary-rank requires Gaussian asymptotic pointwise, simultaneous or Bonferroni intervals", call. = FALSE)
  state <- .np_udist_bc_prepare(bws, x, allow.compact = allow.compact, halfline = halfline)
  if (identical(construction, "joint-process") &&
      (!state$q %in% 0:2 || !state$s %in% 0:2))
    stop("joint CDF process currently admits at most two numeric and two ordered variables; use an explicit qualified construction", call. = FALSE)
  if (!is.null(calibration) && calibration != "absolute" &&
      !identical(state$type, "fixed") && state$q > 0L)
    stop("asymmetric numeric nearest-neighbor CDF calibration remains unqualified", call. = FALSE)
  if (identical(control.calibration, "score-envelope")) {
    if (!identical(state$type, "fixed") || !state$q %in% 1:2 || state$s != 0L)
      stop("CDF score-envelope requires fixed numeric Gaussian2 geometry with one or two variables", call. = FALSE)
    calibration <- "score-envelope"
  }
  if (!is.null(calibration)) state$plot.calibration <- calibration
  if (!identical(requested, calibration)) state$plot.calibration.requested <- requested
  if (omitted && identical(construction, "joint-process") &&
      identical(method, "bootstrap") && bootstrap %in% c("fixed", "geom") &&
      (is.null(blocklen) || isTRUE(block.automatic)) &&
      band %in% c("all", "simultaneous", "bonferroni") &&
      identical(state$type, "fixed") && state$q == 1L && state$s == 0L &&
      identical(state$metadata$kernel, "gaussian2"))
    state$folded.lag <- TRUE
  state$plot.construction <- construction
  state$plot.law <- if (identical(method, "asymptotic")) "gaussian" else bootstrap
  if (state$plot.law %in% c("fixed", "geom")) {
    state$plot.block.selection <- .np_udist_bc_block_request(x, state$plot.law, blocklen)
    if (isTRUE(block.automatic) && !is.null(blocklen)) {
      state$plot.block.selection$automatic <- TRUE
      state$plot.block.selection$source <- "b.star(xdat, round=TRUE)[1,1]"
      state$plot.block.selection$owner <- "shared plot normalization"
    }
  }
  if (identical(calibration, "smoothed-percentile") &&
      state$plot.law != "inid" && state$plot.block.selection$length != 1L)
    stop("CDF smoothed-percentile admits fixed/geom only with blocklen=1", call.=FALSE)
  state
}

.np_udist_plot_errors <- function(state, grid, alpha, B, band) {
  names(grid) <- names(state$x)
  provider.band <- if (band == "pmzsd") "pointwise" else band
  infer <- if (identical(state$plot.construction, "joint-process"))
    .np_udist_joint_inference else .np_udist_bc_inference
  inference <- .np_plot_corrected_activity_run("Constructing bias-corrected distribution intervals",
    if (identical(state[["plot.construction"]], "corrected-donor"))
      .np_marginal_draw_inference(state, grid, alpha, B, provider.band, density=FALSE)
    else if (isTRUE(state[["bounded.nn",exact=TRUE]]) || !is.null(state[["kernel.order",exact=TRUE]]) ||
             (isTRUE(state[["nn.percentile",exact=TRUE]]) && identical(state$plot.law,"inid") &&
              identical(state$plot.calibration,"asymmetric-sd")))
      .np_udist_nn_empirical_envelope(state,grid,alpha,B,
        if (band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["block.point",exact=TRUE]]))
      .np_marginal_block_point(state,grid,alpha,B)
    else if (isTRUE(state[["block.reference",exact=TRUE]]))
      .np_udist_block_reference(state,grid,alpha,B,
          if (band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["dimension.nn",exact=TRUE]]))
      .np_udist_dimension_nn_inference(state,grid,alpha,B,
        if (band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["joint.nn.cdf",exact=TRUE]]))
      .np_udist_joint_nn_inference(state,grid,alpha,B,
        if (band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["orthant", exact = TRUE]]))
      .np_udist_orthant_inference(state,grid,alpha,B,
        if (band == "all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["finite.polynomial", exact = TRUE]]))
      .np_udist_finite_inference(state, grid, alpha, B,
        if (band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band,
        normal = band == "pmzsd")
    else if (isTRUE(state[["categorical.extrapolation", exact = TRUE]]))
      .np_categorical_plot_inference(state, grid, alpha, B,
        if (band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band,
        normal = band == "pmzsd")
    else if (isTRUE(state[["nn.symmetric",exact=TRUE]]))
      .np_udist_nn_symmetric(state,grid,alpha,B,
        if (provider.band=="all") c("pointwise","simultaneous","bonferroni") else provider.band,
        normal=band=="pmzsd")
    else if (isTRUE(state[["nn.sd",exact=TRUE]]))
      .np_udist_nn_sd(state,grid,alpha,B,
        if (provider.band=="all") c("pointwise","simultaneous","bonferroni") else provider.band,
        normal=band=="pmzsd")
    else if (isTRUE(state[["nn.percentile", exact = TRUE]]))
      .np_udist_nn_percentile(state, grid, alpha, B,
        if (provider.band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band)
    else if (identical(state[["plot.calibration", exact=TRUE]], "smoothed-percentile"))
      .np_udist_smoothed_plot(state, grid, alpha, B,
        if(provider.band=="all") c("pointwise","simultaneous","bonferroni") else provider.band) else
    do.call(infer, c(list(state = state, grid = grid, law = state$plot.law,
      alpha = alpha, B = B,
      bands = if (provider.band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band),
      if (identical(state$plot.construction, "joint-process"))
        list(selection = state$plot.block.selection,
             calibration = state[["plot.calibration", exact = TRUE]]) else list())))
  if (!is.null(state[["plot.calibration.requested", exact = TRUE]]))
    inference$settings$calibration.requested <- state$plot.calibration.requested
  inference$bands <- inference$intervals
  if (band == "pmzsd") inference <- .np_plot_bias_normal(inference, alpha)
  if (band != "pmzsd" && !(identical(state[["plot.construction"]],"corrected-donor") && identical(state[["plot.calibration"]],"sd")) && !identical(state[["plot.calibration", exact=TRUE]], "smoothed-percentile")) .np_band_resolution_warn(inference$resolution)
  all <- lapply(inference$bands, function(z)
    cbind(inference$center - z[, 1L, 1L], z[, 2L, 1L] - inference$center))
  width <- all[[if (band == "all") "pointwise" else band]]
  list(err = cbind(width, inference$center),
       all.err = if (band == "all") all else NULL,
       center = inference$center, inference = inference, bxp = list())
}
