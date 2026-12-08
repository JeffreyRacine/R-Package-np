# Family-specific controls; regression iterations and pilot controls do not apply.
np_udens_bias_control <- function(construction = c("joint-scale", "positive-covariance", "legacy", "nearest-pairs", "categorical-extrapolation", "bounded-polynomial", "pilot-range", "transformed-pilot")) {
  construction <- match.arg(construction)
  version <- if (identical(construction, "positive-covariance")) 1L else 3L
  structure(list(construction = construction, calibration = "absolute", version = version),
            class = "np_udens_bias_control")
}

.np_udens_plot_prepare <- function(control, bws, x, center, method, bootstrap, band,
    calibration = NULL, blocklen = NULL, block.automatic = FALSE,
    alpha = .05, random.seed = 42L, compact.sd.explicit = FALSE) {
  if (isTRUE(calibration %in% c("donor-sd","donor-percentile","donor-smoothed-sd")))
    return(.np_marginal_draw_prepare(bws, x, method, bootstrap, calibration, blocklen,
                                     block.automatic, density=TRUE))
  if (inherits(control,"np_udens_bias_control") && identical(control[["construction",exact=TRUE]],"transformed-pilot")) {
    if (!identical(control,np_udens_bias_control("transformed-pilot"))) stop("invalid transformed-pilot control",call.=FALSE)
    return(.np_udens_log_pilot_prepare(bws,x,center,method,bootstrap,calibration,band,blocklen,block.automatic))
  }
  if (identical(control,np_udens_bias_control("pilot-range")) && isTRUE(bootstrap %in% c("fixed","geom")) &&
      identical(method,"bootstrap")) {
    return(.np_udens_time_group_prepare(bws,x,center,bootstrap,calibration,band,blocklen,block.automatic))
  }
  if (identical(control, np_udens_bias_control("pilot-range")))
    return(.np_udens_range_prepare(bws,x,center,method,bootstrap,calibration,band))
  if (identical(control, np_udens_bias_control("bounded-polynomial")))
    return(.np_udist_finite_prepare(bws,x,center,method,bootstrap,calibration,density=TRUE))
  if (identical(control, np_udens_bias_control("categorical-extrapolation")))
    return(.np_categorical_plot_prepare(bws, x, FALSE, method, bootstrap, center, calibration))
  if (identical(control, np_udens_bias_control("nearest-pairs"))) {
    if (is.data.frame(x) && (ncol(x)==2L ||
        (identical(method,"bootstrap") && identical(bootstrap,"inid") &&
         isTRUE(calibration %in% c("pairs-percentile","symmetric-sd","asymmetric-sd")) &&
         .np_udens_nn_factor_profile(bws,x,calibration))))
      return(.np_udens_joint_nn_prepare(bws,x,center,method,bootstrap,calibration,band,blocklen,block.automatic))
    if (identical(band,"pmzsd") && is.null(calibration)) calibration <- "normal-sd"
    return(.np_udens_nn_pairs_prepare(bws, x, method, bootstrap, center, calibration))
  }
  if (identical(bootstrap,"smoothed-beta-binomial")) {
    .np_udens_bb_options(list(bootstrap=bootstrap,errors=method,center=center,band=band,
      plot.errors.boot.calibration=calibration,bias.control=control,
      plot.errors.boot.blocklen=blocklen),TRUE)
    return(.np_udens_bb_prepare(bws,x,random.seed))
  }
  if (.np_udens_u5_request(bws, control, center, method, band, calibration))
    return(.np_udens_u5_prepare(bws, x, random.seed))
  if (.np_udens_uniform_normal_request(bws, control, center, method, band, calibration))
    return(.np_udens_uniform_normal_prepare(bws, x, random.seed))
  if (.np_udens_m4_request(bws, control, center, method, band, calibration))
    return(.np_udens_m4_prepare(bws, x, random.seed))
  if (.np_udens_compact_normal_q2_request(bws, control, center, method, band, calibration))
    return(.np_udens_compact_normal_q2_public_prepare(bws, x, alpha, random.seed))
  if (.np_udens_compact_q2_request(bws, control, center, method, band, calibration, compact.sd.explicit))
    return(.np_udens_compact_q2_public_prepare(bws, x, method, bootstrap, band, calibration, alpha, random.seed))
  if (.np_udens_compact_request(bws, control, center, method, calibration, compact.sd.explicit))
    return(.np_udens_compact_public_prepare(bws, x, method, bootstrap, band,
      calibration, alpha, random.seed))
  if (.np_udens_fgd_request(bws, control, center, method, calibration))
    return(.np_udens_fgd_public_prepare(bws, x, method, bootstrap, band,
      calibration, alpha, random.seed))
  if (.np_udens_beta_request(bws, control, center, method))
    return(.np_udens_beta_public_prepare(bws, x, method, bootstrap, band,
      calibration, alpha, random.seed))
  requested <- calibration
  control <- .np_plot_legacy_bias_control(calibration, control, "density", center, method)
  if (identical(calibration, "legacy")) calibration <- NULL
  calibration <- .np_plot_calibration_method(calibration, "density")
  if (!is.null(calibration) && (!identical(center, "bias-corrected") ||
      !identical(method, "bootstrap") || !bootstrap %in% c("inid", "fixed", "geom") ||
      !band %in% c("pointwise", "simultaneous", "bonferroni", "all")))
    stop("explicit density calibration requires corrected empirical bands", call. = FALSE)
  if (.np_udens_d8_default(bws, control, center, method, alpha)) {
    if (!band %in% c("pmzsd", "pointwise", "simultaneous", "bonferroni", "all"))
      stop("unsupported bias-corrected density band", call. = FALSE)
    state <- .np_udens_d8_pilot_prepare(bws, x)
    state$plot.law <- "gaussian"
    state$plot.random.seed <- random.seed
    return(state)
  }
  if (is.null(control)) {
    if (!identical(center, "bias-corrected")) return(NULL)
    control <- np_udens_bias_control()
  }
  version <- if (is.list(control)) control[["version", exact = TRUE]] else NULL
  if (!inherits(control, "np_udens_bias_control") || !is.list(control) ||
      !is.character(control[["construction", exact = TRUE]]) ||
      length(control[["construction", exact = TRUE]]) != 1L ||
      !control[["construction", exact = TRUE]] %in% c("joint-scale", "positive-covariance", "legacy") ||
      length(version) != 1L || !is.integer(version) ||
      is.na(version) || !version %in% c(1L, 2L, 3L))
    stop("bias.control must be created by np_udens_bias_control()", call. = FALSE)
  if (identical(control[["construction", exact = TRUE]], "joint-scale") && version != 3L)
    stop("joint-scale density controls require version 3", call. = FALSE)
  expected <- np_udens_bias_control(control[["construction", exact = TRUE]])
  expected$version <- version
  if (!identical(control, expected) || !is.integer(version))
    stop("bias.control must be created by np_udens_bias_control()", call. = FALSE)
  if (!identical(center, "bias-corrected") || !method %in% c("asymptotic", "bootstrap"))
    stop("density bias.control requires center='bias-corrected' and asymptotic or bootstrap errors", call. = FALSE)
  if (!is.null(calibration) && (version != 3L ||
      identical(control[["construction", exact = TRUE]], "legacy")))
    stop("explicit density calibration requires the version-3 joint-scale provider", call. = FALSE)
  if (identical(control[["construction", exact = TRUE]], "legacy")) {
    if (!identical(method, "bootstrap"))
      stop("legacy density bias correction requires errors='bootstrap'", call. = FALSE)
    .np_udens_fixed_block_check(bootstrap, blocklen, nrow(x))
    return(NULL)
  }
  if (version == 1L && !identical(method, "bootstrap"))
    stop("saved version-1 density controls require errors='bootstrap'", call. = FALSE)
  if (identical(method, "bootstrap") && !identical(bootstrap, "inid") &&
      !(version == 3L && bootstrap %in% c("fixed", "geom")))
    stop("positive-covariance density bounds require bootstrap='inid'; other laws remain unqualified", call. = FALSE)
  if (!band %in% c("pmzsd", "pointwise", "simultaneous", "bonferroni", "all"))
    stop("unsupported bias-corrected density band", call. = FALSE)
  if (version == 3L && identical(method, "bootstrap") &&
      bootstrap %in% c("fixed", "geom") && identical(band, "pmzsd"))
    stop("joint-scale block density requires pointwise, simultaneous, bonferroni or all bands", call. = FALSE)
  percentile <- identical(calibration, "smoothed-percentile")
  if (percentile && !requireNamespace("ks", quietly = TRUE))
    stop("smoothed-percentile requires the suggested package ks", call. = FALSE)
  state <- .np_udens_bc_prepare(bws, x,
    admit.effective.constant = percentile, admit.ordered.literal = percentile)
  if (percentile) state$plot.bws <- bws
  if (!is.null(calibration)) state$plot.calibration <- calibration
  if (!identical(requested, calibration)) state$plot.calibration.requested <- requested
  state$plot.control.version <- version
  state$plot.law <- if (identical(method, "asymptotic")) "gaussian" else bootstrap
  if (state$plot.law %in% c("fixed", "geom")) {
    state$plot.blocklen <- .np_udens_b2_block_length(blocklen, nrow(x))
    state$plot.block.automatic <- isTRUE(block.automatic)
  }
  state
}

.np_udens_plot_errors <- function(state, grid, alpha, B, band, design = NULL) {
  names(grid) <- names(state$x)
  if (isTRUE(state[["nn.density", exact = TRUE]]) && !isTRUE(state[["joint.nn.density",exact=TRUE]]))
    return(.np_plot_corrected_activity_run("Constructing nearest-neighbour density bands",
      .np_udens_nn_pairs_public(state, grid, alpha, B, band)))
  if (.np_udens_bb_active(state))
    return(.np_udens_bb_public(state,grid,alpha,B,band))
  if (.np_udens_q6_q2_active(state))
    return(.np_udens_q6_q2_public(state, grid, alpha, B, band))
  if (.np_udens_u5_active(state))
    return(.np_udens_u5_public(state, grid, alpha, band, B))
  if (.np_udens_q6_asymmetric_active(state))
    return(.np_udens_q6_asymmetric_public(state,grid,alpha,B,band,design))
  if (.np_udens_q6_active(state))
    return(.np_udens_q6_public_errors(state, grid, alpha, B, band))
  if (.np_udens_uniform_normal_active(state))
    return(.np_udens_uniform_normal_public(state, grid, alpha, band, B))
  if (.np_udens_m4_active(state))
    return(.np_udens_m4_public_errors(state, grid, alpha, B, band))
  if (.np_udens_compact_active(state))
    return(.np_udens_compact_public_errors(state, grid, alpha, B, band))
  if (.np_udens_fgd_active(state))
    return(.np_udens_fgd_public_errors(state, grid, alpha, B, band))
  if (.np_udens_beta_active(state))
    return(.np_udens_beta_public_errors(state, grid, alpha, B, band))
  provider.band <- if (band == "pmzsd") "pointwise" else band
  inference <- .np_plot_corrected_activity_run("Constructing bias-corrected density intervals",
    if (identical(state[["plot.construction"]], "corrected-donor"))
      .np_marginal_draw_inference(state, grid, alpha, B, provider.band, density=TRUE)
    else if (isTRUE(state[["block.point",exact=TRUE]]))
      .np_marginal_block_point(state,grid,alpha,B,density=TRUE)
    else if (isTRUE(state[["time.group.density",exact=TRUE]]))
      .np_udist_block_reference(state,grid,alpha,B,
        if(band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["joint.nn.density",exact=TRUE]]))
      .np_udens_joint_nn_inference(state,grid,alpha,B,
        if(band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["transformed.pilot", exact=TRUE]]))
      .np_udens_log_inference(state,grid,alpha,B,
        if (band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["profile.density",exact=TRUE]]))
      .np_udens_profile_inference(state,grid,alpha,B,
        if(band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["higher.density", exact = TRUE]]))
      .np_udens_range_inference(state,grid,alpha,B,
        if (band=="all") c("pointwise","simultaneous","bonferroni") else provider.band)
    else if (isTRUE(state[["finite.polynomial", exact = TRUE]]))
      .np_udist_finite_inference(state,grid,alpha,B,
        if (band == "all") c("pointwise","simultaneous","bonferroni") else provider.band,
        normal = band == "pmzsd")
    else if (isTRUE(state[["categorical.extrapolation", exact = TRUE]]))
      .np_categorical_plot_inference(state, grid, alpha, B,
        if (band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band,
        normal = band == "pmzsd")
    else if (.np_udens_d8_active(state))
      .np_udens_d8_pilot_seeded(state, grid, alpha, B,
        pointwise.only = provider.band == "pointwise",
        random.seed = state$plot.random.seed)
    else if (identical(state[["plot.calibration", exact = TRUE]], "smoothed-percentile"))
      .np_udens_calibrated_plot(state, grid, alpha, B,
        bands = if (provider.band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band,
        design = design)
    else if (identical(state$plot.control.version, 3L))
      .np_udens_scale_inference(state, grid, law = state$plot.law,
        alpha = alpha, B = B,
        bands = if (provider.band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band,
        calibration = state[["plot.calibration", exact = TRUE]],
        blocklen = state[["plot.blocklen", exact = TRUE]])
    else if (identical(state$plot.control.version, 2L))
      .np_udens_reference_inference(state, grid, law = state$plot.law,
        alpha = alpha, B = B,
        bands = if (provider.band == "all") c("pointwise", "simultaneous", "bonferroni") else provider.band)
    else .np_udens_b4_inference(state, grid, law = "inid", alpha = alpha, B = B))
  if (.np_udens_d8_active(state))
    inference$settings$calibration.status <- "default D8 positive-pilot density plot inference"
  if (state$plot.law %in% c("fixed", "geom")) {
    inference$settings$block.selection$automatic <- state$plot.block.automatic
    inference$settings$block.selection$source <- if (state$plot.block.automatic)
      "b.star(xdat, round=TRUE)[1,1]" else "explicit override"
  }
  inference$settings$primary <- if (is.null(state[["plot.calibration", exact = TRUE]]))
    "absolute" else state[["plot.calibration", exact = TRUE]]
  if (identical(inference$settings$primary, "absolute"))
    inference$bands <- inference$absolute.intervals
  if (!is.null(state[["plot.calibration.requested", exact = TRUE]]))
    inference$settings$calibration.requested <- state[["plot.calibration.requested", exact = TRUE]]
  if (band == "pmzsd") inference <- .np_plot_bias_normal(inference, alpha)
  if (band != "pmzsd" && !(identical(state[["plot.construction"]],"corrected-donor") && isTRUE(state[["plot.calibration"]] %in% c("sd","smoothed-sd")))) .np_band_resolution_warn(inference$resolution)
  all <- lapply(inference$bands, function(z)
    cbind(inference$center - z[, 1L, 1L], z[, 2L, 1L] - inference$center))
  width <- all[[if (band == "all") "pointwise" else band]]
  list(boot.err = cbind(width, inference$center),
       boot.all.err = if (band == "all") all else NULL,
       inference = inference, bxp = list())
}

# Density-specific payload: the Gaussian provider has already calibrated its
# complete corrected process. Do not pass it through legacy SE calibration.
.np_udens_plot_payload <- function(raw) {
  list(err = raw$boot.err, all.err = raw$boot.all.err,
       center = raw$inference$center, bxp = raw$bxp)
}
