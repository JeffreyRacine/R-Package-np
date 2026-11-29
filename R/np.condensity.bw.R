npcdensbw <-
  function(...){
    mc <- match.call(expand.dots = FALSE)
    npRejectRenamedScaleFactorSearchArgs(names(mc$...), where = "npcdensbw")
    .np_validate_public_dots(mc[["..."]], "npcdensbw")
    target <- .np_bw_dispatch_target(dots = mc$...,
                                     data_arg_names = c("xdat", "ydat"),
                                     eval_env = parent.frame(),
                                     promise.frame = environment())
    UseMethod("npcdensbw", target)
  }

npcdensbw.formula <-
  function(formula, data, subset, na.action, call, ...){
    mf <- match.call(expand.dots = FALSE)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(mf), nomatch = 0)
    mf <- mf[c(1,m)]

    formula.call <- .np_bw_formula_from_call(call_obj = call, eval_env = parent.frame())
    if (!is.null(formula.call))
      mf[[2]] <- formula.call


    mf[[1]] <- as.name("model.frame")
    formula.obj <- .np_bw_resolve_formula(formula_obj = formula,
                                        formula_call = formula.call,
                                        eval_env = parent.frame())

    variableNames <- if(m[2] > 0) explodeFormula(formula.obj, data = data) else explodeFormula(formula.obj)

    ## make formula evaluable, then eval
    formula.labels <- attr(variableNames, "formula.labels")
    if (is.null(formula.labels))
      formula.labels <- lapply(variableNames, .np_formula_quote_if_needed)
    varsPlus <- lapply(formula.labels, paste, collapse=" + ")
    mf[["formula"]] <- as.formula(paste(" ~ ", varsPlus[[1]]," + ",
                                        varsPlus[[2]]),
                                  env = environment(formula))
    mf[["formula"]] <- terms(mf[["formula"]])
    mf.args <- .np_formula_frame_promises(as.list(mf[-1L]), environment())
    capture <- new.env(parent = emptyenv())
    mf.args$.np.capture <- capture
    mf <- do.call(.np_formula_model_frame, mf.args, envir = parent.frame())

    ydat <- mf[, variableNames[[1]], drop = FALSE]
    xdat <- mf[, variableNames[[2]], drop = FALSE]

    dots <- list(...)
    .np_formula_frame_store(dots[[".np.formula.state", exact = TRUE]], mf)
    dots$.np.formula.state <- NULL
    .npRmpi.bw.metadata <- .npRmpi_bw_formula_plan(
      "npcdensbw", match.call(expand.dots = FALSE), parent.frame(),
      formula, mf, capture$na.action)
    .npRmpi.bw.metadata$variableNames <- variableNames
    tbw <- do.call(npcdensbw, c(list(xdat = xdat, ydat = ydat), .np_formula_options(dots, "npcdensbw.formula")))
    .npRmpi_bw_formula_finish(tbw, .npRmpi.bw.metadata)
  }

.npcdensbw_assert_bounded_cvls_supported <- function(bws,
                                                     where = "npcdensbw()") {
  method <- if (!is.null(bws$method) && length(bws$method)) {
    as.character(bws$method[1L])
  } else {
    NA_character_
  }

  cykerlb <- if (is.null(bws$cykerlb)) numeric(0L) else bws$cykerlb[bws$iycon]
  cykerub <- if (is.null(bws$cykerub)) numeric(0L) else bws$cykerub[bws$iycon]
  bounded.y <- length(cykerlb) > 0L && any(is.finite(cykerlb) | is.finite(cykerub))

  if (!bounded.y)
    return(invisible(TRUE))

  if (is.na(method)) {
    stop(sprintf(
      "%s bounded response bandwidth objects must carry explicit bandwidth-selection method metadata",
      where
    ), call. = FALSE)
  }

  if (!identical(method, "cv.ls"))
    return(invisible(TRUE))

  if (bws$yncon < 1L || bws$yncon > 2L) {
    stop(
      sprintf(
        "%s bounded response cv.ls currently supports up to two continuous response variables with optional ordered/unordered discrete response components",
        where
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.np_conditional_gnn_fit_tree_eligible <- function(bws) {
  identical(bws[["type", exact = TRUE]], "generalized_nn") &&
    identical(npTreeMode(), "on") &&
    npTreeAutoKernelEligible(bws = bws) &&
    identical(as.integer(bws[["cxkerorder", exact = TRUE]]), 2L) &&
    identical(as.integer(bws[["cykerorder", exact = TRUE]]), 2L) &&
    identical(bws[["cxkerbound", exact = TRUE]], "none") &&
    identical(bws[["cykerbound", exact = TRUE]], "none")
}

.np_conditional_gnn_lc_fit_tree_eligible <- function(bws) {
  identical(bws[["regtype.engine", exact = TRUE]], "lc") &&
    .np_conditional_gnn_fit_tree_eligible(bws)
}

.np_conditional_gnn_lp_fit_tree_eligible <- function(bws) {
  identical(bws[["regtype.engine", exact = TRUE]], "lp") &&
    bws[["xncon", exact = TRUE]] > 0L &&
    .np_conditional_gnn_fit_tree_eligible(bws)
}

.npcdensbw_tree_code <- function(bws, ncon, ncat, fit.context = FALSE) {
  code <- npDoTreeOrCategoricalCompress(ncon = ncon, ncat = ncat, bws = bws)

  if (!identical(code, DO_TREE_YES))
    return(code)

  method <- if (!is.null(bws$method) && length(bws$method)) {
    as.character(bws$method[1L])
  } else {
    "cv.ml"
  }
  bwtype <- if (!is.null(bws$type) && length(bws$type)) {
    as.character(bws$type[1L])
  } else {
    "fixed"
  }

  if (ncon > 0L &&
      identical(method, "cv.ls") &&
      identical(bwtype, "generalized_nn")) {
    ## Same whole-support GNN criterion; canonical X trees remain available.
    if (!isTRUE(fit.context) && bws$yncon == 1L &&
        bws$ynuno + bws$ynord == 0L &&
        identical(bws$cykertype, "gaussian") && bws$cykerorder == 2L &&
        ((bws$cxkertype %in% c("gaussian", "epanechnikov") &&
          bws$cxkerorder %in% c(2L, 4L, 6L, 8L)) ||
         (identical(bws$cxkertype, "uniform") && bws$cxkerorder == 2L)) &&
        identical(bws$cxkerbound, "none") && identical(bws$cykerbound, "none"))
      return(code)
    ## The compact-X prefix owner uses the canonical solve at every degree.
    ## Fit routing and AUTO kernel eligibility retain their existing policy.
    if (!isTRUE(fit.context) &&
        bws$xncon == 1L && bws$yncon == 1L &&
        bws$xnuno + bws$xnord + bws$ynuno + bws$ynord == 0L &&
        ((identical(bws$cxkertype, "epanechnikov") &&
          bws$cxkerorder %in% c(2L, 4L, 6L, 8L)) ||
         (identical(bws$cxkertype, "uniform") && bws$cxkerorder == 2L)) &&
        ((bws$cykertype %in% c("gaussian", "epanechnikov") &&
          bws$cykerorder %in% c(2L, 4L, 6L, 8L)) ||
         (identical(bws$cykertype, "uniform") && bws$cykerorder == 2L)) &&
        identical(bws$cxkerbound, "none") &&
        identical(bws$cykerbound, "none"))
      return(code)
    if (isTRUE(fit.context) &&
        (.np_conditional_gnn_lc_fit_tree_eligible(bws) ||
         .np_conditional_gnn_lp_fit_tree_eligible(bws)))
      return(code)
    return(DO_TREE_NO)
  }

  code
}

.npcdensbw_validate_scale_factor_lower_bound <- function(value,
                                                         argname = "scale.factor.search.lower") {
  if (length(value) != 1L || !is.numeric(value) || is.na(value) ||
      !is.finite(value) || value < 0) {
    stop(sprintf("%s must be a single nonnegative finite numeric value", argname),
         call. = FALSE)
  }

  as.double(value)
}

.npcdensbw_resolve_scale_factor_lower_bound <- function(value,
                                                        fallback = 0.1,
                                                        argname = "scale.factor.search.lower") {
  if (is.null(value))
    return(as.double(fallback))

  .npcdensbw_validate_scale_factor_lower_bound(value, argname = argname)
}

.npcdensbw_validate_cvls_quadrature_extend_factor <- function(value,
                                                              argname = "cvls.quadrature.extend.factor") {
  if (length(value) != 1L || !is.numeric(value) || is.na(value) ||
      !is.finite(value) || value <= 0) {
    stop(sprintf("%s must be a single positive finite numeric value", argname),
         call. = FALSE)
  }

  as.double(value)
}

.npcdensbw_resolve_cvls_quadrature_extend_factor <- function(value,
                                                             fallback = 1,
                                                             argname = "cvls.quadrature.extend.factor") {
  if (is.null(value))
    return(as.double(fallback))

  .npcdensbw_validate_cvls_quadrature_extend_factor(value, argname = argname)
}

.npcdensbw_validate_cvls_quadrature_points <- function(value,
                                                       argname = "cvls.quadrature.points") {
  if (length(value) != 2L || !is.numeric(value) || anyNA(value) ||
      any(!is.finite(value)) || any(value < 2) ||
      any(abs(value - round(value)) > sqrt(.Machine$double.eps))) {
    stop(sprintf("%s must be a two-element finite integer vector with entries at least 2", argname),
         call. = FALSE)
  }

  as.integer(round(value))
}

.npcdensbw_resolve_cvls_quadrature_points <- function(value,
                                                      fallback = c(100L, 50L),
                                                      argname = "cvls.quadrature.points") {
  if (is.null(value))
    return(as.integer(fallback))

  .npcdensbw_validate_cvls_quadrature_points(value, argname = argname)
}

.npcdensbw_validate_cvls_quadrature_ratios <- function(value,
                                                       argname = "cvls.quadrature.ratios") {
  if (length(value) != 3L || !is.numeric(value) || anyNA(value) ||
      any(!is.finite(value)) || any(value < 0) ||
      !isTRUE(all.equal(sum(value), 1, tolerance = 1e-8))) {
    stop(sprintf("%s must be a three-element non-negative numeric vector summing to one",
                 argname),
         call. = FALSE)
  }

  as.double(value)
}

.npcdensbw_resolve_cvls_quadrature_ratios <- function(value,
                                                      fallback = c(0.20, 0.55, 0.25),
                                                      argname = "cvls.quadrature.ratios") {
  if (is.null(value))
    return(as.double(fallback))

  .npcdensbw_validate_cvls_quadrature_ratios(value, argname = argname)
}

.npcdensbw_resolve_cvls_quadrature_grid <- function(value,
                                                    fallback = "hybrid",
                                                    argname = "cvls.quadrature.grid") {
  if (is.null(value))
    value <- fallback

  if (length(value) != 1L || is.na(value))
    stop(sprintf("%s must be one of 'hybrid', 'uniform', or 'sample'", argname),
         call. = FALSE)

  value <- as.character(value)
  if (!value %in% c("hybrid", "uniform", "sample"))
    stop(sprintf("%s must be one of 'hybrid', 'uniform', or 'sample'", argname),
         call. = FALSE)

  value
}

.npcdensbw_cvls_quadrature_grid_fallback <- function(yncon) {
  if (as.integer(yncon) >= 2L) "uniform" else "hybrid"
}

.npcdensbw_validate_cvls_quadrature_grid_dimension <- function(value,
                                                               yncon,
                                                               argname = "cvls.quadrature.grid") {
  if (as.integer(yncon) >= 2L && !identical(value, "uniform")) {
    stop(sprintf("%s = '%s' is currently supported only for scalar continuous responses",
                 argname, value),
         call. = FALSE)
  }

  value
}

.npcdensbw_cvls_quadrature_grid_code <- function(value) {
  switch(.npcdensbw_resolve_cvls_quadrature_grid(value),
         uniform = 0L,
         hybrid = 1L,
         sample = 2L)
}


.npcdensbw_effective_cvls_quadrature_points <- function(points, yncon) {
  points <- .npcdensbw_resolve_cvls_quadrature_points(points)
  if (as.integer(yncon) >= 2L) points[[2L]] else points[[1L]]
}

.npcdensbw_apply_continuous_search_floor <- function(tbw,
                                                     xdat,
                                                     ydat,
                                                     scale.factor.search.lower) {
  tbw <- npSetScaleFactorSearchLower(tbw, scale.factor.search.lower)

  if (!isTRUE(tbw$bandwidth.compute) || !identical(tbw$type, "fixed") || tbw$ncon < 1L)
    return(tbw)

  if (isTRUE(tbw$scaling)) {
    floor.values <- rep(as.double(scale.factor.search.lower), tbw$ncon)
  } else {
    xcon <- xdat[, tbw$ixcon, drop = FALSE]
    ycon <- ydat[, tbw$iycon, drop = FALSE]
    mysd <- EssDee(data.frame(xcon, ycon))
    nconfac <- nrow(xdat)^(-1.0 / (2.0 * tbw$cxkerorder + tbw$ncon))
    floor.values <- as.double(scale.factor.search.lower) * mysd * nconfac
  }

  if (tbw$xncon > 0L) {
    tbw$xbw[tbw$ixcon] <- pmax(tbw$xbw[tbw$ixcon], floor.values[seq_len(tbw$xncon)])
  }
  if (tbw$yncon > 0L) {
    idx <- tbw$xncon + seq_len(tbw$yncon)
    tbw$ybw[tbw$iycon] <- pmax(tbw$ybw[tbw$iycon], floor.values[idx])
  }

  tbw
}

npcdensbw.conbandwidth <-
  function(xdat = stop("data 'xdat' missing"),
           ydat = stop("data 'ydat' missing"),
           bws,
           bandwidth.compute = TRUE,
           cfac.dir = 2.5*(3.0-sqrt(5)),
           scale.factor.init = 0.5,
           dfac.dir = 0.25*(3.0-sqrt(5)),
           dfac.init = 0.375,
           dfc.dir = 3,
           ftol = 1.490116e-07,
           scale.factor.init.upper = 2.0,
           hbd.dir = 1,
           hbd.init = 0.9,
           initc.dir = 1.0,
           initd.dir = 1.0,
           invalid.penalty = c("baseline","dbmax"),
           itmax = 10000,
           lbc.dir = 0.5,
           scale.factor.init.lower = 0.1,
           lbd.dir = 0.1,
           lbd.init = 0.1,
           memfac = 500.0,
           nmulti,
           penalty.multiplier = 10,
           nomad.remin = FALSE,
           powell.remin = TRUE,
           bwsolver = c("powell", "mads", "mads+powell"),
           scale.init.categorical.sample = FALSE,
           scale.factor.search.lower = NULL,
           cvls.quadrature.grid = NULL,
           cvls.quadrature.extend.factor = NULL,
           cvls.quadrature.points = NULL,
           cvls.quadrature.ratios = NULL,
           small = 1.490116e-05,
           tol = 1.490116e-04,
           transform.bounds = FALSE,
           ...,
           nomad.opts = list()){
  .np_reject_native_frame_args(substitute(list(...))[-1L])

  .np_reject_native_data(substitute(list(...))[-1L])

    .np_density_bw_progress(bandwidth.compute, bwsolver, FALSE, {
    nomad.opts <- .np_nomad_normalize_user_opts(nomad.opts, "npcdensbw")
    dot.args <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    if (length(nomad.opts))
      dot.args$nomad.opts <- nomad.opts
    elapsed.start <- proc.time()[3]
    ydat = toFrame(ydat)
    xdat = toFrame(xdat)
    bws.reg.spec <- npConditionalRegEngineSpec(
      bws,
      where = "npcdensbw"
    )

    mc.expanded <- match.call(expand.dots = TRUE)
    if ("cvls.i1.rescue" %in% names(mc.expanded))
      stop("cvls.i1.rescue has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive.tol" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive.tol has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive.grid.hy.ratio" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive.grid.hy.ratio has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive.floor.tol" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive.floor.tol has been removed; use cvls.quadrature.grid",
           call. = FALSE)

    if (missing(nmulti)){
      nmulti <- npDefaultNmulti(dim(ydat)[2]+dim(xdat)[2])
    }
    bandwidth.compute <- npValidateScalarLogical(bandwidth.compute, "bandwidth.compute")
    bwsolver <- npValidateBwsolver(bwsolver)
    nomad.remin <- npValidateScalarLogical(nomad.remin, "nomad.remin")
    remin <- npValidateScalarLogical(powell.remin, "powell.remin")
    scale.init.categorical.sample <-
      npValidateScalarLogical(scale.init.categorical.sample, "scale.init.categorical.sample")
    scale.factor.search.lower <- .npcdensbw_resolve_scale_factor_lower_bound(
      if (is.null(scale.factor.search.lower)) npGetScaleFactorSearchLower(bws) else scale.factor.search.lower,
      fallback = 0.1,
      argname = "scale.factor.search.lower"
    )
    cvls.quadrature.grid <- .npcdensbw_resolve_cvls_quadrature_grid(
      if (is.null(cvls.quadrature.grid)) bws$cvls.quadrature.grid else cvls.quadrature.grid,
      fallback = .npcdensbw_cvls_quadrature_grid_fallback(bws$yncon),
      argname = "cvls.quadrature.grid"
    )
    cvls.quadrature.grid <- .npcdensbw_validate_cvls_quadrature_grid_dimension(
      cvls.quadrature.grid,
      bws$yncon,
      argname = "cvls.quadrature.grid"
    )
    cvls.quadrature.extend.factor <- .npcdensbw_resolve_cvls_quadrature_extend_factor(
      if (is.null(cvls.quadrature.extend.factor)) bws$cvls.quadrature.extend.factor else cvls.quadrature.extend.factor,
      fallback = 1,
      argname = "cvls.quadrature.extend.factor"
    )
    cvls.quadrature.points <- .npcdensbw_resolve_cvls_quadrature_points(
      if (is.null(cvls.quadrature.points)) bws$cvls.quadrature.points else cvls.quadrature.points,
      fallback = c(100L, 50L),
      argname = "cvls.quadrature.points"
    )
    cvls.quadrature.ratios <- .npcdensbw_resolve_cvls_quadrature_ratios(
      if (is.null(cvls.quadrature.ratios)) bws$cvls.quadrature.ratios else cvls.quadrature.ratios,
      fallback = c(0.20, 0.55, 0.25),
      argname = "cvls.quadrature.ratios"
    )
    transform.bounds <- npValidateScalarLogical(transform.bounds, "transform.bounds")
    bws <- npSetScaleFactorSearchLower(bws, scale.factor.search.lower)
    bws$cvls.quadrature.grid <- cvls.quadrature.grid
    bws$cvls.quadrature.extend.factor <- cvls.quadrature.extend.factor
    bws$cvls.quadrature.points <- cvls.quadrature.points
    bws$cvls.quadrature.ratios <- cvls.quadrature.ratios
    itmax <- npValidatePositiveInteger(itmax, "itmax")
    ftol <- npValidatePositiveFiniteNumeric(ftol, "ftol")
    tol <- npValidatePositiveFiniteNumeric(tol, "tol")
    small <- npValidatePositiveFiniteNumeric(small, "small")
    memfac <- npValidatePositiveFiniteNumeric(memfac, "memfac")
    penalty.multiplier <- npValidatePositiveFiniteNumeric(penalty.multiplier, "penalty.multiplier")
    nmulti <- npValidateNmulti(nmulti)
    .np_progress_bandwidth_set_total(nmulti)
    if (length(bws$ybw) != dim(ydat)[2])
      stop(paste("length of bandwidth vector does not match number of columns of", "'ydat'"))

    if (length(bws$xbw) != dim(xdat)[2])
      stop(paste("length of bandwidth vector does not match number of columns of", "'xdat'"))

    if (dim(ydat)[1] != dim(xdat)[1])
      stop(paste("number of rows of", "'ydat'", "does not match", "'xdat'"))

    .np_beta_cvls_search_admission(
      bws, ydat, scale.factor.search.lower, automatic = bandwidth.compute,
      conditional = TRUE, companion = xdat, where = "npcdensbw"
    )

    if ((any(bws$iycon) &&
         !all(vapply(as.data.frame(ydat[, bws$iycon]), inherits, logical(1), c("integer", "numeric")))) ||
        (any(bws$iyord) &&
         !all(vapply(as.data.frame(ydat[, bws$iyord]), inherits, logical(1), "ordered"))) ||
        (any(bws$iyuno) &&
         !all(vapply(as.data.frame(ydat[, bws$iyuno]), inherits, logical(1), "factor"))))
      stop(paste("supplied bandwidths do not match", "'ydat'", "in type"))

    if ((any(bws$ixcon) &&
         !all(vapply(as.data.frame(xdat[, bws$ixcon]), inherits, logical(1), c("integer", "numeric")))) ||
        (any(bws$ixord) &&
         !all(vapply(as.data.frame(xdat[, bws$ixord]), inherits, logical(1), "ordered"))) ||
        (any(bws$ixuno) &&
         !all(vapply(as.data.frame(xdat[, bws$ixuno]), inherits, logical(1), "factor"))))
      stop(paste("supplied bandwidths do not match", "'xdat'", "in type"))

    ## catch and destroy NA's
    goodrows <- seq_len(nrow(xdat))
    rows.omit <- unclass(na.action(na.omit(data.frame(xdat,ydat))))
    goodrows[rows.omit] <- 0

    if (all(goodrows==0))
      stop("Data has no rows without NAs")

    npValidateConditionalExtendedNn(bws, where = "npcdensbw",
                                    nobs = sum(goodrows != 0L))

    if (bandwidth.compute && npBwsolverUsesMads(bwsolver)) {
      bws.regtype <- if (is.null(bws$regtype)) "lc" else bws$regtype
      bws.pregtype <- if (is.null(bws$pregtype)) "Local-Constant" else bws$pregtype
      bws.basis <- if (is.null(bws$basis)) "glp" else bws$basis
      bws.degree <- if (is.null(bws$degree)) NULL else bws$degree
      bws.bernstein <- isTRUE(bws$bernstein.basis)
      bws.regtype.engine <- bws.reg.spec$reg.engine
      bws.basis.engine <- bws.reg.spec$basis.engine
      bws.degree.engine <- bws.reg.spec$degree.engine
      bws.bernstein.engine <- bws.reg.spec$bernstein.engine

      out <- .npcdensbw_run_fixed_degree_mads(
        xdat = xdat[goodrows, , drop = FALSE],
        ydat = ydat[goodrows, , drop = FALSE],
        bws = c(bws$ybw, bws$xbw),
        reg.args = list(
          bwmethod = bws$method,
          bwscaling = bws$scaling,
          bwtype = bws$type,
          cxkertype = bws$cxkertype,
          cxkerorder = bws$cxkerorder,
          cxkerbound = bws$cxkerbound,
          cxkerlb = bws$cxkerlb,
          cxkerub = bws$cxkerub,
          cykertype = bws$cykertype,
          cykerorder = bws$cykerorder,
          cykerbound = bws$cykerbound,
          cykerlb = bws$cykerlb,
          cykerub = bws$cykerub,
          uxkertype = bws$uxkertype,
          oxkertype = bws$oxkertype,
          uykertype = bws$uykertype,
          oykertype = bws$oykertype,
          regtype = bws.regtype,
          pregtype = bws.pregtype,
          basis = bws.basis,
          degree = bws.degree,
          bernstein.basis = bws.bernstein,
          regtype.engine = bws.regtype.engine,
          basis.engine = bws.basis.engine,
          degree.engine = bws.degree.engine,
          bernstein.basis.engine = bws.bernstein.engine,
          scale.factor.search.lower = scale.factor.search.lower,
          cvls.quadrature.grid = cvls.quadrature.grid,
          cvls.quadrature.extend.factor = cvls.quadrature.extend.factor,
          cvls.quadrature.points = cvls.quadrature.points,
          cvls.quadrature.ratios = cvls.quadrature.ratios
        ),
        opt.args = list(
          bandwidth.compute = TRUE,
          nmulti = nmulti,
          mads.nmulti = dot.args$mads.nmulti,
          nomad.nmulti = dot.args$nomad.nmulti,
          nomad.remin = nomad.remin,
          powell.remin = powell.remin,
          itmax = itmax,
          ftol = ftol,
          tol = tol,
          small = small,
          memfac = memfac,
          lbc.dir = lbc.dir,
          dfc.dir = dfc.dir,
          cfac.dir = cfac.dir,
          initc.dir = initc.dir,
          lbd.dir = lbd.dir,
          hbd.dir = hbd.dir,
          dfac.dir = dfac.dir,
          initd.dir = initd.dir,
          scale.factor.init.lower = scale.factor.init.lower,
          scale.factor.init.upper = scale.factor.init.upper,
          scale.factor.init = scale.factor.init,
          lbd.init = lbd.init,
          hbd.init = hbd.init,
          dfac.init = dfac.init,
          scale.init.categorical.sample = scale.init.categorical.sample,
          transform.bounds = transform.bounds,
          invalid.penalty = invalid.penalty,
          penalty.multiplier = penalty.multiplier,
          nomad.opts = dot.args$nomad.opts
        ),
        bwsolver = bwsolver
      )
      out$rows.omit <- if (length(rows.omit)) rows.omit else NA
      out$nobs.omit <- length(rows.omit)
      return(out)
    }

    spec <- npCanonicalConditionalRegSpec(
      regtype = if (is.null(bws$regtype)) "lc" else bws$regtype,
      basis = if (is.null(bws$basis)) "glp" else bws$basis,
      degree = if (is.null(bws$degree)) NULL else bws$degree,
      bernstein.basis = isTRUE(bws$bernstein.basis),
      ncon = bws$xncon,
      where = "npcdensbw"
    )
    .npcdensbw_assert_bounded_cvls_supported(bws, where = "npcdensbw()")
    .npRmpi_require_active_slave_pool(where = "npcdensbw()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    keep_local_prepared_nn <- bandwidth.compute &&
      identical(spec$regtype.engine, "lp") &&
      identical(bws$method %in% c("cv.ml", "cv.ls"), TRUE) &&
      identical(bws$type %in% c("generalized_nn", "adaptive_nn"), TRUE)
    if (.npRmpi_autodispatch_active() &&
        !keep_local_prepared_nn)
      return(.npRmpi_autodispatch_call(
        .npRmpi_autodispatch_expand_dots_call(
          .np_omit_missing_na_call(match.call(expand.dots = FALSE), environment())),
        parent.frame(), owner.name = "npcdensbw.conbandwidth"))

    xdat = xdat[goodrows,,drop = FALSE]
    ydat = ydat[goodrows,,drop = FALSE]


    nrow = nrow(ydat)
    yncol = ncol(ydat)
    xncol = ncol(xdat)

    ## at this stage, data to be sent to the c routines must be converted to
    ## numeric type.

    ydat = toMatrix(ydat)

    yuno = ydat[, bws$iyuno, drop = FALSE]
    ycon = ydat[, bws$iycon, drop = FALSE]
    yord = ydat[, bws$iyord, drop = FALSE]


    xdat = toMatrix(xdat)

    xuno = xdat[, bws$ixuno, drop = FALSE]
    xcon = xdat[, bws$ixcon, drop = FALSE]
    xord = xdat[, bws$ixord, drop = FALSE]

    tbw <- bws
    spec <- npCanonicalConditionalRegSpec(
      regtype = if (is.null(tbw$regtype)) "lc" else tbw$regtype,
      basis = if (is.null(tbw$basis)) "glp" else tbw$basis,
      degree = if (is.null(tbw$degree)) NULL else tbw$degree,
      bernstein.basis = isTRUE(tbw$bernstein.basis),
      ncon = tbw$xncon,
      where = "npcdensbw"
    )
    tbw$regtype <- spec$regtype
    tbw$pregtype <- switch(spec$regtype,
                           lc = "Local-Constant",
                           ll = "Local-Linear",
                           lp = "Local-Polynomial")
    tbw$basis <- spec$basis
    tbw$degree <- spec$degree
    tbw$bernstein.basis <- spec$bernstein.basis
    tbw$regtype.engine <- spec$regtype.engine
    tbw$basis.engine <- spec$basis.engine
    tbw$degree.engine <- spec$degree.engine
    tbw$bernstein.basis.engine <- spec$bernstein.basis.engine
    reg.code <- npConditionalRegtypeCode(spec$regtype.engine,
                                         spec$degree.engine,
                                         tbw$xncon)
    degree.code <- if (tbw$xncon > 0L) as.integer(spec$degree.engine) else integer(0)
    basis.code <- as.integer(npLpBasisCode(spec$basis.engine))
    bernstein.engine <- isTRUE(spec$bernstein.basis.engine)

    mysd <- EssDee(data.frame(xcon,ycon))
    nconfac <- nrow^(-1.0/(2.0*bws$cxkerorder+bws$ncon))
    ncatfac <- nrow^(-2.0/(2.0*bws$cxkerorder+bws$ncon))

    invalid.penalty <- match.arg(invalid.penalty)
    penalty_mode <- (if (invalid.penalty == "baseline") 1L else 0L)

    if (bandwidth.compute){
      cont.start <- npContinuousSearchStartControls(
        scale.factor.init.lower,
        scale.factor.init.upper,
        scale.factor.init,
        tbw$scale.factor.search.lower,
        where = "npcdensbw"
      )
      myopti = list(num_obs_train = nrow,
        iMultistart = IMULTI_TRUE,
        iNum_Multistart = nmulti,
        int_use_starting_values = (if (all(bws$ybw==0) && all(bws$xbw==0)) USE_START_NO else USE_START_YES),
        int_LARGE_SF = (if (bws$scaling) SF_NORMAL else SF_ARB),
        BANDWIDTH_den_extern = switch(bws$type,
          fixed = BW_FIXED,
          generalized_nn = BW_GEN_NN,
          adaptive_nn = BW_ADAP_NN),
        itmax=itmax, int_RESTART_FROM_MIN=(if (remin) RE_MIN_TRUE else RE_MIN_FALSE),
        int_MINIMIZE_IO=if (isTRUE(getOption("np.messages"))) IO_MIN_FALSE else IO_MIN_TRUE,
        bwmethod = switch(bws$method,
          cv.ml = CBWM_CVML,
          cv.ls = CBWM_CVLS),
        xkerneval = npConditionalContinuousKernelCode(bws, "x"),
        ykerneval = npConditionalContinuousKernelCode(bws, "y"),
        uxkerneval = switch(bws$uxkertype,
          aitchisonaitken = UKER_AIT,
          liracine = UKER_LR),
        uykerneval = switch(bws$uykertype,
          aitchisonaitken = UKER_AIT,
          liracine = UKER_LR),
        oxkerneval = switch(bws$oxkertype,
          wangvanryzin = OKER_WANG,
          liracine = OKER_NLR,
        "racineliyan" = OKER_RLY),
        oykerneval = switch(bws$oykertype,
          wangvanryzin = OKER_WANG,
          liracine = OKER_NLR,
        "racineliyan" = OKER_RLY),
        ynuno = dim(yuno)[2],
        ynord = dim(yord)[2],
        yncon = dim(ycon)[2],
        xnuno = dim(xuno)[2],
        xnord = dim(xord)[2],
        xncon = dim(xcon)[2],
        reserved.legacy = FALSE,
        int_do_tree = .npcdensbw_tree_code(
          bws = bws,
          ncon = dim(ycon)[2] + dim(xcon)[2],
          ncat = dim(yuno)[2] + dim(yord)[2] + dim(xuno)[2] + dim(xord)[2]),
        scale.init.categorical.sample = scale.init.categorical.sample,
        dfc.dir = dfc.dir,
        transform.bounds = transform.bounds,
        cvls.quadrature.grid = .npcdensbw_cvls_quadrature_grid_code(tbw$cvls.quadrature.grid),
        cvls.quadrature.points =
          .npcdensbw_effective_cvls_quadrature_points(tbw$cvls.quadrature.points, tbw$yncon),
        continuous.x.kernel.family = if (identical(bws$cxkertype, "beta")) CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
        continuous.x.kernel.order = as.integer(bws$cxkerorder),
        continuous.y.kernel.family = if (identical(bws$cykertype, "beta")) CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
        continuous.y.kernel.order = as.integer(
          bws[["cykerorder", exact = TRUE]]
        ),
        degree.search = FALSE,
        categorical.compress = npStrictLogicalOption(
          "np.categorical.compress", TRUE
        ))

      myoptd = list(ftol=ftol, tol=tol, small=small, memfac = memfac,
        lbc.dir = lbc.dir, cfac.dir = cfac.dir, initc.dir = initc.dir,
        lbd.dir = lbd.dir, hbd.dir = hbd.dir, dfac.dir = dfac.dir, initd.dir = initd.dir,
        lbc.init = cont.start$scale.factor.init.lower,
        hbc.init = cont.start$scale.factor.init.upper,
        cfac.init = cont.start$scale.factor.init,
        lbd.init = lbd.init, hbd.init = hbd.init, dfac.init = dfac.init,
        nconfac = nconfac, ncatfac = ncatfac,
        scale.factor.lower.bound = tbw$scale.factor.search.lower,
        cvls.quadrature.extend.factor = tbw$cvls.quadrature.extend.factor,
        cvls.quadrature.ratios.uniform = tbw$cvls.quadrature.ratios[[1L]],
        cvls.quadrature.ratios.sample = tbw$cvls.quadrature.ratios[[2L]],
        cvls.quadrature.ratios.gl = tbw$cvls.quadrature.ratios[[3L]])

      cxker.bounds.c <- npKernelBoundsMarshal(bws$cxkerlb[bws$ixcon], bws$cxkerub[bws$ixcon])
      cyker.bounds.c <- .npcdensbw_marshal_y_bounds(bws$cykerlb[bws$iycon],
                                                    bws$cykerub[bws$iycon],
                                                    bws$cykerbound,
                                                    ycon = ycon,
                                                    extend.factor = tbw$cvls.quadrature.extend.factor)

      if (bws$method != "normal-reference"){
        myout <- if (keep_local_prepared_nn) {
            .npRmpi_with_local_regression(
              .Call("C_np_density_conditional_bw",
                    as.double(yuno), as.double(yord), as.double(ycon),
                    as.double(xuno), as.double(xord), as.double(xcon),
                    as.double(mysd),
                    as.integer(myopti), as.double(myoptd),
                as.double(c(
                  bws[["xbw", exact = TRUE]][bws[["ixcon", exact = TRUE]]],
                  bws[["ybw", exact = TRUE]][bws[["iycon", exact = TRUE]]],
                  bws[["ybw", exact = TRUE]][bws[["iyuno", exact = TRUE]]],
                  bws[["ybw", exact = TRUE]][bws[["iyord", exact = TRUE]]],
                  bws[["xbw", exact = TRUE]][bws[["ixuno", exact = TRUE]]],
                  bws[["xbw", exact = TRUE]][bws[["ixord", exact = TRUE]]]
                )),
                    as.integer(nmulti),
                    as.integer(penalty_mode),
                    as.double(penalty.multiplier),
                    as.integer(degree.code),
                    as.integer(bernstein.engine),
                    as.integer(basis.code),
                    as.integer(reg.code),
                    as.double(cxker.bounds.c$lb),
                    as.double(cxker.bounds.c$ub),
                    as.double(cyker.bounds.c$lb),
                    as.double(cyker.bounds.c$ub),
                    .np_native_categorical_support(bws),
                    PACKAGE="npRmpi")
            )
          } else {
            .Call("C_np_density_conditional_bw",
                  as.double(yuno), as.double(yord), as.double(ycon),
                  as.double(xuno), as.double(xord), as.double(xcon),
                  as.double(mysd),
                  as.integer(myopti), as.double(myoptd),
                  as.double(c(bws$xbw[bws$ixcon], bws$ybw[bws$iycon],
                              bws$ybw[bws$iyuno], bws$ybw[bws$iyord],
                              bws$xbw[bws$ixuno], bws$xbw[bws$ixord])),
                  as.integer(nmulti),
                  as.integer(penalty_mode),
                  as.double(penalty.multiplier),
                  as.integer(degree.code),
                  as.integer(bernstein.engine),
                  as.integer(basis.code),
                  as.integer(reg.code),
                  as.double(cxker.bounds.c$lb),
                  as.double(cxker.bounds.c$ub),
                  as.double(cyker.bounds.c$lb),
                  as.double(cyker.bounds.c$ub),
                  .np_native_categorical_support(bws),
                  PACKAGE="npRmpi")
          }
        total.time <- proc.time()[3] - elapsed.start
      } else {
        nbw = double(yncol+xncol)
        gbw = bws$yncon+bws$xncon
        if (gbw > 0){
          gbw_idx <- seq_len(gbw)
          nbw[gbw_idx] = 1.059224
          if(!bws$scaling)
            nbw[gbw_idx]=nbw[gbw_idx]*mysd*nconfac
        }
        myout= list( bw = nbw, fval = c(NA,NA,NA) )
        total.time <- NA
      }

      yr = seq_len(yncol)
      xr = seq_len(xncol)
      rorder = numeric(yncol + xncol)

      ## bandwidths are passed back from the C routine in an unusual order
      ## xc, y[cuo], x[uo]

      rxcon = xr[bws$ixcon]
      rxuno = xr[bws$ixuno]
      rxord = xr[bws$ixord]

      rycon = yr[bws$iycon]
      ryuno = yr[bws$iyuno]
      ryord = yr[bws$iyord]


      ## rorder[c(rxcon,rycon,ryuno,ryord,rxuno,rxord)]=1:(yncol+xncol)

      tbw <- bws
      tbw$ybw[c(rycon,ryuno,ryord)] <- myout$bw[yr+bws$xncon]
      tbw$xbw[c(rxcon,rxuno,rxord)] <- myout$bw[setdiff(seq_len(yncol + xncol), yr + bws$xncon)]

      tbw$fval = myout$fval[1]
      tbw$ifval = myout$fval[2]
      tbw$initial.fval <- if (length(myout$fval) >= 3L) myout$fval[3L] else NA_real_
      tbw$num.feval <- sum(myout$eval.history[is.finite(myout$eval.history)])
      tbw$num.feval.fast <- myout$fast.history[1]
      tbw$num.feval.guarded <- if (identical(as.character(tbw$method)[1L], "cv.ml")) myout$guarded.history[1] else NA_real_
      tbw$nn.cache <- .np_nn_cache_stats(myout$nn.cache)
      tbw$fval.history <- myout$fval.history
      tbw$eval.history <- myout$eval.history
      tbw$invalid.history <- myout$invalid.history
      tbw$timing <- myout$timing
      tbw$total.time <- total.time
    }
    tbw <- npSetScaleFactorSearchLower(tbw, npGetScaleFactorSearchLower(bws))

    ## Normalize physical metadata before constructor validation.
    initial.fval <- tbw$initial.fval
    tbw$nconfac <- nconfac
    tbw$ncatfac <- ncatfac
    tbw$sdev <- mysd
    tbw <- .np_refresh_xy_bandwidth_metadata(tbw)

    tbw <- conbandwidth(xbw = tbw$xbw,
                        ybw = tbw$ybw,
                        bwmethod = tbw$method,
                        bwscaling = tbw$scaling,
                        bwtype = tbw$type,
                        cxkertype = tbw$cxkertype,
                        cxkerorder = tbw$cxkerorder,
                        cxkerbound = tbw$cxkerbound,
                        cxkerlb = tbw$cxkerlb[tbw$ixcon],
                        cxkerub = tbw$cxkerub[tbw$ixcon],
                        uxkertype = tbw$uxkertype,
                        oxkertype = tbw$oxkertype,
                        cykertype = tbw$cykertype,
                        cykerorder = tbw$cykerorder,
                        cykerbound = tbw$cykerbound,
                        cykerlb = tbw$cykerlb[tbw$iycon],
                        cykerub = tbw$cykerub[tbw$iycon],
                        uykertype = tbw$uykertype,
                        oykertype = tbw$oykertype,
                        fval = tbw$fval,
                        ifval = tbw$ifval,
                        num.feval = tbw$num.feval,
                        num.feval.fast = tbw$num.feval.fast,
                        num.feval.guarded = tbw$num.feval.guarded,
                        nn.cache = tbw$nn.cache,
                        fval.history = tbw$fval.history,
                        eval.history = tbw$eval.history,
                        invalid.history = tbw$invalid.history,
                        nobs = nrow,
                        xdati = tbw$xdati,
                        ydati = tbw$ydati,
                        xnames = tbw$xnames,
                        ynames = tbw$ynames,
                        sfactor = tbw$sfactor,
                        bandwidth = tbw$bandwidth,
                        rows.omit = rows.omit,
                        nconfac = nconfac,
                        ncatfac = ncatfac,
                        sdev = mysd,
                        bandwidth.compute = bandwidth.compute,
                        timing = tbw$timing,
                        total.time = tbw$total.time,
                        regtype = tbw$regtype,
                        pregtype = tbw$pregtype,
                        basis = tbw$basis,
                        degree = tbw$degree,
                        bernstein.basis = tbw$bernstein.basis,
                        regtype.engine = tbw$regtype.engine,
                        basis.engine = tbw$basis.engine,
                        degree.engine = tbw$degree.engine,
                        bernstein.basis.engine = tbw$bernstein.basis.engine)
    tbw$initial.fval <- if (!is.null(initial.fval)) initial.fval else NA_real_
    tbw <- npSetScaleFactorSearchLower(tbw, npGetScaleFactorSearchLower(bws))
    tbw$cvls.quadrature.grid <- bws$cvls.quadrature.grid
    tbw$cvls.quadrature.extend.factor <- bws$cvls.quadrature.extend.factor
    tbw$cvls.quadrature.points <- bws$cvls.quadrature.points
    tbw$cvls.quadrature.ratios <- bws$cvls.quadrature.ratios
    tbw <- .npcdensbw_restore_explicit_fixed_y_bounds(tbw, bws)

    tbw
    })
  }

.npcdensbw_build_conbandwidth <- function(xdat,
                                          ydat,
                                          bws,
                                          bandwidth.compute,
                                          reg.args) {
  x.info <- untangle(xdat)
  y.info <- untangle(ydat)
  y.idx <- seq_len(ncol(ydat))
  x.idx <- seq_len(ncol(xdat))

  bw.args <- c(
    list(
      xbw = bws[length(y.idx) + x.idx],
      ybw = bws[y.idx],
      nobs = nrow(xdat),
      xdati = x.info,
      ydati = y.info,
      xnames = names(xdat),
      ynames = names(ydat),
      bandwidth.compute = bandwidth.compute
    ),
    reg.args
  )

  tbw <- do.call(conbandwidth, bw.args)
  tbw$scale.factor.search.lower <- reg.args$scale.factor.search.lower
  tbw$cvls.quadrature.grid <- reg.args$cvls.quadrature.grid
  tbw$cvls.quadrature.extend.factor <- reg.args$cvls.quadrature.extend.factor
  tbw$cvls.quadrature.points <- reg.args$cvls.quadrature.points
  tbw$cvls.quadrature.ratios <- reg.args$cvls.quadrature.ratios
  tbw <- .npcdensbw_apply_continuous_search_floor(
    tbw,
    xdat = xdat,
    ydat = ydat,
    scale.factor.search.lower = reg.args$scale.factor.search.lower
  )
  .npcdensbw_restore_explicit_fixed_y_bounds(tbw, reg.args)
}

.npcdensbw_run_fixed_degree <- function(xdat, ydat, bws, reg.args, opt.args) {
  tbw <- .npcdensbw_build_conbandwidth(
    xdat = xdat,
    ydat = ydat,
    bws = bws,
    bandwidth.compute = opt.args$bandwidth.compute,
    reg.args = reg.args
  )

  do.call(npcdensbw.conbandwidth, c(list(xdat = xdat, ydat = ydat, bws = tbw), opt.args))
}

.npcdensbw_fixed_degree_tree_flag <- function(xdat, ydat, bws, reg.args = list()) {
  if (is.recursive(bws) &&
      !is.null(bws$yncon) &&
      !is.null(bws$xncon)) {
    return(npUseContinuousTree(ncon = bws$yncon + bws$xncon, bws = bws))
  }

  x.info <- untangle(toFrame(xdat))
  y.info <- untangle(toFrame(ydat))
  npUseContinuousTree(
    ncon = sum(x.info$icon) + sum(y.info$icon),
    ckertype = c(reg.args$cykertype, reg.args$cxkertype)
  )
}

.npcdensbw_run_fixed_degree_bcast_payload <- function(xdat, ydat, bws, reg.args, opt.args,
                                                      tree.flag = NULL) {
  old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
  old.messages <- getOption("np.messages")
  old.tree <- getOption("np.tree")
  rank <- tryCatch(as.integer(mpi.comm.rank(1L)), error = function(e) 0L)
  if (is.null(tree.flag)) {
    tree.flag <- .npcdensbw_fixed_degree_tree_flag(xdat, ydat, bws, reg.args = reg.args)
  }

  options(npRmpi.autodispatch.disable = TRUE)
  options(np.tree = isTRUE(tree.flag))
  if (!isTRUE(rank == 0L))
    options(np.messages = FALSE)

  on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
  on.exit(options(np.messages = old.messages), add = TRUE)
  on.exit(options(np.tree = old.tree), add = TRUE)

  .npcdensbw_run_fixed_degree(
    xdat = xdat,
    ydat = ydat,
    bws = bws,
    reg.args = reg.args,
    opt.args = opt.args
  )
}

.npcdensbw_run_fixed_degree_collective <- function(xdat,
                                                   ydat,
                                                   bws,
                                                   reg.args,
                                                   opt.args,
                                                   comm = 1L) {
  if (.npRmpi_has_active_slave_pool(comm = comm) &&
      !isTRUE(.npRmpi_autodispatch_called_from_bcast()) &&
      !isTRUE(getOption("npRmpi.local.regression.mode", FALSE))) {
    mc <- substitute(
      get(".npcdensbw_run_fixed_degree_bcast_payload", envir = asNamespace("npRmpi"), inherits = FALSE)(
        XDAT,
        YDAT,
        BWS,
        REGARGS,
        OPTARGS,
        TREEFLAG
      ),
      list(
        XDAT = xdat,
        YDAT = ydat,
        BWS = bws,
        REGARGS = reg.args,
        OPTARGS = opt.args,
        TREEFLAG = .npcdensbw_fixed_degree_tree_flag(xdat, ydat, bws, reg.args = reg.args)
      )
    )
    return(.npRmpi_bcast_cmd_expr(mc, comm = comm, caller.execute = TRUE))
  }

  .npcdensbw_run_fixed_degree(
    xdat = xdat,
    ydat = ydat,
    bws = bws,
    reg.args = reg.args,
    opt.args = opt.args
  )
}

.npcdensbw_is_explicit_fixed_all_infinite <- function(kerlb, kerub, kerbound) {
  if (is.null(kerbound) || !identical(as.character(kerbound)[1L], "fixed"))
    return(FALSE)
  if (is.null(kerlb) || is.null(kerub))
    return(FALSE)

  lb <- as.double(kerlb)
  ub <- as.double(kerub)

  length(lb) > 0L &&
    length(ub) > 0L &&
    all(is.infinite(lb) & lb < 0) &&
    all(is.infinite(ub) & ub > 0)
}

.npcdensbw_has_explicit_fixed_infinite_y_bound <- function(kerlb, kerub, kerbound) {
  if (is.null(kerbound) || !any(as.character(kerbound) == "fixed", na.rm = TRUE))
    return(FALSE)
  if (is.null(kerlb) || is.null(kerub))
    return(FALSE)

  lb <- as.double(kerlb)
  ub <- as.double(kerub)

  (length(lb) > 0L && any(is.infinite(lb))) ||
    (length(ub) > 0L && any(is.infinite(ub)))
}

.npcdensbw_warn_infinite_response_quadrature <- function(kerlb,
                                                         kerub,
                                                         kerbound,
                                                         points.supplied,
                                                         where = "npcdensbw()") {
  if (isTRUE(points.supplied))
    return(invisible(FALSE))

  if (!.npcdensbw_has_explicit_fixed_infinite_y_bound(kerlb, kerub, kerbound))
    return(invisible(FALSE))

  warning(sprintf(
    "%s with fixed infinite response bounds uses a finite cv.ls quadrature surrogate; consider setting cvls.quadrature.points explicitly for this edge case",
    where
  ), call. = FALSE)
  invisible(TRUE)
}

.npcdensbw_restore_explicit_fixed_y_bounds <- function(tbw, reg.args) {
  if (!.npcdensbw_is_explicit_fixed_all_infinite(reg.args$cykerlb,
                                                 reg.args$cykerub,
                                                 reg.args$cykerbound)) {
    return(tbw)
  }
  if (!identical(tbw$cykerbound, "none") || !any(tbw$iycon))
    return(tbw)

  icon.idx <- which(tbw$iycon)
  pyorder <- switch(tbw$cykerorder / 2,
                    "Second-Order", "Fourth-Order", "Sixth-Order", "Eighth-Order")

  tbw$cykerbound <- "fixed"
  tbw$cykerlb[icon.idx] <- -Inf
  tbw$cykerub[icon.idx] <- Inf
  tbw$pcykertype <- cktToPrint(tbw$cykertype, order = pyorder, kerbound = "fixed")

  if (!is.null(tbw$klist$y)) {
    tbw$klist$y$ckerbound <- "fixed"
    tbw$klist$y$ckerlb <- tbw$cykerlb
    tbw$klist$y$ckerub <- tbw$cykerub
    tbw$klist$y$pckertype <- tbw$pcykertype
  }

  tbw
}

.npcdensbw_response_span_bounds <- function(ycon, extend.factor = 1) {
  ycon <- as.matrix(ycon)
  n <- ncol(ycon)
  if (n == 0L)
    return(list(lb = numeric(0L), ub = numeric(0L)))

  extend.factor <- as.double(extend.factor)[1L]
  if (!is.finite(extend.factor) || extend.factor < 0)
    extend.factor <- 1

  lb <- ub <- numeric(n)
  for (j in seq_len(n)) {
    vals <- as.double(ycon[, j])
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0L) {
      rng <- c(0, 1)
      span <- 1
    } else {
      rng <- range(vals)
      span <- diff(rng)
      if (!is.finite(span) || span <= 0)
        span <- 1
    }
    lb[j] <- rng[1L] - extend.factor * span
    ub[j] <- rng[2L] + extend.factor * span
  }

  list(lb = lb, ub = ub)
}

.npcdensbw_marshal_y_bounds <- function(kerlb,
                                        kerub,
                                        kerbound,
                                        ycon = NULL,
                                        extend.factor = 1) {
  if (.npcdensbw_is_explicit_fixed_all_infinite(kerlb, kerub, kerbound)) {
    if (is.null(ycon))
      stop("internal error: response data required for fixed infinite response bounds")
    return(.npcdensbw_response_span_bounds(ycon, extend.factor = extend.factor))
  }

  npKernelBoundsMarshal(kerlb, kerub)
}

.npcdensbw_certify_raw_bandwidth <- function(bws, xdat, ydat, opt.args, owner) {
  out <- .npcdensbw_eval_only(
    xdat = xdat, ydat = ydat, bws = bws, invalid.penalty = "dbmax",
    penalty.multiplier = if (is.null(opt.args$penalty.multiplier)) 10 else opt.args$penalty.multiplier
  )
  .np_nn_certify_raw_value(
    out$objective, point = c(bws$ybw, bws$xbw), owner = owner
  )
}

.npcdensbw_eval_only <- function(xdat,
                                 ydat,
                                 bws,
                                 invalid.penalty = c("baseline", "dbmax"),
                                 penalty.multiplier = 10,
                                 force.local = TRUE) {
  invalid.penalty <- match.arg(invalid.penalty)

  ydat <- toFrame(ydat)
  xdat <- toFrame(xdat)

  if (length(bws$ybw) != dim(ydat)[2])
    stop("length of bandwidth vector does not match number of columns of 'ydat'")
  if (length(bws$xbw) != dim(xdat)[2])
    stop("length of bandwidth vector does not match number of columns of 'xdat'")
  if (dim(ydat)[1] != dim(xdat)[1])
    stop("number of rows of 'ydat' does not match 'xdat'")

  goodrows <- seq_len(nrow(xdat))
  rows.omit <- unclass(na.action(na.omit(data.frame(xdat, ydat))))
  goodrows[rows.omit] <- 0

  xdat <- xdat[goodrows,, drop = FALSE]
  ydat <- ydat[goodrows,, drop = FALSE]

  ymat <- toMatrix(ydat)
  xmat <- toMatrix(xdat)

  yuno <- ymat[, bws$iyuno, drop = FALSE]
  ycon <- ymat[, bws$iycon, drop = FALSE]
  yord <- ymat[, bws$iyord, drop = FALSE]
  xuno <- xmat[, bws$ixuno, drop = FALSE]
  xcon <- xmat[, bws$ixcon, drop = FALSE]
  xord <- xmat[, bws$ixord, drop = FALSE]

  mysd <- EssDee(data.frame(xcon, ycon))
  nrow <- nrow(ymat)
  nconfac <- nrow^(-1.0 / (2.0 * bws$cxkerorder + bws$ncon))
  ncatfac <- nrow^(-2.0 / (2.0 * bws$cxkerorder + bws$ncon))
  penalty_mode <- if (invalid.penalty == "baseline") 1L else 0L
  scale.factor.search.lower <- .npcdensbw_resolve_scale_factor_lower_bound(
    npGetScaleFactorSearchLower(bws),
    fallback = 0.1,
    argname = "bws$scale.factor.search.lower"
  )
  cvls.quadrature.extend.factor <- .npcdensbw_resolve_cvls_quadrature_extend_factor(
    bws$cvls.quadrature.extend.factor,
    fallback = 1,
    argname = "bws$cvls.quadrature.extend.factor"
  )
  cvls.quadrature.points <- .npcdensbw_resolve_cvls_quadrature_points(
    bws$cvls.quadrature.points,
    fallback = c(100L, 50L),
    argname = "bws$cvls.quadrature.points"
  )
  cvls.quadrature.ratios <- .npcdensbw_resolve_cvls_quadrature_ratios(
    bws$cvls.quadrature.ratios,
    fallback = c(0.20, 0.55, 0.25),
    argname = "bws$cvls.quadrature.ratios"
  )
  cvls.quadrature.grid <- .npcdensbw_resolve_cvls_quadrature_grid(
    bws$cvls.quadrature.grid,
    fallback = .npcdensbw_cvls_quadrature_grid_fallback(bws$yncon),
    argname = "bws$cvls.quadrature.grid"
  )
  cvls.quadrature.grid <- .npcdensbw_validate_cvls_quadrature_grid_dimension(
    cvls.quadrature.grid,
    bws$yncon,
    argname = "bws$cvls.quadrature.grid"
  )

  penalty_mode <- if (invalid.penalty == "baseline") 1L else 0L
  reg.code <- npConditionalRegtypeCode(bws$regtype.engine,
                                       bws$degree.engine,
                                       bws$xncon)
  degree.code <- if (bws$xncon > 0L) as.integer(bws$degree.engine) else integer(0L)
  basis.code <- as.integer(npLpBasisCode(bws$basis.engine))
  bernstein.engine <- isTRUE(bws$bernstein.basis.engine)

  .npcdensbw_assert_bounded_cvls_supported(bws, where = ".npcdensbw_eval_only()")

  myopti <- list(
    num_obs_train = nrow,
    iMultistart = IMULTI_FALSE,
    iNum_Multistart = 0L,
    int_use_starting_values = USE_START_YES,
    int_LARGE_SF = if (bws$scaling) SF_NORMAL else SF_ARB,
    BANDWIDTH_den_extern = switch(bws$type,
      fixed = BW_FIXED,
      generalized_nn = BW_GEN_NN,
      adaptive_nn = BW_ADAP_NN),
    itmax = 0L,
    int_RESTART_FROM_MIN = RE_MIN_FALSE,
    int_MINIMIZE_IO = IO_MIN_TRUE,
    bwmethod = switch(bws$method,
      cv.ml = CBWM_CVML,
      cv.ls = CBWM_CVLS),
    xkerneval = npConditionalContinuousKernelCode(bws, "x"),
    ykerneval = npConditionalContinuousKernelCode(bws, "y"),
    uxkerneval = switch(bws$uxkertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR),
    uykerneval = switch(bws$uykertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR),
    oxkerneval = switch(bws$oxkertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_NLR,
      racineliyan = OKER_RLY),
    oykerneval = switch(bws$oykertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_NLR,
      racineliyan = OKER_RLY),
    ynuno = dim(yuno)[2],
    ynord = dim(yord)[2],
    yncon = dim(ycon)[2],
    xnuno = dim(xuno)[2],
    xnord = dim(xord)[2],
    xncon = dim(xcon)[2],
    reserved.legacy = FALSE,
    int_do_tree = .npcdensbw_tree_code(
      bws = bws,
      ncon = dim(ycon)[2] + dim(xcon)[2],
      ncat = dim(yuno)[2] + dim(yord)[2] + dim(xuno)[2] + dim(xord)[2]),
    scale.init.categorical.sample = FALSE,
    dfc.dir = 0L,
    transform.bounds = FALSE,
    cvls.quadrature.grid = .npcdensbw_cvls_quadrature_grid_code(cvls.quadrature.grid),
    cvls.quadrature.points =
      .npcdensbw_effective_cvls_quadrature_points(cvls.quadrature.points, bws$yncon),
    continuous.x.kernel.family = if (identical(bws$cxkertype, "beta")) CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
    continuous.x.kernel.order = as.integer(bws$cxkerorder),
    continuous.y.kernel.family = if (identical(bws$cykertype, "beta")) CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
    continuous.y.kernel.order = as.integer(
      bws[["cykerorder", exact = TRUE]]
    ),
    degree.search = FALSE,
    categorical.compress = npStrictLogicalOption(
      "np.categorical.compress", TRUE
    )
  )

  myoptd <- list(
    ftol = 0,
    tol = 0,
    small = 0,
    memfac = 0,
    lbc.dir = 0,
    cfac.dir = 0,
    initc.dir = 0,
    lbd.dir = 0,
    hbd.dir = 0,
    dfac.dir = 0,
    initd.dir = 0,
    lbc.init = 0,
    hbc.init = 0,
    cfac.init = 0,
    lbd.init = 0,
    hbd.init = 0,
    dfac.init = 0,
    nconfac = nconfac,
    ncatfac = ncatfac,
    scale.factor.lower.bound = scale.factor.search.lower,
    cvls.quadrature.extend.factor = cvls.quadrature.extend.factor,
    cvls.quadrature.ratios.uniform = cvls.quadrature.ratios[[1L]],
    cvls.quadrature.ratios.sample = cvls.quadrature.ratios[[2L]],
    cvls.quadrature.ratios.gl = cvls.quadrature.ratios[[3L]]
  )

  cxker.bounds.c <- npKernelBoundsMarshal(bws$cxkerlb[bws$ixcon], bws$cxkerub[bws$ixcon])
  cyker.bounds.c <- .npcdensbw_marshal_y_bounds(bws$cykerlb[bws$iycon],
                                                bws$cykerub[bws$iycon],
                                                bws$cykerbound,
                                                ycon = ycon,
                                                extend.factor = cvls.quadrature.extend.factor)

  eval_call <- function() {
    .Call(
      "C_np_density_conditional_bw_eval",
      as.double(yuno),
      as.double(yord),
      as.double(ycon),
      as.double(xuno),
      as.double(xord),
      as.double(xcon),
      as.double(mysd),
      as.integer(myopti),
      as.double(myoptd),
      as.double(c(bws$xbw[bws$ixcon], bws$ybw[bws$iycon],
                  bws$ybw[bws$iyuno], bws$ybw[bws$iyord],
                  bws$xbw[bws$ixuno], bws$xbw[bws$ixord])),
      as.integer(1L),
      as.integer(penalty_mode),
      as.double(penalty.multiplier),
      as.integer(degree.code),
      as.integer(bernstein.engine),
      as.integer(basis.code),
      as.integer(reg.code),
      as.double(cxker.bounds.c$lb),
      as.double(cxker.bounds.c$ub),
      as.double(cyker.bounds.c$lb),
      as.double(cyker.bounds.c$ub),
      .np_native_categorical_support(bws),
      PACKAGE = "npRmpi"
    )
  }
  out <- if (isTRUE(force.local) &&
             !isTRUE(getOption("npRmpi.local.regression.mode", FALSE))) {
    .npRmpi_with_local_regression(eval_call())
  } else {
    eval_call()
  }

  list(
    objective = as.numeric(out$fval[1L]),
    num.feval = 1L,
    num.feval.fast = as.numeric(as.numeric(out$fast.history[1L]) > 0),
    num.feval.guarded = if (identical(as.character(bws$method)[1L], "cv.ml")) {
      as.numeric(as.numeric(out$guarded.history[1L]) > 0)
    } else {
      NA_real_
    }
  )
}

.npcdensbw_count_or_zero <- function(x) {
  x <- suppressWarnings(as.numeric(x[1L]))
  if (length(x) == 0L || is.na(x) || !is.finite(x))
    return(0)
  x
}

npRmpiPreparedObjectivePrepareConditionalDensity <- function(c.uno,
                                                       c.ord,
                                                       c.con,
                                                       u.uno,
                                                       u.ord,
                                                       u.con,
                                                       mysd,
                                                       myopti,
                                                       myoptd,
                                                       rbw,
                                                       penalty.mode,
                                                       penalty.multiplier,
                                                       degree,
                                                       bernstein,
                                                       basis,
                                                       regtype,
                                                       cxkerlb,
                                                       cxkerub,
                                                       cykerlb,
                                                       cykerub,
                                                       declared.support) {
  if (length(myoptd) <= 23L || length(myopti) <= 34L) {
    rank <- tryCatch(as.integer(mpi.comm.rank(1L)), error = function(e) 0L)
    if (isTRUE(rank == 0L))
      stop("resident npcdens prepared objective options are missing canonical search controls", call. = FALSE)
    return(FALSE)
  }

  status <- as.integer(.Call(
    "C_np_density_conditional_prepared_prepare",
    c.uno,
    c.ord,
    c.con,
    u.uno,
    u.ord,
    u.con,
    mysd,
    myopti,
    myoptd,
    rbw,
    penalty.mode,
    penalty.multiplier,
    degree,
    bernstein,
    basis,
    regtype,
    cxkerlb,
    cxkerub,
    cykerlb,
    cykerub,
    declared.support,
    PACKAGE = "npRmpi"
  ))[1L]

  if (identical(status, 1L))
    return(TRUE)

  rank <- tryCatch(as.integer(mpi.comm.rank(1L)), error = function(e) 0L)
  if (isTRUE(rank == 0L) && identical(status, -2L))
    stop(
      "C_np_density_conditional_bw: nonfixed nearest-neighbour bandwidths require at least two distinct continuous regressor values per dimension",
      call. = FALSE
    )
  if (isTRUE(rank == 0L) && identical(status, -3L))
    stop(
      "C_np_density_conditional_bw: nonfixed nearest-neighbour bandwidths require at least two distinct continuous variable values per dimension",
      call. = FALSE
    )
  if (isTRUE(rank == 0L))
    stop("failed to prepare resident npcdens prepared objective state", call. = FALSE)

  FALSE
}

npRmpiPreparedObjectiveEvalConditionalDensity <- function(bw, degree) {
  .Call(
    "C_np_density_conditional_prepared_eval",
    bw,
    degree,
    PACKAGE = "npRmpi"
  )
}

npRmpiPreparedObjectiveEvalConditionalDensityRaw <- function(bw, degree) {
  .Call(
    "C_np_density_conditional_prepared_eval_raw",
    bw,
    degree,
    PACKAGE = "npRmpi"
  )
}

.npcdensbw_prepared_raw_point <- function(point, template, setup, degree,
                                         broadcast = FALSE) {
  bwdim <- length(setup$cont_flat) + length(setup$cat_flat)
  bandwidth <- .npcdensbw_nomad_point_to_bw(
    point[seq_len(bwdim)], template = template, setup = setup)
  x.offset <- length(template[["ybw"]])
  flat <- c(x.offset + which(template[["ixcon"]]), which(template[["iycon"]]),
    which(template[["iyuno"]]), which(template[["iyord"]]),
    x.offset + which(template[["ixuno"]]), x.offset + which(template[["ixord"]]))
  command <- substitute(
    get("npRmpiPreparedObjectiveEvalConditionalDensityRaw",
      envir = asNamespace("npRmpi"), inherits = FALSE)(BW, DEGREE),
    list(BW = as.double(bandwidth[flat]), DEGREE = as.integer(degree)))
  if (isTRUE(broadcast)) {
    .npRmpi_bcast_cmd_expr(command, comm = 1L, caller.execute = TRUE)
  } else {
    eval(command, envir = environment())
  }
}

npRmpiPreparedObjectiveNativeSearchConditionalDensity <- function(x0,
                                                            bbin,
                                                            lb,
                                                            ub,
                                                            flat.from.point,
                                                            point.upper,
                                                            max.eval,
                                                            random.seed,
                                                            inner.start.count = 0L,
                                                            option.names,
                                                            option.values,
                                                            flat.decode.scale = rep.int(1, length(flat.from.point))) {
  native.call <- .np_nomad_capture_solver_output(.Call(
    "C_np_density_conditional_prepared_native_search",
    x0,
    as.integer(bbin),
    lb,
    ub,
    as.integer(flat.from.point),
    as.double(flat.decode.scale),
    as.double(point.upper),
    as.integer(max.eval),
    as.integer(random.seed),
    as.integer(inner.start.count),
    as.character(option.names),
    as.character(option.values),
    PACKAGE = "npRmpi"
  ), capture.output = TRUE)
  .np_nomad_native_call_value(native.call)
}

npRmpiPreparedObjectiveFixedNativeSearchConditionalDensity <- function(x0,
                                                                 bbin,
                                                                 lb,
                                                                 ub,
                                                                 flat.from.point,
                                                                 point.upper,
                                                                 max.eval,
                                                                 random.seed,
                                                                 inner.start.count = 0L,
                                                                 option.names,
                                                                 option.values,
                                                                 flat.decode.scale = rep.int(1, length(flat.from.point))) {
  native.call <- .np_nomad_capture_solver_output(.Call(
    "C_np_density_conditional_prepared_fixed_native_search",
    x0,
    as.integer(bbin),
    lb,
    ub,
    as.integer(flat.from.point),
    as.double(flat.decode.scale),
    as.double(point.upper),
    as.integer(max.eval),
    as.integer(random.seed),
    as.integer(inner.start.count),
    as.character(option.names),
    as.character(option.values),
    PACKAGE = "npRmpi"
  ), capture.output = TRUE)
  .np_nomad_native_call_value(native.call)
}

npRmpiPreparedObjectiveDestroyConditionalDensity <- function() {
  .Call("C_np_density_conditional_prepared_destroy", PACKAGE = "npRmpi")
}

.npcdensbw_prepared_native_target <- function(template, reg.args, degree.search) {
  bwtype <- if (!is.null(template$type) && length(template$type)) {
    as.character(template$type[1L])
  } else {
    ""
  }
  method <- if (!is.null(reg.args$bwmethod) && length(reg.args$bwmethod)) {
    as.character(reg.args$bwmethod[1L])
  } else if (!is.null(template$method) && length(template$method)) {
    as.character(template$method[1L])
  } else {
    ""
  }
  engine <- if (!is.null(degree.search$engine) && length(degree.search$engine)) {
    as.character(degree.search$engine[1L])
  } else {
    ""
  }

  (identical(method, "cv.ml") ||
     (identical(method, "cv.ls") && bwtype %in% c("fixed", "generalized_nn", "adaptive_nn"))) &&
    bwtype %in% c("fixed", "generalized_nn", "adaptive_nn") &&
    engine %in% c("nomad", "nomad+powell")
}

.npcdensbw_fixed_native_target <- function(template, reg.args, bwsolver) {
  bwtype <- if (!is.null(template$type) && length(template$type)) {
    as.character(template$type[1L])
  } else {
    ""
  }
  method <- if (!is.null(reg.args$bwmethod) && length(reg.args$bwmethod)) {
    as.character(reg.args$bwmethod[1L])
  } else if (!is.null(template$method) && length(template$method)) {
    as.character(template$method[1L])
  } else {
    ""
  }

  method %in% c("cv.ml", "cv.ls") &&
    bwtype %in% c("fixed", "generalized_nn", "adaptive_nn") &&
    bwsolver %in% c("mads", "mads+powell")
}

.npcdensbw_prepared_native_require_crs <- function() {
  if (!requireNamespace("crs", quietly = TRUE))
    stop("native npcdens NOMAD route requires crs >= 0.15-46", call. = FALSE)
  if (utils::packageVersion("crs") < "0.15.46")
    stop("native npcdens NOMAD route requires crs >= 0.15-46", call. = FALSE)
  invisible(TRUE)
}

.npcdensbw_prepared_native_flat_map <- function(template, setup) {
  x.offset <- length(template$ybw)
  point.full.indices <- c(setup$cont_flat, setup$cat_flat)
  flat.full.indices <- c(
    x.offset + which(template$ixcon),
    which(template$iycon),
    which(template$iyuno),
    which(template$iyord),
    x.offset + which(template$ixuno),
    x.offset + which(template$ixord)
  )
  flat.from.point <- match(flat.full.indices, point.full.indices)
  if (anyNA(flat.from.point))
    stop("native npcdens NOMAD route could not map search point to evaluator bandwidth order", call. = FALSE)
  as.integer(flat.from.point)
}

.npcdensbw_prepared_native_decode_scale <- function(template, setup, flat.from.point) {
  ncont <- length(setup$cont_flat)
  ncat <- length(setup$cat_flat)
  point.scale <- numeric(ncont + ncat)

  if (ncont > 0L) {
    point.scale[seq_len(ncont)] <- if (identical(as.character(template$type)[1L], "fixed")) {
      if (isTRUE(template$scaling)) {
        rep.int(1, ncont)
      } else {
        as.double(setup$cont_scale)
      }
    } else {
      rep.int(1, ncont)
    }
  }

  if (ncat > 0L) {
    cat.scale <- 1 / as.double(setup$bandwidth.scale.categorical)
    if (isTRUE(template$scaling))
      cat.scale <- cat.scale / as.double(setup$ncatfac)
    point.scale[ncont + seq_len(ncat)] <- rep.int(cat.scale, ncat)
  }

  as.double(point.scale[flat.from.point])
}

.npcdensbw_prepared_native_option_vectors <- function(opts) {
  if (is.null(opts) || !length(opts))
    return(list(names = character(), values = character()))

  .np_nomad_native_reject_unsupported_options(opts, "native npcdens NOMAD route")

  option.names <- names(opts)
  if (is.null(option.names) || any(!nzchar(option.names)))
    stop("native npcdens NOMAD route received unnamed NOMAD options", call. = FALSE)

  option.values <- vapply(opts, function(value) {
    if (is.logical(value)) {
      if (isTRUE(value[1L])) "true" else "false"
    } else if (length(value) > 1L) {
      paste0("( ", paste(as.character(value), collapse = " "), " )")
    } else {
      as.character(value[1L])
    }
  }, character(1L))

  list(names = as.character(option.names), values = option.values)
}

.npcdensbw_prepared_prepare_args <- function(xdat,
                                                 ydat,
                                                 bws,
                                                 start.bw = NULL,
                                                 invalid.penalty = c("baseline", "dbmax"),
                                                 penalty.multiplier = 10,
                                                 degree.search = FALSE) {
  invalid.penalty <- match.arg(invalid.penalty)

  ydat <- toFrame(ydat)
  xdat <- toFrame(xdat)

  if (length(bws$ybw) != dim(ydat)[2])
    stop("length of bandwidth vector does not match number of columns of 'ydat'")
  if (length(bws$xbw) != dim(xdat)[2])
    stop("length of bandwidth vector does not match number of columns of 'xdat'")
  if (dim(ydat)[1] != dim(xdat)[1])
    stop("number of rows of 'ydat' does not match 'xdat'")

  keep.rows <- rep_len(TRUE, nrow(xdat))
  rows.omit <- attr(na.omit(data.frame(xdat, ydat)), "na.action")
  if (length(rows.omit) > 0L)
    keep.rows[as.integer(rows.omit)] <- FALSE

  xdat <- .np_data_rows(xdat, keep.rows)
  ydat <- .np_data_rows(ydat, keep.rows)

  ymat <- toMatrix(ydat)
  xmat <- toMatrix(xdat)

  yuno <- ymat[, bws$iyuno, drop = FALSE]
  ycon <- ymat[, bws$iycon, drop = FALSE]
  yord <- ymat[, bws$iyord, drop = FALSE]
  xuno <- xmat[, bws$ixuno, drop = FALSE]
  xcon <- xmat[, bws$ixcon, drop = FALSE]
  xord <- xmat[, bws$ixord, drop = FALSE]

  mysd <- EssDee(data.frame(xcon, ycon))
  nrow <- nrow(ymat)
  nconfac <- nrow^(-1.0 / (2.0 * bws$cxkerorder + bws$ncon))
  ncatfac <- nrow^(-2.0 / (2.0 * bws$cxkerorder + bws$ncon))
  scale.factor.search.lower <- .npcdensbw_resolve_scale_factor_lower_bound(
    npGetScaleFactorSearchLower(bws),
    fallback = 0.1,
    argname = "bws$scale.factor.search.lower"
  )
  cvls.quadrature.extend.factor <- .npcdensbw_resolve_cvls_quadrature_extend_factor(
    bws$cvls.quadrature.extend.factor,
    fallback = 1,
    argname = "bws$cvls.quadrature.extend.factor"
  )
  cvls.quadrature.points <- .npcdensbw_resolve_cvls_quadrature_points(
    bws$cvls.quadrature.points,
    fallback = c(100L, 50L),
    argname = "bws$cvls.quadrature.points"
  )
  cvls.quadrature.ratios <- .npcdensbw_resolve_cvls_quadrature_ratios(
    bws$cvls.quadrature.ratios,
    fallback = c(0.20, 0.55, 0.25),
    argname = "bws$cvls.quadrature.ratios"
  )
  cvls.quadrature.grid <- .npcdensbw_resolve_cvls_quadrature_grid(
    bws$cvls.quadrature.grid,
    fallback = .npcdensbw_cvls_quadrature_grid_fallback(bws$yncon),
    argname = "bws$cvls.quadrature.grid"
  )
  cvls.quadrature.grid <- .npcdensbw_validate_cvls_quadrature_grid_dimension(
    cvls.quadrature.grid,
    bws$yncon,
    argname = "bws$cvls.quadrature.grid"
  )

  penalty_mode <- if (invalid.penalty == "baseline") 1L else 0L
  reg.code <- npConditionalRegtypeCode(bws$regtype.engine,
                                       bws$degree.engine,
                                       bws$xncon)
  degree.code <- if (bws$xncon > 0L) as.integer(bws$degree.engine) else integer(0L)
  basis.code <- as.integer(npLpBasisCode(bws$basis.engine))
  bernstein.engine <- isTRUE(bws$bernstein.basis.engine)

  myopti <- list(
    num_obs_train = nrow,
    iMultistart = IMULTI_FALSE,
    iNum_Multistart = 0L,
    int_use_starting_values = USE_START_YES,
    int_LARGE_SF = if (bws$scaling) SF_NORMAL else SF_ARB,
    BANDWIDTH_den_extern = switch(bws$type,
      fixed = BW_FIXED,
      generalized_nn = BW_GEN_NN,
      adaptive_nn = BW_ADAP_NN),
    itmax = 0L,
    int_RESTART_FROM_MIN = RE_MIN_FALSE,
    int_MINIMIZE_IO = IO_MIN_TRUE,
    bwmethod = switch(bws$method,
      cv.ml = CBWM_CVML,
      cv.ls = CBWM_CVLS),
    xkerneval = npConditionalContinuousKernelCode(bws, "x"),
    ykerneval = npConditionalContinuousKernelCode(bws, "y"),
    uxkerneval = switch(bws$uxkertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR),
    uykerneval = switch(bws$uykertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR),
    oxkerneval = switch(bws$oxkertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_NLR,
      racineliyan = OKER_RLY),
    oykerneval = switch(bws$oykertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_NLR,
      racineliyan = OKER_RLY),
    ynuno = dim(yuno)[2],
    ynord = dim(yord)[2],
    yncon = dim(ycon)[2],
    xnuno = dim(xuno)[2],
    xnord = dim(xord)[2],
    xncon = dim(xcon)[2],
    reserved.legacy = FALSE,
    int_do_tree = .npcdensbw_tree_code(
      bws = bws,
      ncon = dim(ycon)[2] + dim(xcon)[2],
      ncat = dim(yuno)[2] + dim(yord)[2] + dim(xuno)[2] + dim(xord)[2]),
    scale.init.categorical.sample = FALSE,
    dfc.dir = 0L,
    transform.bounds = FALSE,
    cvls.quadrature.grid = .npcdensbw_cvls_quadrature_grid_code(cvls.quadrature.grid),
    cvls.quadrature.points =
      .npcdensbw_effective_cvls_quadrature_points(cvls.quadrature.points, bws$yncon),
    continuous.x.kernel.family = if (identical(bws$cxkertype, "beta")) CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
    continuous.x.kernel.order = as.integer(bws$cxkerorder),
    continuous.y.kernel.family = if (identical(bws$cykertype, "beta")) CKER_FAMILY_BETA else CKER_FAMILY_LEGACY,
    continuous.y.kernel.order = as.integer(bws$cykerorder),
    degree.search = isTRUE(degree.search),
    categorical.compress = npStrictLogicalOption(
      "np.categorical.compress", TRUE
    )
  )

  myoptd <- list(
    ftol = 0,
    tol = 0,
    small = 0,
    memfac = 0,
    lbc.dir = 0,
    cfac.dir = 0,
    initc.dir = 0,
    lbd.dir = 0,
    hbd.dir = 0,
    dfac.dir = 0,
    initd.dir = 0,
    lbc.init = 0,
    hbc.init = 0,
    cfac.init = 0,
    lbd.init = 0,
    hbd.init = 0,
    dfac.init = 0,
    nconfac = nconfac,
    ncatfac = ncatfac,
    scale.factor.lower.bound = scale.factor.search.lower,
    cvls.quadrature.extend.factor = cvls.quadrature.extend.factor,
    cvls.quadrature.ratios.uniform = cvls.quadrature.ratios[[1L]],
    cvls.quadrature.ratios.sample = cvls.quadrature.ratios[[2L]],
    cvls.quadrature.ratios.gl = cvls.quadrature.ratios[[3L]]
  )

  cxker.bounds.c <- npKernelBoundsMarshal(bws$cxkerlb[bws$ixcon], bws$cxkerub[bws$ixcon])
  cyker.bounds.c <- .npcdensbw_marshal_y_bounds(bws$cykerlb[bws$iycon],
                                                bws$cykerub[bws$iycon],
                                                bws$cykerbound,
                                                ycon = ycon,
                                                extend.factor = cvls.quadrature.extend.factor)
  if (is.null(start.bw)) {
    start.bw <- c(bws$xbw[bws$ixcon], bws$ybw[bws$iycon],
                  bws$ybw[bws$iyuno], bws$ybw[bws$iyord],
                  bws$xbw[bws$ixuno], bws$xbw[bws$ixord])
  } else {
    x.offset <- length(bws$ybw)
    start.bw <- c(start.bw[x.offset + which(bws$ixcon)], start.bw[which(bws$iycon)],
                  start.bw[which(bws$iyuno)], start.bw[which(bws$iyord)],
                  start.bw[x.offset + which(bws$ixuno)], start.bw[x.offset + which(bws$ixord)])
  }

  list(
    c.uno = as.double(yuno),
    c.ord = as.double(yord),
    c.con = as.double(ycon),
    u.uno = as.double(xuno),
    u.ord = as.double(xord),
    u.con = as.double(xcon),
    mysd = as.double(mysd),
    myopti = as.integer(myopti),
    myoptd = as.double(myoptd),
    rbw = as.double(start.bw),
    penalty_mode = as.integer(penalty_mode),
    penalty_multiplier = as.double(penalty.multiplier),
    degree = as.integer(degree.code),
    bernstein = as.integer(bernstein.engine),
    basis = as.integer(basis.code),
    regtype = as.integer(reg.code),
    cxkerlb = as.double(cxker.bounds.c$lb),
    cxkerub = as.double(cxker.bounds.c$ub),
    cykerlb = as.double(cyker.bounds.c$lb),
    cykerub = as.double(cyker.bounds.c$ub),
    declared.support = .np_native_categorical_support(bws)
  )
}

.npcdensbw_nomad_eval_point <- function(point,
                                        template,
                                        setup,
                                        degree.search,
                                        xdat,
                                        ydat,
                                        reg.args,
                                        opt.args,
                                        invalid.penalty) {
  point <- as.numeric(point)
  bwdim <- length(setup$cont_flat) + length(setup$cat_flat)
  ndeg <- length(degree.search$start.degree)
  degree <- as.integer(round(point[bwdim + seq_len(ndeg)]))
  degree <- .np_degree_clip_to_grid(degree, degree.search$candidates)
  bw_vec <- .npcdensbw_nomad_point_to_bw(
    point[seq_len(bwdim)], template = template, setup = setup
  )

  eval.reg.args <- reg.args
  eval.reg.args$regtype <- "lp"
  eval.reg.args$pregtype <- "Local-Polynomial"
  eval.reg.args$degree <- degree
  eval.reg.args$bernstein.basis <- degree.search$bernstein.basis
  eval.reg.args$regtype.engine <- "lp"
  eval.reg.args$degree.engine <- degree
  eval.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis
  tbw <- .npcdensbw_build_conbandwidth(
    xdat = xdat,
    ydat = ydat,
    bws = bw_vec,
    bandwidth.compute = FALSE,
    reg.args = eval.reg.args
  )

  out <- .npcdensbw_eval_only(
    xdat = xdat,
    ydat = ydat,
    bws = tbw,
    invalid.penalty = invalid.penalty,
    penalty.multiplier = if (is.null(opt.args$penalty.multiplier)) 10 else opt.args$penalty.multiplier
  )
  out$degree <- degree
  out
}

npRmpiPreparedObjectiveSearchConditionalDensity <- function(template,
                                                      setup,
                                                      prep,
                                                      degree.search,
                                                      x0,
                                                      bbin,
                                                      lb,
                                                      ub,
                                                      nomad.nmulti = 1L,
                                                      nomad.inner.nmulti = 0L,
                                                      random.seed = 42L,
                                                      use.runtime.bandwidth.progress = FALSE,
                                                      remin = FALSE,
                                                      xdat = NULL,
                                                      ydat = NULL,
                                                      reg.args = NULL,
                                                      opt.args = NULL,
                                                      direct.meta.context = NULL) {
  rank <- tryCatch(as.integer(mpi.comm.rank(1L)), error = function(e) 0L)
  old.messages <- getOption("np.messages")
  old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)

  if (!isTRUE(rank == 0L))
    options(np.messages = FALSE)
  options(npRmpi.autodispatch.disable = TRUE)
  on.exit(options(np.messages = old.messages), add = TRUE)
  on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)

  seed.state <- .np_rng_scope_capture(
    collective = .npRmpi_rng_scope_collective(), deferred = TRUE)
  if (inherits(seed.state, "np_rng_scope_refusal")) return(seed.state)
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  seed.status <- .np_rng_scope_seed(seed.state, random.seed)
  if (inherits(seed.status, "np_rng_scope_refusal")) return(seed.status)
  if (isTRUE(rank == 0L))
    .np_nomad_baseline_note(degree.search$start.degree)

  bwdim <- length(setup$cont_flat) + length(setup$cat_flat)
  ndeg <- length(degree.search$start.degree)

  prepared <- npRmpiPreparedObjectivePrepareConditionalDensity(
    c.uno = prep$c.uno,
    c.ord = prep$c.ord,
    c.con = prep$c.con,
    u.uno = prep$u.uno,
    u.ord = prep$u.ord,
    u.con = prep$u.con,
    mysd = prep$mysd,
    myopti = prep$myopti,
    myoptd = prep$myoptd,
    rbw = prep$rbw,
    penalty.mode = prep$penalty_mode,
    penalty.multiplier = prep$penalty_multiplier,
    degree = prep$degree,
    bernstein = prep$bernstein,
    basis = prep$basis,
    regtype = prep$regtype,
    cxkerlb = prep$cxkerlb,
    cxkerub = prep$cxkerub,
    cykerlb = prep$cykerlb,
    cykerub = prep$cykerub,
    declared.support = prep$declared.support
  )
  if (!isTRUE(prepared))
    return(list(
      best_payload = NULL,
      powell.time = NA_real_,
      num.feval.total = 0,
      num.feval.fast.total = 0,
      num.feval.guarded.total = 0,
      method = degree.search$engine
    ))
  mpi.barrier(1L)
  prepared.active <- TRUE
  destroy_prepared <- function() {
    mpi.barrier(1L)
    npRmpiPreparedObjectiveDestroyConditionalDensity()
    prepared.active <<- FALSE
  }
  on.exit({
    if (isTRUE(prepared.active))
      destroy_prepared()
  }, add = TRUE)
  nomad.num.feval.total <- 0
  nomad.num.feval.fast.total <- 0
  nomad.num.feval.guarded.total <- 0

  raw_eval_fun <- function(point) {
    as.numeric(.npcdensbw_nomad_eval_point(
      point = point, template = template, setup = setup,
      degree.search = degree.search, xdat = xdat, ydat = ydat,
      reg.args = reg.args, opt.args = opt.args,
      invalid.penalty = "dbmax")$objective[1L])
  }

  eval_fun <- function(point) {
    point <- as.numeric(point)
    degree <- as.integer(round(point[bwdim + seq_len(ndeg)]))
    degree <- .np_degree_clip_to_grid(degree, degree.search$candidates)
    bw_vec <- .npcdensbw_nomad_point_to_bw(point[seq_len(bwdim)], template = template, setup = setup)
    x.offset <- length(template$ybw)
    flat.bw <- c(bw_vec[x.offset + which(template$ixcon)], bw_vec[which(template$iycon)],
                 bw_vec[which(template$iyuno)], bw_vec[which(template$iyord)],
                 bw_vec[x.offset + which(template$ixuno)], bw_vec[x.offset + which(template$ixord)])
    out <- npRmpiPreparedObjectiveEvalConditionalDensity(
      bw = as.double(flat.bw),
      degree = as.integer(degree)
    )
    nomad.num.feval.total <<- nomad.num.feval.total + as.numeric(out[2L])
    nomad.num.feval.fast.total <<- nomad.num.feval.fast.total + as.numeric(out[3L])
    nomad.num.feval.guarded.total <<- nomad.num.feval.guarded.total + as.numeric(out[4L])

    list(
      objective = as.numeric(out[1L]),
      degree = degree,
      num.feval = as.numeric(out[2L]),
      num.feval.fast = as.numeric(out[3L]),
      num.feval.guarded = as.numeric(out[4L])
    )
  }

  external.progress <- if (isTRUE(use.runtime.bandwidth.progress) &&
                           isTRUE(rank == 0L) &&
                           !is.null(.np_progress_runtime$bandwidth_state)) {
    .np_progress_runtime$bandwidth_state
  } else {
    NULL
  }
  search.engine.used <- if (identical(degree.search$engine, "nomad+powell")) {
    "nomad"
  } else {
    degree.search$engine
  }
  opt.value.local <- function(name, default) {
    if (is.null(opt.args) || is.null(opt.args[[name]])) default else opt.args[[name]]
  }
  native.bw.bounds <- list(
    lower = lb[seq_len(bwdim)],
    upper = ub[seq_len(bwdim)],
    bbin = bbin[seq_len(bwdim)],
    ncon = length(setup$cont_flat),
    ncat = length(setup$cat_flat)
  )
  native.start.bounds <- .np_nomad_bw_restart_start_bounds(
    bounds = native.bw.bounds,
    setup = setup,
    opt.value = opt.value.local,
    where = "npcdensbw"
  )

  if (.npcdensbw_prepared_native_target(template, reg.args, degree.search)) {
    .npcdensbw_prepared_native_require_crs()
    native.nmulti <- npValidateNmulti(nomad.nmulti)
    native.inner.nmulti <- npValidateNonNegativeInteger(
      nomad.inner.nmulti,
      "nomad.inner.nmulti"
    )
    native.inner.nmulti <- as.integer(native.inner.nmulti[1L])

    native.max.eval <- 0L
    native.nomad.opts <- .np_nomad_prepare_solver_opts(
      random.seed = random.seed,
      nomad.opts = if (!is.null(opt.args$nomad.opts)) opt.args$nomad.opts else list(),
      geometry.policy = "user-only",
      where = "npcdensbw native NOMAD degree source geometry"
    )
    native.option.vectors <- .npcdensbw_prepared_native_option_vectors(native.nomad.opts)
    flat.from.point <- .npcdensbw_prepared_native_flat_map(template, setup)
    flat.decode.scale <- .npcdensbw_prepared_native_decode_scale(
      template = template,
      setup = setup,
      flat.from.point = flat.from.point
    )
    native.cont.upper <- if (identical(as.character(template$type)[1L], "fixed")) {
      rep.int(Inf, length(setup$cont_flat))
    } else if (!is.null(setup$cont_extendednn_upper) &&
               length(setup$cont_extendednn_upper) == length(setup$cont_flat)) {
      pmax(1, as.double(setup$cont_extendednn_upper))
    } else if (!is.null(setup$nobs)) {
      rep.int(max(1L, as.integer(setup$nobs) - 1L), length(setup$cont_flat))
    } else {
      rep.int(Inf, length(setup$cont_flat))
    }
    native.point.upper <- c(native.cont.upper, rep.int(Inf, length(setup$cat_flat)))
    native.start.matrix <- .np_nomad_build_starts(
      x0 = x0,
      bbin = bbin,
      lb = lb,
      ub = ub,
      nmulti = native.nmulti,
      random.seed = random.seed,
      start.lower = c(native.start.bounds$lower, degree.search$lower),
      start.upper = c(native.start.bounds$upper, degree.search$upper),
      degree_spec = list(
        initial = degree.search$start.degree,
        lower = degree.search$lower,
        upper = degree.search$upper,
        basis = degree.search$basis,
        nobs = degree.search$nobs,
        user_supplied = degree.search$start.user
      )
    )
    native.baseline.start <- proc.time()[3L]
    native.baseline.eval <- eval_fun(x0)
    native.baseline.record <- list(
      eval_id = 1L,
      degree = as.integer(native.baseline.eval$degree),
      objective = as.numeric(native.baseline.eval$objective[1L]),
      status = "ok",
      cached = FALSE,
      message = "baseline degree-search start",
      elapsed = proc.time()[3L] - native.baseline.start,
      num.feval = as.numeric(native.baseline.eval$num.feval[1L]),
      num.feval.fast = as.numeric(native.baseline.eval$num.feval.fast[1L]),
      num.feval.guarded = as.numeric(native.baseline.eval$num.feval.guarded[1L])
    )
    native.results <- vector("list", nrow(native.start.matrix))
    native.best.index <- NA_integer_
    native.best.objective <- -Inf
    native.nomad.elapsed <- 0
    native.callback.total <- 0L
    native.progress <- .np_nomad_native_progress_begin(
      nmulti = native.nmulti,
      baseline_degree = degree.search$start.degree,
      best_record = NULL
    )
    on.exit(.np_nomad_native_progress_abort(native.progress), add = TRUE)

    run_native_restart <- function(start, restart.index, remin = FALSE) {
      native.restart.degree <- if (ndeg > 0L) {
        as.integer(round(start[bwdim + seq_len(ndeg)]))
      } else {
        integer(0L)
      }
      .np_nomad_native_progress_restart(
        handle = native.progress,
        restart_index = restart.index,
        degree = native.restart.degree,
        best_record = NULL,
        eval_offset = native.callback.total
      )
      native.start <- proc.time()[3L]
      native <- npRmpiPreparedObjectiveNativeSearchConditionalDensity(
        x0 = as.numeric(start),
        bbin = as.integer(bbin),
        lb = as.double(lb),
        ub = as.double(ub),
        flat.from.point = flat.from.point,
        flat.decode.scale = flat.decode.scale,
        point.upper = native.point.upper,
        max.eval = native.max.eval,
        random.seed = random.seed,
        inner.start.count = native.inner.nmulti,
        option.names = native.option.vectors$names,
        option.values = native.option.vectors$values
      )
      native.elapsed <- proc.time()[3L] - native.start
      .np_nomad_native_status(native, "native npcdens NOMAD route")
      if (is.null(native$best_point) || any(!is.finite(native$best_point)))
        stop("native npcdens NOMAD route did not return a finite best point", call. = FALSE)

      native.degree <- as.integer(native$best_degree)
      native.objective <- as.numeric(native$objective[1L])
      raw <- .npcdensbw_prepared_raw_point(native$best_point, template, setup,
        native.degree)
      record <- list(
        restart = as.integer(restart.index),
        remin = isTRUE(remin),
        start = as.numeric(start),
        degree.start = native.restart.degree,
        elapsed = native.elapsed,
        status = "ok",
        message = as.character(native$message[1L]),
        objective = as.numeric(raw[[1L]]),
        bbe = as.numeric(native$blackbox_evaluations[1L]),
        iterations = as.numeric(native$iterations[1L]),
        solution = as.numeric(native$solution),
        best_point = as.numeric(native$best_point),
        best_degree = native.degree,
        best_flat_bandwidth = as.numeric(native$best_flat_bandwidth),
        native = native
      )
      list(record = record, raw.valid = .np_nn_raw_objective_valid(raw[[1L]]) &&
        .np_nn_raw_objective_valid(as.numeric(native$objective[1L])))
    }

    for (i in seq_len(nrow(native.start.matrix))) {
      result <- run_native_restart(
        start = as.numeric(native.start.matrix[i, ]),
        restart.index = i
      )
      native.i <- result$record
      native.results[[i]] <- native.i
      native.nomad.elapsed <- native.nomad.elapsed + as.numeric(native.i$elapsed[1L])
      nomad.num.feval.total <- nomad.num.feval.total + as.numeric(native.i$native$total_num.feval[1L])
      nomad.num.feval.fast.total <- nomad.num.feval.fast.total + as.numeric(native.i$native$total_num.feval.fast[1L])
      nomad.num.feval.guarded.total <- nomad.num.feval.guarded.total + as.numeric(native.i$native$total_num.feval.guarded[1L])
      native.callback.total <- native.callback.total + as.integer(native.i$native$compiled_callback_calls[1L])
      if (result$raw.valid &&
          .np_degree_better(native.i$objective, native.best.objective, direction = "max")) {
        native.best.objective <- native.i$objective
        native.best.index <- i
      }
    }
    if (!is.finite(native.best.index) &&
        all(c(template[["ybw"]], template[["xbw"]]) == 0) &&
        template$type %in% c("generalized_nn", "adaptive_nn") &&
        length(setup$cont_flat) > 0L) {
      incumbent <- vapply(native.results, function(z) as.numeric(z$native$objective[1L]), numeric(1L))
      incumbent[!is.finite(incumbent)] <- -Inf
      incumbent.index <- if (any(is.finite(incumbent))) which.max(incumbent) else 1L
      recovery.raw.eval <- function(point) {
        degree <- .np_degree_clip_to_grid(
          as.integer(round(point[bwdim + seq_len(ndeg)])), degree.search$candidates)
        out <- .npcdensbw_prepared_raw_point(point, template, setup, degree)
        nomad.num.feval.total <<- nomad.num.feval.total + out[[2L]]
        nomad.num.feval.fast.total <<- nomad.num.feval.fast.total + out[[3L]]
        nomad.num.feval.guarded.total <<- nomad.num.feval.guarded.total + out[[4L]]
        out[[1L]]
      }
      # Conditional NN objectives use the deleted-sample ordinary domain for
      # both X and Y; GNN CVLS now shares the n-2 cap with CVML and ANN.
      ordinary.cap <- setup$nobs - 2L
      recovery <- .np_nn_find_raw_valid_start(
        point = native.results[[incumbent.index]]$best_point,
        nn.indices = seq_along(setup$cont_flat),
        caps = rep.int(ordinary.cap, length(setup$cont_flat)),
        raw.eval = recovery.raw.eval,
        incumbent.caps = setup$nobs - 1L)
      if (isTRUE(recovery$found)) {
        native.start.matrix <- rbind(native.start.matrix, recovery$point)
        recovery.index <- nrow(native.start.matrix)
        result <- run_native_restart(recovery$point, recovery.index)
        native.recovery <- result$record
        native.recovery$recovery <- TRUE
        native.recovery$recovery_witness <- recovery
        native.results[[recovery.index]] <- native.recovery
        native.nomad.elapsed <- native.nomad.elapsed + native.recovery$elapsed
        nomad.num.feval.total <- nomad.num.feval.total + native.recovery$native$total_num.feval
        nomad.num.feval.fast.total <- nomad.num.feval.fast.total + native.recovery$native$total_num.feval.fast
        nomad.num.feval.guarded.total <- nomad.num.feval.guarded.total + native.recovery$native$total_num.feval.guarded
        native.callback.total <- native.callback.total + native.recovery$native$compiled_callback_calls
        if (result$raw.valid) {
          native.best.objective <- native.recovery$objective
          native.best.index <- recovery.index
        }
      }
    }
    if (!is.finite(native.best.index))
      return(.npRmpi_nomad_collective_failure(
        "native npcdens NOMAD degree-search route did not return a raw-valid solution", rank))

    if (isTRUE(remin)) {
      remin.index <- length(native.results) + 1L
      remin.start <- as.numeric(native.results[[native.best.index]]$best_point)
      result <- run_native_restart(
        start = remin.start,
        restart.index = remin.index,
        remin = TRUE
      )
      native.remin <- result$record
      native.results[[remin.index]] <- native.remin
      native.nomad.elapsed <- native.nomad.elapsed + as.numeric(native.remin$elapsed[1L])
      nomad.num.feval.total <- nomad.num.feval.total + as.numeric(native.remin$native$total_num.feval[1L])
      nomad.num.feval.fast.total <- nomad.num.feval.fast.total + as.numeric(native.remin$native$total_num.feval.fast[1L])
      nomad.num.feval.guarded.total <- nomad.num.feval.guarded.total + as.numeric(native.remin$native$total_num.feval.guarded[1L])
      native.callback.total <- native.callback.total + as.integer(native.remin$native$compiled_callback_calls[1L])
      if (result$raw.valid &&
          .np_degree_better(native.remin$objective, native.best.objective, direction = "max")) {
        native.best.objective <- native.remin$objective
        native.best.index <- remin.index
      }
    }

    destroy_prepared()
    native.best <- native.results[[native.best.index]]
    native <- native.best$native
    native.degree <- as.integer(native.best$best_degree)
    native.objective <- as.numeric(native.best$objective[1L])
    native.record <- list(
      eval_id = as.integer(native$compiled_callback_calls[1L]),
      degree = native.degree,
      objective = native.objective,
      status = "ok",
      cached = FALSE,
      message = as.character(native$message[1L]),
      elapsed = native.best$elapsed,
      num.feval = as.numeric(native$best_num.feval[1L]),
      num.feval.fast = as.numeric(native$best_num.feval.fast[1L]),
      num.feval.guarded = as.numeric(native$best_num.feval.guarded[1L])
    )
    .np_nomad_native_progress_end(
      handle = native.progress,
      degree = native.record$degree,
      best_record = native.record
    )
    search.result <- list(
      baseline = native.baseline.record,
      best = native.record,
      best_point = as.numeric(native.best$best_point),
      best_payload = NULL,
      completed = TRUE,
      certified = FALSE,
      interrupted = FALSE,
      method = search.engine.used,
      direction = "max",
      restart.results = native.results,
      restart.starts = lapply(seq_len(nrow(native.start.matrix)), function(i) as.numeric(native.start.matrix[i, ])),
      best.restart = native.best.index,
      n.unique = if (is.finite(native.callback.total)) as.integer(native.callback.total + 1L) else NA_integer_,
      n.visits = if (is.finite(native.callback.total)) as.integer(native.callback.total + 1L) else NA_integer_,
      n.cached = 0L,
      grid.size = NA_integer_,
      nomad.time = native.nomad.elapsed,
      powell.time = NA_real_,
      nomad.remin = isTRUE(remin),
      nomad.remin.index = if (any(vapply(native.results, function(x) isTRUE(x$remin), logical(1L)))) {
        which(vapply(native.results, function(x) isTRUE(x$remin), logical(1L)))[1L]
      } else {
        NA_integer_
      },
      nomad.remin.roundtrip = NULL,
      num.feval.total = nomad.num.feval.total,
      num.feval.fast.total = nomad.num.feval.fast.total,
      num.feval.guarded.total = nomad.num.feval.guarded.total,
      native.diagnostics = list(
        raw.point = as.numeric(native.best$best_point),
        degree = native.degree,
        flat.bandwidth = as.numeric(native.best$best_flat_bandwidth),
        objective = native.objective,
        official.solution = as.numeric(native.best$solution),
        official.objective = as.numeric(native$official_objective[1L]),
        compiled.callback.count = as.integer(native$compiled_callback_calls[1L]),
        compiled.callback.failures = as.integer(native$compiled_callback_failures[1L]),
        crs.callback.evaluations = as.integer(native$crs_callback_evaluations[1L]),
        blackbox.evaluations = as.integer(native$blackbox_evaluations[1L]),
        cache.hits = as.integer(native$cache_hits[1L]),
        cache.size = as.integer(native$cache_size[1L]),
        total.evaluations = as.integer(native$total_evaluations[1L]),
        iterations = as.integer(native$iterations[1L])
      )
    )
  } else {
    search.result <- .np_nomad_search(
      engine = search.engine.used,
      baseline_record = NULL,
      start_degree = degree.search$start.degree,
      x0 = x0,
      bbin = bbin,
      lb = lb,
      ub = ub,
      eval_fun = eval_fun,
      build_payload = function(point, best_record, solution, interrupted) {
        list(
          payload = NULL,
          objective = as.numeric(best_record$objective),
          powell.time = NA_real_
        )
      },
      direction = "max",
      objective_name = "fval",
      nmulti = nomad.nmulti,
      nomad.inner.nmulti = nomad.inner.nmulti,
      random.seed = random.seed,
      progress_state = external.progress,
      manage_progress_lifecycle = is.null(external.progress),
      bind_bandwidth_runtime = !is.null(external.progress),
      handoff_before_build = identical(degree.search$engine, "nomad+powell"),
      remin = isTRUE(remin),
      start.lower = c(native.start.bounds$lower, degree.search$lower),
      start.upper = c(native.start.bounds$upper, degree.search$upper),
      degree_spec = list(
        initial = degree.search$start.degree,
        lower = degree.search$lower,
        upper = degree.search$upper,
        basis = degree.search$basis,
        nobs = degree.search$nobs,
        user_supplied = degree.search$start.user
      )
    )
  }
  if (!identical(search.engine.used, degree.search$engine)) {
    search.result$method <- degree.search$engine
  }

  if (!is.null(xdat) &&
      !is.null(ydat) &&
      !is.null(reg.args) &&
      !is.null(opt.args) &&
      !is.null(direct.meta.context) &&
      !is.null(search.result$best_point) &&
      !is.null(search.result$best)) {
    best.solution <- NULL
    if (!is.null(search.result$best.restart) &&
        is.finite(search.result$best.restart) &&
        length(search.result$restart.results) >= as.integer(search.result$best.restart)) {
      best.solution <- search.result$restart.results[[as.integer(search.result$best.restart)]]
    }

    build_prepared_payload <- function(point, best_record, solution, interrupted) {
      point <- as.numeric(point)
      degree <- as.integer(best_record$degree)
      bw_vec <- .npcdensbw_nomad_point_to_bw(point[seq_len(bwdim)], template = template, setup = setup)
      powell.elapsed <- NA_real_
      direct.objective <- .np_nn_certify_raw_point(
        point = point, raw.eval = raw_eval_fun,
        owner = "native npcdens NOMAD degree-search route")

      build_direct_payload <- function() {
        final.reg.args <- reg.args
        final.reg.args$regtype <- "lp"
        final.reg.args$pregtype <- "Local-Polynomial"
        final.reg.args$degree <- degree
        final.reg.args$bernstein.basis <- degree.search$bernstein.basis
        final.reg.args$regtype.engine <- "lp"
        final.reg.args$degree.engine <- degree
        final.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis

        payload <- .npcdensbw_build_conbandwidth(
          xdat = xdat,
          ydat = ydat,
          bws = bw_vec,
          bandwidth.compute = FALSE,
          reg.args = final.reg.args
        )
        payload$nconfac <- direct.meta.context$nconfac
        payload$ncatfac <- direct.meta.context$ncatfac
        payload$sdev <- direct.meta.context$sdev
        payload <- .np_refresh_xy_bandwidth_metadata(payload)
        payload$method <- if (!is.null(payload$method) && length(payload$method)) {
          as.character(payload$method[1L])
        } else if (!is.null(reg.args$bwmethod) && length(reg.args$bwmethod)) {
          as.character(reg.args$bwmethod[1L])
        } else {
          "cv.ml"
        }
        payload$pmethod <- bwmToPrint(payload$method)
        payload$fval <- direct.objective
        payload$ifval <- NA_real_
        payload$num.feval <- as.numeric(nomad.num.feval.total)
        payload$num.feval.fast <- as.numeric(nomad.num.feval.fast.total)
        payload$num.feval.guarded <- if (identical(as.character(payload$method)[1L], "cv.ml")) as.numeric(nomad.num.feval.guarded.total) else NA_real_
        payload$fval.history <- NA_real_
        payload$eval.history <- NA_real_
        payload$invalid.history <- NA_real_
        payload$timing <- NA_real_
        payload$total.time <- NA_real_
        payload
      }

      direct.payload <- build_direct_payload()
      if (is.null(direct.payload$timing.profile) && is.list(best_record$timing.profile))
        direct.payload$timing.profile <- best_record$timing.profile

      if (identical(degree.search$engine, "nomad+powell")) {
        hot.reg.args <- reg.args
        hot.reg.args$regtype <- "lp"
        hot.reg.args$pregtype <- "Local-Polynomial"
        hot.reg.args$degree <- degree
        hot.reg.args$bernstein.basis <- degree.search$bernstein.basis
        hot.reg.args$regtype.engine <- "lp"
        hot.reg.args$degree.engine <- degree
        hot.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis
        hot.opt.args <- .np_nomad_powell_hotstart_opt_args(
          opt.args,
          strategy = "disable_multistart",
          remin = isTRUE(opt.args$powell.remin)
        )
        powell.start <- proc.time()[3L]
        hot.payload <- .np_nomad_with_powell_progress(
          degree = degree,
          best_record = best_record,
          expr = .npcdensbw_run_fixed_degree_collective(
            xdat = xdat,
            ydat = ydat,
            bws = bw_vec,
            reg.args = hot.reg.args,
            opt.args = hot.opt.args
          )
        )
        powell.elapsed <- proc.time()[3L] - powell.start
        direct.payload$num.feval <- as.numeric(direct.payload$num.feval[1L]) + as.numeric(hot.payload$num.feval[1L])
        direct.payload$num.feval.fast <- as.numeric(direct.payload$num.feval.fast[1L]) + as.numeric(hot.payload$num.feval.fast[1L])
        direct.payload$num.feval.guarded <- if (identical(as.character(direct.payload$method)[1L], "cv.ml")) {
          .npcdensbw_count_or_zero(direct.payload$num.feval.guarded) +
            .npcdensbw_count_or_zero(hot.payload$num.feval.guarded)
        } else {
          NA_real_
        }
        hot.payload$num.feval <- direct.payload$num.feval
        hot.payload$num.feval.fast <- direct.payload$num.feval.fast
        hot.payload$num.feval.guarded <- direct.payload$num.feval.guarded
        if (!is.null(hot.payload$method) && length(hot.payload$method))
          hot.payload$pmethod <- bwmToPrint(as.character(hot.payload$method[1L]))
        hot.objective <- .npcdensbw_certify_raw_bandwidth(
          bws = hot.payload, xdat = xdat, ydat = ydat, opt.args = opt.args,
          owner = "npcdens NOMAD+Powell degree handoff"
        )
        if (
            .np_degree_better(hot.objective, direct.objective, direction = "max")) {
          return(list(payload = hot.payload, objective = hot.objective, powell.time = powell.elapsed))
        }
      }

      list(payload = direct.payload, objective = direct.objective, powell.time = powell.elapsed)
    }

    payload.result <- tryCatch(build_prepared_payload(
      point = search.result$best_point,
      best_record = search.result$best,
      solution = best.solution,
      interrupted = !isTRUE(search.result$completed)
    ), np_nn_candidate_invalid = function(e) e)
    if (inherits(payload.result, "np_nn_candidate_invalid"))
      return(.npRmpi_nomad_collective_failure(conditionMessage(payload.result), rank))
    if (is.list(payload.result) && !is.null(payload.result$payload)) {
      search.result$best_payload <- payload.result$payload
      if (isTRUE(getOption("npRmpi.developer.native.nomad.diagnostics", FALSE)) &&
          !is.null(search.result$native.diagnostics)) {
        attr(search.result$best_payload, "native.nomad.diagnostics") <- search.result$native.diagnostics
      }
      if (!is.null(payload.result$powell.time))
        search.result$powell.time <- as.numeric(payload.result$powell.time[1L])
      if (!is.null(payload.result$objective) &&
          .np_degree_better(payload.result$objective, search.result$best$objective, direction = "max")) {
        search.result$best$objective <- as.numeric(payload.result$objective[1L])
      }
    }
  }

  if (is.null(search.result$best_payload))
    search.result$best_payload <- NULL
  if (is.null(search.result$powell.time))
    search.result$powell.time <- NA_real_
  if (is.null(search.result$optim.time) ||
      !is.finite(as.numeric(search.result$optim.time[1L]))) {
    timing.parts <- as.numeric(c(search.result$nomad.time, search.result$powell.time))
    timing.parts <- timing.parts[is.finite(timing.parts)]
    search.result$optim.time <- if (length(timing.parts)) sum(timing.parts) else NA_real_
  }
  search.result$num.feval.total <- as.numeric(nomad.num.feval.total)
  search.result$num.feval.fast.total <- as.numeric(nomad.num.feval.fast.total)
  search.result$num.feval.guarded.total <- as.numeric(nomad.num.feval.guarded.total)
  search.result
}

.npcdensbw_run_fixed_degree_mads <- function(xdat,
                                             ydat,
                                             bws,
                                             reg.args,
                                             opt.args,
                                             bwsolver = c("mads", "mads+powell")) {
  bwsolver <- npValidateBwsolver(bwsolver)
  opt.value <- function(name, default = NULL) {
    if (!is.null(opt.args[[name]])) opt.args[[name]] else default
  }

  template <- .npcdensbw_build_conbandwidth(
    xdat = xdat,
    ydat = ydat,
    bws = bws,
    bandwidth.compute = identical(reg.args$cxkertype, "beta") ||
      identical(reg.args$cykertype, "beta"),
    reg.args = reg.args
  )
  if (!(template$type %in% c("fixed", "generalized_nn", "adaptive_nn")))
    stop("bwsolver='mads' requires bwtype='fixed', 'generalized_nn', or 'adaptive_nn'")

  .np_beta_cvls_search_admission(
    template, ydat, npGetScaleFactorSearchLower(template), automatic = TRUE,
    conditional = TRUE, companion = xdat, where = "npcdensbw"
  )

  setup <- .npcdensbw_nomad_bw_setup(
    xdat = xdat,
    ydat = ydat,
    template = template,
    allow.extended.nn = TRUE
  )
  setup$nobs <- nrow(toFrame(xdat))
  bwdim <- length(setup$cont_flat) + length(setup$cat_flat)
  bounds <- .npcdensbw_nomad_bw_bounds(template = template, setup = setup)
  point.start <- {
    raw <- c(template$ybw, template$xbw)
    if (all(raw == 0)) NULL else .npcdensbw_nomad_bw_to_point(raw, template = template, setup = setup)
  }
  x0 <- .npcdensbw_nomad_complete_bw_start_point(
    point = point.start,
    bounds = bounds,
    template = template
  )
  objective.direction <- "max"
  mads.num.feval.total <- 0
  mads.num.feval.fast.total <- 0
  mads.num.feval.guarded.total <- 0

  eval_fun <- function(point) {
    bw_vec <- .npcdensbw_nomad_point_to_bw(point[seq_len(bwdim)], template = template, setup = setup)
    tbw <- .npcdensbw_build_conbandwidth(
      xdat = xdat,
      ydat = ydat,
      bws = bw_vec,
      bandwidth.compute = FALSE,
      reg.args = reg.args
    )
    out <- .npcdensbw_eval_only(
      xdat = xdat,
      ydat = ydat,
      bws = tbw,
      invalid.penalty = opt.value("invalid.penalty", "baseline"),
      penalty.multiplier = opt.value("penalty.multiplier", 10)
    )
    mads.num.feval.total <<- mads.num.feval.total + as.numeric(out$num.feval[1L])
    mads.num.feval.fast.total <<- mads.num.feval.fast.total + as.numeric(out$num.feval.fast[1L])
    mads.num.feval.guarded.total <<- mads.num.feval.guarded.total + .npcdensbw_count_or_zero(out$num.feval.guarded)

    list(
      objective = out$objective,
      degree = integer(0L),
      num.feval = out$num.feval
    )
  }

  raw_eval_fun <- function(point) {
    bw_vec <- .npcdensbw_nomad_point_to_bw(
      point[seq_len(bwdim)], template = template, setup = setup)
    tbw <- .npcdensbw_build_conbandwidth(xdat = xdat, ydat = ydat,
      bws = bw_vec, bandwidth.compute = FALSE, reg.args = reg.args)
    out <- .npcdensbw_eval_only(xdat = xdat, ydat = ydat, bws = tbw,
      invalid.penalty = "dbmax",
      penalty.multiplier = opt.value("penalty.multiplier", 10))
    as.numeric(out$objective[1L])
  }

  build_payload <- function(point, best_record, solution, interrupted) {
    direct.objective <- .np_nn_certify_raw_point(
      point = point[seq_len(bwdim)], raw.eval = raw_eval_fun,
      owner = "native npcdens fixed-degree NOMAD route")
    bw_vec <- .npcdensbw_nomad_point_to_bw(point[seq_len(bwdim)], template = template, setup = setup)
    final.tbw <- .npcdensbw_build_conbandwidth(
      xdat = xdat,
      ydat = ydat,
      bws = bw_vec,
      bandwidth.compute = FALSE,
      reg.args = reg.args
    )
    final.tbw$fval <- direct.objective
    final.tbw$ifval <- NA_real_
    final.tbw$num.feval <- as.numeric(mads.num.feval.total)
    final.tbw$num.feval.fast <- as.numeric(mads.num.feval.fast.total)
    final.tbw$num.feval.guarded <- if (identical(as.character(final.tbw$method)[1L], "cv.ml")) {
      as.numeric(mads.num.feval.guarded.total)
    } else {
      NA_real_
    }
    final.tbw$fval.history <- direct.objective
    final.tbw$eval.history <- if (!is.null(solution$bbe)) rep(1, max(1L, as.integer(solution$bbe))) else 1
    final.tbw$invalid.history <- 0
    final.tbw$timing <- NA_real_
    final.tbw$total.time <- NA_real_
    direct.payload <- npcdensbw.conbandwidth(
      xdat = xdat,
      ydat = ydat,
      bws = final.tbw,
      bandwidth.compute = FALSE
    )
    direct.payload$num.feval <- as.numeric(mads.num.feval.total)
    direct.payload$num.feval.fast <- as.numeric(mads.num.feval.fast.total)
    direct.payload$num.feval.guarded <- final.tbw$num.feval.guarded
    powell.elapsed <- NA_real_

    if (identical(bwsolver, "mads+powell")) {
      hot.opt.args <- .np_nomad_powell_hotstart_opt_args(
        opt.args,
        strategy = "disable_multistart",
        remin = isTRUE(opt.args$powell.remin)
      )
      hot.start <- proc.time()[3L]
      hot.payload <- .np_nomad_with_powell_progress(
        degree = best_record$degree,
        best_record = best_record,
        expr = local({
          .npcdensbw_run_fixed_degree(
            xdat = xdat,
            ydat = ydat,
            bws = bw_vec,
            reg.args = reg.args,
            opt.args = hot.opt.args
          )
        })
      )
      powell.elapsed <- proc.time()[3L] - hot.start
      direct.payload$num.feval <- as.numeric(direct.payload$num.feval[1L]) + as.numeric(hot.payload$num.feval[1L])
      direct.payload$num.feval.fast <- as.numeric(direct.payload$num.feval.fast[1L]) + as.numeric(hot.payload$num.feval.fast[1L])
      direct.payload$num.feval.guarded <- if (identical(as.character(direct.payload$method)[1L], "cv.ml")) {
        .npcdensbw_count_or_zero(direct.payload$num.feval.guarded) +
          .npcdensbw_count_or_zero(hot.payload$num.feval.guarded)
      } else {
        NA_real_
      }
      hot.payload$num.feval <- direct.payload$num.feval
      hot.payload$num.feval.fast <- direct.payload$num.feval.fast
      hot.payload$num.feval.guarded <- direct.payload$num.feval.guarded
      hot.objective <- .npcdensbw_certify_raw_bandwidth(
        bws = hot.payload, xdat = xdat, ydat = ydat, opt.args = opt.args,
        owner = "npcdens MADS+Powell handoff"
      )
      if (
          .np_degree_better(hot.objective, direct.objective, direction = objective.direction))
        return(list(payload = hot.payload, objective = hot.objective, powell.time = powell.elapsed))
    }

    list(payload = direct.payload, objective = direct.objective, powell.time = powell.elapsed)
  }

  native.start.bounds <- .np_nomad_bw_restart_start_bounds(
    bounds = bounds,
    setup = setup,
    opt.value = opt.value,
    where = "npcdensbw"
  )
  if (is.null(point.start)) {
    x0 <- .npcdensbw_nomad_complete_bw_start_point(
      point = NULL,
      bounds = bounds,
      template = template,
      initial = native.start.bounds$initial,
      where = "npcdensbw"
    )
  }

  if (.npcdensbw_fixed_native_target(template, reg.args, bwsolver)) {
    .npcdensbw_prepared_native_require_crs()
    npObjectiveCacheEnabled()
    ## Preparation, raw evaluation and destruction share the native comm1
    ## lifecycle for every admitted degree and bandwidth type, including LC.
    active.pool <- .npRmpi_has_active_slave_pool(comm = 1L) &&
      !isTRUE(getOption("npRmpi.local.regression.mode", FALSE))
    called.from.bcast <- isTRUE(.npRmpi_autodispatch_called_from_bcast())
    if (active.pool && !called.from.bcast)
      .npRmpi_sync_prepared_search_options(comm = 1L)

    native.nmulti <- npValidateNmulti(
      opt.value("nmulti", npDefaultNmulti(dim(ydat)[2L] + dim(xdat)[2L]))
    )
    native.inner.nmulti <- npValidateNonNegativeInteger(
      opt.value("mads.nmulti", opt.value("nomad.nmulti", 0L)),
      "nomad.nmulti"
    )
    native.inner.nmulti <- as.integer(native.inner.nmulti[1L])

    native.random.seed <- opt.value("random.seed", 42L)
    native.nomad.opts <- .np_nomad_prepare_solver_opts(
      random.seed = native.random.seed,
      nomad.opts = opt.value("nomad.opts", list()),
      geometry.policy = "user-only",
      where = "npcdensbw native NOMAD source geometry"
    )
    native.option.vectors <- .npcdensbw_prepared_native_option_vectors(native.nomad.opts)
    flat.from.point <- .npcdensbw_prepared_native_flat_map(template, setup)
    flat.decode.scale <- .npcdensbw_prepared_native_decode_scale(
      template = template,
      setup = setup,
      flat.from.point = flat.from.point
    )
    native.cont.upper <- if (identical(as.character(template$type)[1L], "fixed")) {
      rep.int(Inf, length(setup$cont_flat))
    } else if (!is.null(setup$cont_extendednn_upper) &&
               length(setup$cont_extendednn_upper) == length(setup$cont_flat)) {
      pmax(1, as.double(setup$cont_extendednn_upper))
    } else if (!is.null(setup$nobs)) {
      rep.int(max(1L, as.integer(setup$nobs) - 1L), length(setup$cont_flat))
    } else {
      rep.int(Inf, length(setup$cont_flat))
    }
    native.point.upper <- c(native.cont.upper, rep.int(Inf, length(setup$cat_flat)))
    native.start.matrix <- .np_nomad_build_starts(
      x0 = x0,
      bbin = bounds$bbin,
      lb = bounds$lower,
      ub = bounds$upper,
      nmulti = native.nmulti,
      random.seed = native.random.seed,
      degree_spec = NULL,
      start.lower = native.start.bounds$lower,
      start.upper = native.start.bounds$upper
    )
    start.bw <- .npcdensbw_nomad_point_to_bw(x0[seq_len(bwdim)], template = template, setup = setup)
    native.prep <- .npcdensbw_prepared_prepare_args(
      xdat = xdat,
      ydat = ydat,
      bws = template,
      start.bw = start.bw,
      invalid.penalty = opt.value("invalid.penalty", "baseline"),
      penalty.multiplier = opt.value("penalty.multiplier", 10)
    )

    prep.call <- substitute(
      get("npRmpiPreparedObjectivePrepareConditionalDensity", envir = asNamespace("npRmpi"), inherits = FALSE)(
        CUNO,
        CORD,
        CCON,
        UUNO,
        UORD,
        UCON,
        MYSD,
        MYOPTI,
        MYOPTD,
        RBW,
        PENALTYMODE,
        PENALTYMULT,
        DEGREE,
        BERNSTEIN,
        BASIS,
        REGTYPE,
        CXKERLB,
        CXKERUB,
        CYKERLB,
        CYKERUB,
        DECLAREDSUPPORT
      ),
      list(
        CUNO = native.prep$c.uno,
        CORD = native.prep$c.ord,
        CCON = native.prep$c.con,
        UUNO = native.prep$u.uno,
        UORD = native.prep$u.ord,
        UCON = native.prep$u.con,
        MYSD = native.prep$mysd,
        MYOPTI = native.prep$myopti,
        MYOPTD = native.prep$myoptd,
        RBW = native.prep$rbw,
        PENALTYMODE = native.prep$penalty_mode,
        PENALTYMULT = native.prep$penalty_multiplier,
        DEGREE = native.prep$degree,
        BERNSTEIN = native.prep$bernstein,
        BASIS = native.prep$basis,
        REGTYPE = native.prep$regtype,
        CXKERLB = native.prep$cxkerlb,
        CXKERUB = native.prep$cxkerub,
        CYKERLB = native.prep$cykerlb,
        CYKERUB = native.prep$cykerub,
        DECLAREDSUPPORT = native.prep$declared.support
      )
    )
    prepared <- if (active.pool && !called.from.bcast) {
      .npRmpi_bcast_cmd_expr(prep.call, comm = 1L, caller.execute = TRUE)
    } else {
      eval(prep.call, envir = environment())
    }
    if (!isTRUE(prepared))
      stop("failed to prepare native npcdens fixed-degree route", call. = FALSE)
    prepared.active <- TRUE
    destroy_prepared <- function() {
      clear.call <- quote(
        get("npRmpiPreparedObjectiveDestroyConditionalDensity", envir = asNamespace("npRmpi"), inherits = FALSE)()
      )
      if (active.pool && !called.from.bcast) {
        .npRmpi_bcast_cmd_expr(clear.call, comm = 1L, caller.execute = TRUE)
      } else {
        eval(clear.call, envir = environment())
      }
      invisible(NULL)
    }
    on.exit({
      if (isTRUE(prepared.active))
        destroy_prepared()
    }, add = TRUE)

    native.results <- vector("list", nrow(native.start.matrix))
    native.best.index <- NA_integer_
    native.best.objective <- -Inf
    native.nomad.elapsed <- 0
    native.num.feval.total <- 0
    native.num.feval.fast.total <- 0
    native.num.feval.guarded.total <- 0

    run_native_restart <- function(start, restart.index, remin = FALSE) {
      native.start <- proc.time()[3L]
      native.call <- substitute(
        local({
          native <- get("npRmpiPreparedObjectiveFixedNativeSearchConditionalDensity", envir = asNamespace("npRmpi"), inherits = FALSE)(
            X0,
            BBIN,
            LB,
            UB,
            FLATFROM,
            PUPPER,
            MAXEVAL,
            RSEED,
            INNERSTART,
            ONAMES,
            OVALUES,
            FLATSCALE
          )
          raw <- if (!is.null(native$best_point) && all(is.finite(native$best_point))) {
            get("npRmpiPreparedObjectiveEvalConditionalDensityRaw",
              envir = asNamespace("npRmpi"), inherits = FALSE)(
                native$best_flat_bandwidth, DEGREE)
          } else {
            c(NA_real_, 0, 0, 0)
          }
          list(native = native, raw = raw)
        }),
        list(
          X0 = as.numeric(start),
          BBIN = as.integer(bounds$bbin),
          LB = as.double(bounds$lower),
          UB = as.double(bounds$upper),
          FLATFROM = as.integer(flat.from.point),
          PUPPER = as.double(native.point.upper),
          MAXEVAL = 0L,
          RSEED = as.integer(native.random.seed),
          INNERSTART = as.integer(native.inner.nmulti),
          ONAMES = as.character(native.option.vectors$names),
          OVALUES = as.character(native.option.vectors$values),
          FLATSCALE = as.double(flat.decode.scale),
          DEGREE = as.integer(native.prep$degree)
        )
      )
      evaluated <- if (active.pool && !called.from.bcast) {
        .npRmpi_bcast_cmd_expr(native.call, comm = 1L, caller.execute = TRUE)
      } else {
        eval(native.call, envir = environment())
      }
      native <- evaluated$native
      raw <- evaluated$raw
      native.elapsed <- proc.time()[3L] - native.start
      .np_nomad_native_status(native, "native npcdens fixed-degree NOMAD route")
      if (is.null(native$best_point) || any(!is.finite(native$best_point)))
        stop("native npcdens fixed-degree NOMAD route did not return a finite best point", call. = FALSE)
      record <- list(
        restart = as.integer(restart.index),
        remin = isTRUE(remin),
        start = as.numeric(start),
        elapsed = native.elapsed,
        status = "ok",
        message = as.character(native$message[1L]),
        objective = as.numeric(raw[[1L]]),
        bbe = as.numeric(native$blackbox_evaluations[1L]),
        iterations = as.numeric(native$iterations[1L]),
        solution = as.numeric(native$solution),
        best_point = as.numeric(native$best_point),
        best_flat_bandwidth = as.numeric(native$best_flat_bandwidth),
        native = native
      )
      list(record = record, raw.valid = .np_nn_raw_objective_valid(raw[[1L]]) &&
        .np_nn_raw_objective_valid(as.numeric(native$objective[1L])))
    }

    for (i in seq_len(nrow(native.start.matrix))) {
      result <- run_native_restart(
        start = as.numeric(native.start.matrix[i, ]),
        restart.index = i
      )
      native.i <- result$record
      native.results[[i]] <- native.i
      native.nomad.elapsed <- native.nomad.elapsed + as.numeric(native.i$elapsed[1L])
      native.num.feval.total <- native.num.feval.total + as.numeric(native.i$native$total_num.feval[1L])
      native.num.feval.fast.total <- native.num.feval.fast.total + as.numeric(native.i$native$total_num.feval.fast[1L])
      native.num.feval.guarded.total <- native.num.feval.guarded.total + as.numeric(native.i$native$total_num.feval.guarded[1L])
      if (result$raw.valid &&
          .np_degree_better(native.i$objective, native.best.objective, direction = objective.direction)) {
        native.best.objective <- native.i$objective
        native.best.index <- i
      }
    }
    if (!is.finite(native.best.index) && is.null(point.start) &&
        template$type %in% c("generalized_nn", "adaptive_nn") &&
        length(setup$cont_flat) > 0L) {
      incumbent <- vapply(native.results, function(z) as.numeric(z$native$objective[1L]), numeric(1L))
      incumbent[!is.finite(incumbent)] <- -Inf
      incumbent.index <- if (any(is.finite(incumbent))) which.max(incumbent) else 1L
      recovery.raw.eval <- function(point) {
        out <- .npcdensbw_prepared_raw_point(point, template, setup,
          native.prep$degree, broadcast = active.pool && !called.from.bcast)
        .np_progress_bandwidth_activity_step()
        native.num.feval.total <<- native.num.feval.total + out[[2L]]
        native.num.feval.fast.total <<- native.num.feval.fast.total + out[[3L]]
        native.num.feval.guarded.total <<- native.num.feval.guarded.total + out[[4L]]
        out[[1L]]
      }
      # Keep automatic recovery inside the same deleted-sample native domain.
      ordinary.cap <- setup$nobs - 2L
      recovery <- .np_nn_find_raw_valid_start(
        point = native.results[[incumbent.index]]$best_point,
        nn.indices = seq_along(setup$cont_flat),
        caps = rep.int(ordinary.cap, length(setup$cont_flat)),
        raw.eval = recovery.raw.eval,
        incumbent.caps = setup$nobs - 1L)
      if (isTRUE(recovery$found)) {
        .np_progress_bandwidth_activity_step(force = TRUE)
        native.start.matrix <- rbind(native.start.matrix, recovery$point)
        recovery.index <- nrow(native.start.matrix)
        result <- run_native_restart(recovery$point, recovery.index)
        native.recovery <- result$record
        native.recovery$recovery <- TRUE
        native.recovery$recovery_witness <- recovery
        native.results[[recovery.index]] <- native.recovery
        native.nomad.elapsed <- native.nomad.elapsed + native.recovery$elapsed
        native.num.feval.total <- native.num.feval.total + native.recovery$native$total_num.feval
        native.num.feval.fast.total <- native.num.feval.fast.total + native.recovery$native$total_num.feval.fast
        native.num.feval.guarded.total <- native.num.feval.guarded.total + native.recovery$native$total_num.feval.guarded
        if (result$raw.valid) {
          native.best.objective <- native.recovery$objective
          native.best.index <- recovery.index
        }
      }
    }
    if (!is.finite(native.best.index))
      return(.npRmpi_nomad_collective_failure(
        "native npcdens fixed-degree NOMAD route did not return a raw-valid solution",
        as.integer(mpi.comm.rank(1L))))

    if (isTRUE(opt.args$nomad.remin)) {
      remin.index <- length(native.results) + 1L
      result <- run_native_restart(
        start = as.numeric(native.results[[native.best.index]]$best_point),
        restart.index = remin.index,
        remin = TRUE
      )
      native.remin <- result$record
      native.results[[remin.index]] <- native.remin
      native.nomad.elapsed <- native.nomad.elapsed + as.numeric(native.remin$elapsed[1L])
      native.num.feval.total <- native.num.feval.total + as.numeric(native.remin$native$total_num.feval[1L])
      native.num.feval.fast.total <- native.num.feval.fast.total + as.numeric(native.remin$native$total_num.feval.fast[1L])
      native.num.feval.guarded.total <- native.num.feval.guarded.total + as.numeric(native.remin$native$total_num.feval.guarded[1L])
      if (result$raw.valid &&
          .np_degree_better(native.remin$objective, native.best.objective, direction = objective.direction)) {
        native.best.objective <- native.remin$objective
        native.best.index <- remin.index
      }
    }

    native.best <- native.results[[native.best.index]]
    native.handoff.point <- as.numeric(native.best$best_point)
    native.bw <- .npcdensbw_nomad_point_to_bw(native.handoff.point[seq_len(bwdim)], template = template, setup = setup)
    if (isTRUE(prepared.active)) {
      destroy_prepared()
      prepared.active <- FALSE
    }
    native.record <- list(
      eval_id = as.integer(native.best$native$compiled_callback_calls[1L]),
      degree = integer(0L),
      objective = as.numeric(native.best$objective[1L]),
      status = "ok",
      cached = FALSE,
      message = native.best$message,
      elapsed = native.best$elapsed,
      num.feval = as.numeric(native.best$native$best_num.feval[1L]),
      num.feval.fast = as.numeric(native.best$native$best_num.feval.fast[1L]),
      num.feval.guarded = as.numeric(native.best$native$best_num.feval.guarded[1L])
    )
    mads.num.feval.total <- native.num.feval.total
    mads.num.feval.fast.total <- native.num.feval.fast.total
    mads.num.feval.guarded.total <- native.num.feval.guarded.total
    payload.result <- build_payload(
      point = native.handoff.point,
      best_record = native.record,
      solution = native.best,
      interrupted = FALSE
    )
    search.result <- list(
      best = native.record,
      best_point = native.handoff.point,
      best_payload = payload.result$payload,
      completed = TRUE,
      method = "nomad",
      restart.results = native.results,
      restart.starts = lapply(seq_len(nrow(native.start.matrix)), function(i) as.numeric(native.start.matrix[i, ])),
      best.restart = native.best.index,
      nomad.time = native.nomad.elapsed,
      powell.time = payload.result$powell.time,
      optim.time = native.nomad.elapsed + as.numeric(payload.result$powell.time[1L]),
      nomad.remin = isTRUE(opt.args$nomad.remin),
      nomad.remin.index = if (any(vapply(native.results, function(x) isTRUE(x$remin), logical(1L)))) {
        which(vapply(native.results, function(x) isTRUE(x$remin), logical(1L)))[1L]
      } else {
        NA_integer_
      },
      nomad.remin.roundtrip = NULL,
      num.feval.total = native.num.feval.total,
      num.feval.fast.total = native.num.feval.fast.total,
      num.feval.guarded.total = native.num.feval.guarded.total,
      native.diagnostics = list(
        raw.point = native.handoff.point,
        bandwidth = native.bw,
        objective = as.numeric(native.best$objective[1L]),
        official.solution = as.numeric(native.best$solution),
        official.objective = as.numeric(native.best$native$official_objective[1L]),
        compiled.callback.count = as.integer(native.best$native$compiled_callback_calls[1L]),
        compiled.callback.failures = as.integer(native.best$native$compiled_callback_failures[1L]),
        crs.callback.evaluations = as.integer(native.best$native$crs_callback_evaluations[1L]),
        blackbox.evaluations = as.integer(native.best$native$blackbox_evaluations[1L]),
        cache.hits = as.integer(native.best$native$cache_hits[1L]),
        cache.size = as.integer(native.best$native$cache_size[1L]),
        total.evaluations = as.integer(native.best$native$total_evaluations[1L]),
        iterations = as.integer(native.best$native$iterations[1L])
      )
    )
    if (isTRUE(getOption("np.developer.native.nomad.diagnostics", FALSE)) &&
        !is.null(search.result$best_payload))
      attr(search.result$best_payload, "native.nomad.diagnostics") <- search.result$native.diagnostics
    if (!is.null(payload.result$objective) &&
        .np_degree_better(payload.result$objective, search.result$best$objective, direction = objective.direction))
      search.result$best$objective <- as.numeric(payload.result$objective[1L])
  } else {
    search.result <- .np_nomad_search(
      engine = "nomad",
      baseline_record = NULL,
      start_degree = integer(0L),
      x0 = x0,
      bbin = bounds$bbin,
      lb = bounds$lower,
      ub = bounds$upper,
      eval_fun = eval_fun,
      build_payload = build_payload,
      direction = objective.direction,
      objective_name = "fval",
      nmulti = opt.value("nmulti", npDefaultNmulti(dim(ydat)[2L] + dim(xdat)[2L])),
      nomad.inner.nmulti = opt.value("mads.nmulti", opt.value("nomad.nmulti", 0L)),
      random.seed = opt.value("random.seed", 42L),
      handoff_before_build = identical(bwsolver, "mads+powell"),
      remin = isTRUE(opt.args$nomad.remin),
      nomad.opts = opt.value("nomad.opts", list()),
      start.lower = native.start.bounds$lower,
      start.upper = native.start.bounds$upper
    )
  }
  search.result$method <- bwsolver
  out <- search.result$best_payload
  out$bwsolver <- bwsolver
  out$search.engine <- bwsolver
  out$nomad.time <- as.numeric(search.result$nomad.time[1L])
  out$powell.time <- as.numeric(search.result$powell.time[1L])
  out$total.time <- as.numeric(search.result$optim.time[1L])
  .np_attach_nomad_restart_summary(out, search.result)
}

.npcdensbw_nomad_bw_setup <- function(xdat,
                                      ydat,
                                      template,
                                      bandwidth.scale.categorical = 1e4,
                                      allow.extended.nn = FALSE) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  xmat <- toMatrix(xdat)
  ymat <- toMatrix(ydat)
  xcon <- xmat[, template$ixcon, drop = FALSE]
  ycon <- ymat[, template$iycon, drop = FALSE]
  nrow <- nrow(xmat)
  nconfac <- nrow^(-1.0 / (2.0 * template$cxkerorder + template$ncon))
  ncatfac <- nrow^(-2.0 / (2.0 * template$cxkerorder + template$ncon))

  x_offset <- length(template$ybw)
  y_cont_flat <- which(template$iycon)
  x_cont_flat <- x_offset + which(template$ixcon)
  y_uno_flat <- which(template$iyuno)
  y_ord_flat <- which(template$iyord)
  x_uno_flat <- x_offset + which(template$ixuno)
  x_ord_flat <- x_offset + which(template$ixord)

  cat_upper_one <- function(values, kernel) {
    if (identical(kernel, "aitchisonaitken")) {
      nlev <- length(unique(values))
      return((nlev - 1) / nlev)
    }
    1
  }

  cat_upper <- c(
    if (length(y_uno_flat)) vapply(which(template$iyuno), function(i) cat_upper_one(ydat[[i]], template$uykertype), numeric(1L)) else numeric(0L),
    rep.int(1, length(y_ord_flat)),
    if (length(x_uno_flat)) vapply(which(template$ixuno), function(i) cat_upper_one(xdat[[i]], template$uxkertype), numeric(1L)) else numeric(0L),
    rep.int(1, length(x_ord_flat))
  )

  cont_extendednn_upper <- if (isTRUE(allow.extended.nn)) {
    c(
      npContinuousExtendedNnNomadUpper(
        traindat = ydat,
        evaldat = ydat,
        bwtype = template$type,
        ckertype = template$cykertype,
        cont.idx = which(template$iycon)
      ),
      npContinuousExtendedNnNomadUpper(
        traindat = xdat,
        evaldat = xdat,
        bwtype = template$type,
        ckertype = template$cxkertype,
        cont.idx = which(template$ixcon)
      )
    )
  } else {
    NULL
  }

  setup <- list(
    type = template$type,
    cont_flat = c(y_cont_flat, x_cont_flat),
    cont_scale = .npConditionalNomadContScale(
      ycon = ycon,
      xcon = xcon,
      iycon = template$iycon,
      ixcon = template$ixcon,
      nconfac = nconfac,
      where = "npcdensbw"
    ),
    cat_flat = c(y_uno_flat, y_ord_flat, x_uno_flat, x_ord_flat),
    ncatfac = ncatfac,
    bandwidth.scale.categorical = bandwidth.scale.categorical,
    cat_upper = cat_upper,
    cont_extendednn_upper = cont_extendednn_upper
  )
  .npAssertConditionalNomadSetup(setup, where = "npcdensbw")
  setup
}

.npcdensbw_nomad_point_to_bw <- function(point, template, setup) {
  .npAssertConditionalNomadSetup(setup, where = "npcdensbw")
  .np_nomad_bw_point_to_storage(
    point = point,
    template = template,
    setup = setup,
    storage.length = length(template$ybw) + length(template$xbw),
    clamp.nn = TRUE
  )
}

.npcdensbw_nomad_bw_to_point <- function(bws, template, setup) {
  .npAssertConditionalNomadSetup(setup, where = "npcdensbw")
  .np_nomad_bw_storage_to_point(bws = bws, template = template, setup = setup)
}

.npcdensbw_nomad_continuous_lower_bound <- function(template) {
  npGetScaleFactorSearchLower(
    template,
    fallback = 0.1,
    argname = "template$scale.factor.search.lower"
  )
}

.npcdensbw_nomad_bw_bounds <- function(template, setup) {
  .npAssertConditionalNomadSetup(setup, where = "npcdensbw")
  .np_nomad_bw_bounds(
    template = template,
    setup = setup,
    fixed.lower = .npcdensbw_nomad_continuous_lower_bound(template),
    nn.lower = 1L,
    where = "npcdensbw"
  )
}

.npcdensbw_nomad_complete_bw_start_point <- function(point,
                                                     bounds,
                                                     template,
                                                     initial = NULL,
                                                     where = "npcdensbw") {
  .np_nomad_bw_complete_start_point(
    point = point,
    bounds = bounds,
    template = template,
    setup = NULL,
    initial = initial,
    where = where
  )
}

.npcdensbw_nomad_search <- function(xdat,
                                    ydat,
                                    bws,
                                    reg.args,
                                    opt.args,
                                    degree.search,
                                    nomad.inner.nmulti = 0L,
                                    random.seed = 42L,
                                    nomad.opts = list(),
                                    source = "explicit",
                                    reason = NULL,
                                    progress_label = NULL) {
  if (isTRUE(degree.search$verify))
    stop("automatic degree search with search.engine='nomad' does not support degree.verify")
  if (is.null(opt.args$nomad.opts) && length(nomad.opts))
    opt.args$nomad.opts <- nomad.opts

  template.reg.args <- reg.args
  template.reg.args$regtype <- "lp"
  template.reg.args$pregtype <- "Local-Polynomial"
  template.reg.args$degree <- as.integer(degree.search$start.degree)
  template.reg.args$bernstein.basis <- degree.search$bernstein.basis
  template.reg.args$regtype.engine <- "lp"
  template.reg.args$degree.engine <- as.integer(degree.search$start.degree)
  template.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis

  template <- .npcdensbw_build_conbandwidth(
    xdat = xdat,
    ydat = ydat,
    bws = bws,
    # A zero beta vector is an automatic-search placeholder, not a manual
    # bandwidth.  Use the same template-validation contract as fixed-degree
    # MADS so degree search cannot reject its own unevaluated start state.
    bandwidth.compute = identical(reg.args$cxkertype, "beta") ||
      identical(reg.args$cykertype, "beta"),
    reg.args = template.reg.args
  )

  if (!(template$type %in% c("fixed", "generalized_nn", "adaptive_nn")))
    stop("automatic degree search with search.engine='nomad' requires bwtype='fixed', 'generalized_nn', or 'adaptive_nn'")

  .np_beta_cvls_search_admission(
    template, ydat, npGetScaleFactorSearchLower(template), automatic = TRUE,
    conditional = TRUE, companion = xdat, where = "npcdensbw"
  )
  setup <- .npcdensbw_nomad_bw_setup(
    xdat = xdat,
    ydat = ydat,
    template = template,
    allow.extended.nn = TRUE
  )
  setup$nobs <- nrow(toFrame(xdat))
  bwdim <- length(setup$cont_flat) + length(setup$cat_flat)
  ndeg <- length(degree.search$start.degree)
  nomad.nmulti <- if (is.null(opt.args$nmulti)) npDefaultNmulti(dim(ydat)[2]+dim(xdat)[2]) else npValidateNmulti(opt.args$nmulti[1L])
  objective.direction <- "max"
  bw_bounds <- .npcdensbw_nomad_bw_bounds(template = template, setup = setup)
  opt.value.local <- function(name, default) {
    if (is.null(opt.args[[name]])) default else opt.args[[name]]
  }
  bw_start_bounds <- .np_nomad_bw_restart_start_bounds(
    bounds = bw_bounds,
    setup = setup,
    opt.value = opt.value.local,
    where = "npcdensbw"
  )
  point.start <- {
    raw <- c(template$ybw, template$xbw)
    if (all(raw == 0)) NULL else .npcdensbw_nomad_bw_to_point(raw, template = template, setup = setup)
  }

  x0 <- c(
    .npcdensbw_nomad_complete_bw_start_point(
      point = point.start,
      bounds = bw_bounds,
      template = template,
      initial = bw_start_bounds$initial,
      where = "npcdensbw"
    ),
    as.integer(degree.search$start.degree)
  )
  lb <- c(bw_bounds$lower, degree.search$lower)
  ub <- c(bw_bounds$upper, degree.search$upper)
  bbin <- c(bw_bounds$bbin, rep.int(1L, ndeg))
  baseline.record <- NULL
  nomad.num.feval.total <- 0
  nomad.num.feval.fast.total <- 0
  nomad.num.feval.guarded.total <- 0
  direct.meta.context <- if (is.recursive(bws) &&
                             !is.null(bws$nconfac) &&
                             !is.null(bws$ncatfac) &&
                             !is.null(bws$sdev) &&
                             !identical(bws$nconfac, NA) &&
                             !identical(bws$ncatfac, NA) &&
                             !identical(bws$sdev, NA)) {
    list(
      nconfac = bws$nconfac,
      ncatfac = bws$ncatfac,
      sdev = bws$sdev
    )
  } else {
    txmat <- toMatrix(xdat)
    tymat <- toMatrix(ydat)
    xcon <- txmat[, template$ixcon, drop = FALSE]
    ycon <- tymat[, template$iycon, drop = FALSE]
    list(
      nconfac = nrow(xdat)^(-1.0 / (2.0 * template$cxkerorder + template$ncon)),
      ncatfac = nrow(xdat)^(-2.0 / (2.0 * template$cxkerorder + template$ncon)),
      sdev = EssDee(data.frame(xcon, ycon))
    )
  }

  build_payload <- function(point, best_record, solution, interrupted) {
    point <- as.numeric(point)
    degree <- as.integer(best_record$degree)
    bw_vec <- .npcdensbw_nomad_point_to_bw(point[seq_len(bwdim)], template = template, setup = setup)
    powell.elapsed <- NA_real_

    build_direct_payload <- function() {
      final.reg.args <- reg.args
      final.reg.args$regtype <- "lp"
      final.reg.args$pregtype <- "Local-Polynomial"
      final.reg.args$degree <- degree
      final.reg.args$bernstein.basis <- degree.search$bernstein.basis
      final.reg.args$regtype.engine <- "lp"
      final.reg.args$degree.engine <- degree
      final.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis

      tbw <- .npcdensbw_build_conbandwidth(
        xdat = xdat,
        ydat = ydat,
        bws = bw_vec,
        bandwidth.compute = FALSE,
        reg.args = final.reg.args
      )
      payload <- tbw
      payload$nconfac <- direct.meta.context$nconfac
      payload$ncatfac <- direct.meta.context$ncatfac
      payload$sdev <- direct.meta.context$sdev
      payload <- .np_refresh_xy_bandwidth_metadata(payload)
      payload$method <- if (!is.null(payload$method) && length(payload$method)) {
        as.character(payload$method[1L])
      } else if (!is.null(reg.args$bwmethod) && length(reg.args$bwmethod)) {
        as.character(reg.args$bwmethod[1L])
      } else {
        "cv.ml"
      }
      payload$pmethod <- bwmToPrint(payload$method)
      payload$fval <- as.numeric(best_record$objective)
      payload$ifval <- NA_real_
      payload$num.feval <- as.numeric(nomad.num.feval.total)
      payload$num.feval.fast <- as.numeric(nomad.num.feval.fast.total)
      payload$num.feval.guarded <- if (identical(as.character(payload$method)[1L], "cv.ml")) as.numeric(nomad.num.feval.guarded.total) else NA_real_
      payload$fval.history <- NA_real_
      payload$eval.history <- NA_real_
      payload$invalid.history <- NA_real_
      payload$timing <- NA_real_
      payload$total.time <- NA_real_
      payload
    }

    direct.payload <- build_direct_payload()
    if (is.null(direct.payload$timing.profile) && is.list(best_record$timing.profile))
      direct.payload$timing.profile <- best_record$timing.profile
    direct.objective <- as.numeric(best_record$objective)

    if (identical(degree.search$engine, "nomad+powell")) {
      hot.reg.args <- reg.args
      hot.reg.args$regtype <- "lp"
      hot.reg.args$pregtype <- "Local-Polynomial"
      hot.reg.args$degree <- degree
      hot.reg.args$bernstein.basis <- degree.search$bernstein.basis
      hot.reg.args$regtype.engine <- "lp"
      hot.reg.args$degree.engine <- degree
      hot.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis
      hot.opt.args <- .np_nomad_powell_hotstart_opt_args(
        opt.args,
        strategy = "disable_multistart",
        remin = isTRUE(opt.args$powell.remin)
      )
      powell.start <- proc.time()[3L]
      hot.payload <- .np_nomad_with_powell_progress(
        degree = degree,
        best_record = best_record,
        expr = .npcdensbw_run_fixed_degree_collective(
          xdat = xdat,
          ydat = ydat,
          bws = bw_vec,
          reg.args = hot.reg.args,
          opt.args = hot.opt.args
        )
      )
      powell.elapsed <- proc.time()[3L] - powell.start
      direct.payload$num.feval <- as.numeric(direct.payload$num.feval[1L]) + as.numeric(hot.payload$num.feval[1L])
      direct.payload$num.feval.fast <- as.numeric(direct.payload$num.feval.fast[1L]) + as.numeric(hot.payload$num.feval.fast[1L])
      direct.payload$num.feval.guarded <- if (identical(as.character(direct.payload$method)[1L], "cv.ml")) {
        .npcdensbw_count_or_zero(direct.payload$num.feval.guarded) +
          .npcdensbw_count_or_zero(hot.payload$num.feval.guarded)
      } else {
        NA_real_
      }
      hot.payload$num.feval <- direct.payload$num.feval
      hot.payload$num.feval.fast <- direct.payload$num.feval.fast
      hot.payload$num.feval.guarded <- direct.payload$num.feval.guarded
      if (!is.null(hot.payload$method) && length(hot.payload$method))
        hot.payload$pmethod <- bwmToPrint(as.character(hot.payload$method[1L]))
      hot.objective <- as.numeric(hot.payload$fval[1L])
      if (is.finite(hot.objective) &&
          .np_degree_better(hot.objective, direct.objective, direction = objective.direction)) {
        return(list(payload = hot.payload, objective = hot.objective, powell.time = powell.elapsed))
      }
    }

    list(payload = direct.payload, objective = direct.objective, powell.time = powell.elapsed)
  }

  if (.npRmpi_degree_search_collective(comm = 1L)) {
    start.bw <- .npcdensbw_nomad_point_to_bw(x0[seq_len(bwdim)], template = template, setup = setup)
    prep <- .npcdensbw_prepared_prepare_args(
      xdat = xdat,
      ydat = ydat,
      bws = template,
      start.bw = start.bw,
      invalid.penalty = "baseline",
      penalty.multiplier = if (is.null(opt.args$penalty.multiplier)) 10 else opt.args$penalty.multiplier,
      degree.search = TRUE
    )
    # Workers only need the fields consumed by the prepared native search.
    search.template <- list(
      method = template$method,
      type = template$type,
      scaling = isTRUE(template$scaling),
      ybw = template$ybw,
      xbw = template$xbw,
      iycon = template$iycon,
      ixcon = template$ixcon,
      iyuno = template$iyuno,
      iyord = template$iyord,
      ixuno = template$ixuno,
      ixord = template$ixord
    )
    search.setup <- list(
      type = template$type,
      cont_flat = setup$cont_flat,
      cont_scale = setup$cont_scale,
      cat_flat = setup$cat_flat,
      ncatfac = setup$ncatfac,
      bandwidth.scale.categorical = setup$bandwidth.scale.categorical,
      cat_upper = setup$cat_upper,
      cont_extendednn_upper = setup$cont_extendednn_upper,
      nobs = setup$nobs
    )
    search.degree <- list(
      engine = degree.search$engine,
      start.degree = degree.search$start.degree,
      candidates = degree.search$candidates,
      lower = degree.search$lower,
      upper = degree.search$upper,
      basis = degree.search$basis,
      nobs = degree.search$nobs,
      start.user = degree.search$start.user,
      bernstein.basis = degree.search$bernstein.basis
    )

    mc <- substitute(
      get("npRmpiPreparedObjectiveSearchConditionalDensity", envir = asNamespace("npRmpi"), inherits = FALSE)(
        TEMPLATE,
        SETUP,
        PREP,
        DEGREESEARCH,
        X0,
        BBIN,
        LB,
        UB,
        NOMADNMULTI,
        INNERNMULTI,
        RSEED,
        RPROGRESS,
        REMIN,
        XDAT,
        YDAT,
        REGARGS,
        OPTARGS,
        DIRECTMETA
      ),
      list(
        TEMPLATE = search.template,
        SETUP = search.setup,
        PREP = prep,
        DEGREESEARCH = search.degree,
        X0 = x0,
        BBIN = bbin,
        LB = lb,
        UB = ub,
        NOMADNMULTI = nomad.nmulti,
        INNERNMULTI = nomad.inner.nmulti,
        RSEED = random.seed,
        RPROGRESS = TRUE,
        REMIN = isTRUE(opt.args$nomad.remin),
        XDAT = xdat,
        YDAT = ydat,
        REGARGS = reg.args,
        OPTARGS = opt.args,
        DIRECTMETA = direct.meta.context
      )
    )

    if (isTRUE(.npRmpi_autodispatch_called_from_bcast())) {
      search.result <- eval(mc, envir = environment())
    } else {
      .npRmpi_sync_prepared_search_options(comm = 1L)
      search.result <- .npRmpi_bcast_cmd_expr(mc, comm = 1L, caller.execute = TRUE)
    }
    # A known pre-native refusal is signalled after command completion.
    if (inherits(search.result, "np_rng_scope_refusal")) stop(search.result)
    if (!is.null(search.result$num.feval.total))
      nomad.num.feval.total <- as.numeric(search.result$num.feval.total[1L])
    if (!is.null(search.result$num.feval.fast.total))
      nomad.num.feval.fast.total <- as.numeric(search.result$num.feval.fast.total[1L])
    if (!is.null(search.result$num.feval.guarded.total))
      nomad.num.feval.guarded.total <- as.numeric(search.result$num.feval.guarded.total[1L])
    best.solution <- NULL
    if (!is.null(search.result$best.restart) &&
        is.finite(search.result$best.restart) &&
        length(search.result$restart.results) >= as.integer(search.result$best.restart)) {
      best.solution <- search.result$restart.results[[as.integer(search.result$best.restart)]]
    }

    payload_result <- if (!is.null(search.result$best_payload)) {
      list(
        payload = search.result$best_payload,
        objective = search.result$best$objective,
        powell.time = search.result$powell.time
      )
    } else {
      build_payload(
        point = search.result$best_point,
        best_record = search.result$best,
        solution = best.solution,
        interrupted = !isTRUE(search.result$completed)
      )
    }

    if (is.list(payload_result) && !is.null(payload_result$payload)) {
      search.result$best_payload <- payload_result$payload
      if (!is.null(payload_result$powell.time))
        search.result$powell.time <- as.numeric(payload_result$powell.time[1L])
      if (!is.null(payload_result$objective) &&
          .np_degree_better(payload_result$objective, search.result$best$objective, direction = objective.direction)) {
        search.result$best$objective <- as.numeric(payload_result$objective[1L])
      }
    } else {
      search.result$best_payload <- payload_result
    }

    return(.npRmpi_reconcile_nomad_search_timing(search.result))
  }

  .np_nomad_baseline_note(degree.search$start.degree)

  eval_fun <- function(point) {
    point <- as.numeric(point)
    degree <- as.integer(round(point[bwdim + seq_len(ndeg)]))
    degree <- .np_degree_clip_to_grid(degree, degree.search$candidates)
    bw_vec <- .npcdensbw_nomad_point_to_bw(point[seq_len(bwdim)], template = template, setup = setup)

    eval.reg.args <- reg.args
    eval.reg.args$regtype <- "lp"
    eval.reg.args$pregtype <- "Local-Polynomial"
    eval.reg.args$degree <- degree
    eval.reg.args$bernstein.basis <- degree.search$bernstein.basis
    eval.reg.args$regtype.engine <- "lp"
    eval.reg.args$degree.engine <- degree
    eval.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis

    tbw <- .npcdensbw_build_conbandwidth(
      xdat = xdat,
      ydat = ydat,
      bws = bw_vec,
      bandwidth.compute = FALSE,
      reg.args = eval.reg.args
    )

    out <- .npcdensbw_eval_only(
      xdat = xdat,
      ydat = ydat,
      bws = tbw,
      invalid.penalty = "baseline",
      penalty.multiplier = if (is.null(opt.args$penalty.multiplier)) 10 else opt.args$penalty.multiplier
    )
    nomad.num.feval.total <<- nomad.num.feval.total + as.numeric(out$num.feval[1L])
    nomad.num.feval.fast.total <<- nomad.num.feval.fast.total + as.numeric(out$num.feval.fast[1L])
    nomad.num.feval.guarded.total <<- nomad.num.feval.guarded.total + .npcdensbw_count_or_zero(out$num.feval.guarded)

    list(
      objective = out$objective,
      degree = degree,
      num.feval = out$num.feval,
      num.feval.fast = out$num.feval.fast,
      num.feval.guarded = out$num.feval.guarded
    )
  }

  search.engine.used <- if (identical(degree.search$engine, "nomad+powell")) {
    "nomad"
  } else {
    degree.search$engine
  }

  search.result <- .np_nomad_search(
    engine = search.engine.used,
    baseline_record = baseline.record,
    start_degree = degree.search$start.degree,
    x0 = x0,
    bbin = bbin,
    lb = lb,
    ub = ub,
    eval_fun = eval_fun,
    build_payload = build_payload,
    direction = objective.direction,
    objective_name = "fval",
    nmulti = nomad.nmulti,
    nomad.inner.nmulti = nomad.inner.nmulti,
    random.seed = random.seed,
    handoff_before_build = identical(degree.search$engine, "nomad+powell"),
    remin = isTRUE(opt.args$nomad.remin),
    nomad.opts = if (is.null(opt.args$nomad.opts)) list() else opt.args$nomad.opts,
    source = source,
    reason = reason,
    progress_label = progress_label,
    start.lower = c(bw_start_bounds$lower, degree.search$lower),
    start.upper = c(bw_start_bounds$upper, degree.search$upper),
    degree_spec = list(
      initial = degree.search$start.degree,
      lower = degree.search$lower,
      upper = degree.search$upper,
      basis = degree.search$basis,
      nobs = degree.search$nobs,
      user_supplied = degree.search$start.user
    )
  )

  if (!identical(search.engine.used, degree.search$engine)) {
    search.result$method <- degree.search$engine
  }

  search.result
}

.npcdensbw_degree_search_controls <- function(regtype,
                                              regtype.named,
                                              ncon,
                                              nobs,
                                              basis,
                                              degree.select,
                                              search.engine,
                                              degree.min,
                                              degree.max,
                                              degree.start,
                                              degree.restarts,
                                              degree.max.cycles,
                                              degree.verify,
                                              bernstein.basis,
                                              bernstein.named,
                                              nomad.source = "explicit",
                                              nomad.auto.filled = character()) {
  degree.select <- match.arg(degree.select, c("manual", "coordinate", "exhaustive"))
  if (identical(degree.select, "manual"))
    return(NULL)
  resolved <- .np_degree_resolve_auto_engine(
    search.engine = search.engine,
    degree.select = degree.select,
    ncon = ncon,
    source = nomad.source,
    auto.filled = nomad.auto.filled
  )
  search.engine <- .np_degree_search_engine_controls(resolved$search.engine)
  degree.select <- resolved$degree.select

  regtype.requested <- if (isTRUE(regtype.named)) match.arg(regtype, c("lc", "ll", "lp")) else "lc"
  if (!identical(regtype.requested, "lp"))
    stop("automatic degree search currently requires regtype='lp'")
  if (ncon < 1L)
    stop("automatic degree search requires at least one continuous conditioning predictor")

  bern.auto <- if (isTRUE(bernstein.named)) bernstein.basis else TRUE
  bern.auto <- npValidateGlpBernstein(regtype = "lp", bernstein.basis = bern.auto)

  bounds <- .np_degree_normalize_bounds(
    ncon = ncon,
    degree.min = degree.min,
    degree.max = degree.max,
    default.max = 3L
  )

  baseline.degree <- rep.int(0L, ncon)
  # Density/distribution degree search should anchor on the local-constant
  # baseline unless the user explicitly requests another start.
  default.start.degree <- baseline.degree
  start.degree <- if (is.null(degree.start)) {
    pmax(bounds$lower, pmin(bounds$upper, default.start.degree))
  } else {
    start.raw <- npValidateGlpDegree(regtype = "lp", degree = degree.start, ncon = ncon, argname = "degree.start")
    out.of.range <- vapply(seq_len(ncon), function(j) !(start.raw[j] %in% bounds$candidates[[j]]), logical(1))
    if (any(out.of.range))
      stop("degree.start must lie within the searched degree candidates for every continuous conditioning predictor")
    start.raw
  }

  list(
    method = if (identical(search.engine, "cell")) degree.select else search.engine,
    engine = search.engine,
    candidates = bounds$candidates,
    lower = bounds$lower,
    upper = bounds$upper,
    grid.size = bounds$grid.size,
    singleton = bounds$singleton,
    fixed.degree = bounds$fixed.degree,
    baseline.degree = baseline.degree,
    start.degree = start.degree,
    start.user = !is.null(degree.start),
    basis = if (missing(basis) || is.null(basis)) "glp" else as.character(basis[1L]),
    nobs = as.integer(nobs[1L]),
    restarts = npValidateNonNegativeInteger(degree.restarts, "degree.restarts"),
    max.cycles = npValidatePositiveInteger(degree.max.cycles, "degree.max.cycles"),
    verify = npValidateScalarLogical(degree.verify, "degree.verify"),
    bernstein.basis = bern.auto,
    source = resolved$source,
    reason = resolved$reason
  )
}

.npcdensbw_attach_degree_search <- function(bws, search_result) {
  metadata <- .np_degree_search_metadata(search_result, default_direction = "max")

  if (!is.null(search_result$nomad.time))
    bws$nomad.time <- as.numeric(search_result$nomad.time[1L])
  if (!is.null(search_result$powell.time))
    bws$powell.time <- as.numeric(search_result$powell.time[1L])
  if (!is.null(search_result$optim.time) && is.finite(search_result$optim.time))
    bws$total.time <- as.numeric(search_result$optim.time[1L])
  if (is.null(bws$timing.profile) && is.list(search_result$best$timing.profile))
    bws$timing.profile <- search_result$best$timing.profile
  bws <- .np_attach_nomad_restart_summary(bws, search_result)
  bws$degree.search <- metadata
  bws
}

npcdensbw.NULL <-
  function(xdat = stop("data 'xdat' missing"),
           ydat = stop("data 'ydat' missing"),
           bws, ...){
    bw.labels <- list()
  .np_reject_native_data(substitute(list(...))[-1L])

    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    .np_nomad_native_reject_unsupported_options_from_dots(
      dots,
      "native npcdens NOMAD route"
    )
    ## maintain x names and 'toFrame'
    bw.labels$x <- .np_bw_vector_label(xdat, substitute(xdat), parent.frame())
    xdat <- toFrame(xdat)

    ## maintain y names and 'toFrame'
    bw.labels$y <- .np_bw_vector_label(ydat, substitute(ydat), parent.frame())
    ydat <- toFrame(ydat)

    ## do bandwidths

    bws = double(ncol(ydat)+ncol(xdat))

    # Final public metadata must precede immutable worker publication.
    mc <- match.call(expand.dots = FALSE)
    environment(mc) <- parent.frame()
    public.call <- .np_public_replay_call(mc, "npcdensbw")
    public.call <- .np_bw_selector_formula_call(public.call, "npcdensbw",
      environment(), method.name = "NULL")
    .npRmpi.bw.metadata <- list(native.labels = bw.labels, producer = "npcdensbw", call = public.call,
      temporary = .npRmpi_bw_publication_temporary("npcdensbw", environment()))

    tbw <- do.call(npcdensbw.default, c(list(xdat = xdat, ydat = ydat, bws = bws), dots))
    .npRmpi_bw_formula_finish(tbw, .npRmpi.bw.metadata)
  }

npcdensbw.default <-
  function(xdat = stop("data 'xdat' missing"),
           ydat = stop("data 'ydat' missing"),
           bws,
           bandwidth.compute = TRUE,
           bwmethod,
           bwscaling,
           bwtype,
           cfac.dir,
           scale.factor.init,
           cxkerbound,
           cxkerlb,
           cxkerorder,
           cxkertype,
           cxkerub,
           cykerbound,
           cykerlb,
           cykerorder,
           cykertype,
           cykerub,
           dfac.dir,
           dfac.init,
           dfc.dir,
           ftol,
           scale.factor.init.upper,
           hbd.dir,
           hbd.init,
           initc.dir,
           initd.dir,
           invalid.penalty,
           itmax,
           lbc.dir,
           scale.factor.init.lower,
           lbd.dir,
           lbd.init,
           memfac,
           nmulti,
           oxkertype,
           oykertype,
           penalty.multiplier,
           nomad.remin = FALSE,
           powell.remin,
           bwsolver = c("powell", "mads", "mads+powell"),
           scale.init.categorical.sample,
           scale.factor.search.lower = NULL,
           cvls.quadrature.grid = c("hybrid", "uniform", "sample"),
           cvls.quadrature.extend.factor = 1,
           cvls.quadrature.points = c(100L, 50L),
           cvls.quadrature.ratios = c(0.20, 0.55, 0.25),
           small,
           tol,
           transform.bounds,
           uxkertype,
           uykertype,
           regtype = c("lc", "ll", "lp"),
           basis = c("glp", "additive", "tensor"),
           degree = NULL,
           degree.select = c("manual", "coordinate", "exhaustive"),
           search.engine = c("nomad+powell", "cell", "nomad"),
           nomad = FALSE,
           nomad.nmulti = 0L,
           degree.min = NULL,
           degree.max = NULL,
           degree.start = NULL,
           degree.restarts = 0L,
           degree.max.cycles = 20L,
           degree.verify = FALSE,
           bernstein.basis = FALSE,
           ## dummy arguments for conbandwidth() function call
           ...,
           nomad.opts = list()){
    bw.labels <- list()
  .np_reject_native_data(substitute(list(...))[-1L])

    nomad.opts <- .np_nomad_normalize_user_opts(nomad.opts, "npcdensbw")
    ## maintain x names and 'toFrame'
    bw.labels$x <- .np_bw_vector_label(xdat, substitute(xdat), parent.frame())
    xdat <- toFrame(xdat)

    ## maintain y names and 'toFrame'
    bw.labels$y <- .np_bw_vector_label(ydat, substitute(ydat), parent.frame())
    ydat <- toFrame(ydat)

    x.info <- untangle(xdat)
    y.info <- untangle(ydat)

    mc <- match.call(expand.dots = FALSE)
    mc.names <- names(mc)
    mc.expanded <- match.call(expand.dots = TRUE)
    if ("cvls.i1.rescue" %in% names(mc.expanded))
      stop("cvls.i1.rescue has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive.tol" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive.tol has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive.grid.hy.ratio" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive.grid.hy.ratio has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    if ("cvls.quadrature.adaptive.floor.tol" %in% names(mc.expanded))
      stop("cvls.quadrature.adaptive.floor.tol has been removed; use cvls.quadrature.grid",
           call. = FALSE)
    cvls.quadrature.grid <- .npcdensbw_resolve_cvls_quadrature_grid(
      if ("cvls.quadrature.grid" %in% mc.names) cvls.quadrature.grid else NULL,
      fallback = .npcdensbw_cvls_quadrature_grid_fallback(sum(y.info$icon)),
      argname = "cvls.quadrature.grid"
    )
    cvls.quadrature.grid <- .npcdensbw_validate_cvls_quadrature_grid_dimension(
      cvls.quadrature.grid,
      sum(y.info$icon),
      argname = "cvls.quadrature.grid"
    )
    scale.factor.search.lower <- .npcdensbw_resolve_scale_factor_lower_bound(
      scale.factor.search.lower,
      fallback = 0.1,
      argname = "scale.factor.search.lower"
    )
    cvls.quadrature.extend.factor <- .npcdensbw_resolve_cvls_quadrature_extend_factor(
      cvls.quadrature.extend.factor,
      fallback = 1,
      argname = "cvls.quadrature.extend.factor"
    )
    cvls.quadrature.points <- .npcdensbw_resolve_cvls_quadrature_points(
      cvls.quadrature.points,
      fallback = c(100L, 50L),
      argname = "cvls.quadrature.points"
    )
    cvls.quadrature.ratios <- .npcdensbw_resolve_cvls_quadrature_ratios(
      cvls.quadrature.ratios,
      fallback = c(0.20, 0.55, 0.25),
      argname = "cvls.quadrature.ratios"
    )
    nomad.shortcut <- .np_prepare_nomad_shortcut(
      nomad = nomad,
      call_names = mc.names,
      preset = list(
        regtype = "lp",
        search.engine = "nomad+powell",
        degree.select = "coordinate",
        bernstein.basis = TRUE,
        degree.min = 0L,
        degree.max = 10L,
        degree.verify = FALSE,
        bwtype = "fixed"
      ),
      values = list(
        regtype = if ("regtype" %in% mc.names) regtype else NULL,
        search.engine = if ("search.engine" %in% mc.names) search.engine else NULL,
        degree.select = if ("degree.select" %in% mc.names) degree.select else NULL,
        bernstein.basis = if ("bernstein.basis" %in% mc.names) bernstein.basis else NULL,
        degree.min = if ("degree.min" %in% mc.names) degree.min else NULL,
        degree.max = if ("degree.max" %in% mc.names) degree.max else NULL,
        degree.verify = if ("degree.verify" %in% mc.names) degree.verify else NULL,
        bwtype = if ("bwtype" %in% mc.names) bwtype else NULL,
        degree = if ("degree" %in% mc.names) degree else NULL
      ),
      where = "npcdensbw"
    )

    if (isTRUE(nomad.shortcut$enabled)) {
      if (sum(x.info$icon) == 0L)
        stop("nomad=TRUE requires at least one continuous predictor for degree search",
             call. = FALSE)
      if ("degree" %in% mc.names)
        stop("nomad=TRUE does not support an explicit degree; remove degree or set nomad=FALSE")
      if ("regtype" %in% mc.names &&
          !identical(as.character(match.arg(nomad.shortcut$values$regtype, c("lc", "ll", "lp")))[1L], "lp"))
        stop("nomad=TRUE requires regtype='lp'")
      if ("bwtype" %in% mc.names &&
          !(as.character(match.arg(nomad.shortcut$values$bwtype, c("fixed", "generalized_nn", "adaptive_nn")))[1L] %in%
              c("fixed", "generalized_nn", "adaptive_nn")))
        stop("nomad=TRUE requires bwtype='fixed', 'generalized_nn', or 'adaptive_nn'")
      if ("degree.select" %in% mc.names &&
          identical(as.character(match.arg(nomad.shortcut$values$degree.select, c("manual", "coordinate", "exhaustive")))[1L], "manual"))
        stop("nomad=TRUE requires automatic degree search; use degree.select='coordinate' or 'exhaustive'")
      if (!identical(nomad.shortcut$metadata$source, "auto") &&
          "search.engine" %in% mc.names &&
          !(as.character(match.arg(nomad.shortcut$values$search.engine, c("nomad+powell", "cell", "nomad")))[1L] %in%
              c("nomad", "nomad+powell")))
        stop("nomad=TRUE requires search.engine='nomad' or 'nomad+powell'")
      if ("degree.verify" %in% mc.names &&
          isTRUE(npValidateScalarLogical(nomad.shortcut$values$degree.verify, "degree.verify")))
        stop("nomad=TRUE currently requires degree.verify=FALSE")
    }

    regtype.named <- isTRUE(nomad.shortcut$enabled) || any(mc.names == "regtype")
    basis.named <- any(mc.names == "basis")
    degree.named <- any(mc.names == "degree")
    bernstein.named <- isTRUE(nomad.shortcut$enabled) || any(mc.names == "bernstein.basis")

    regtype <- if (!is.null(nomad.shortcut$values$regtype)) {
      match.arg(nomad.shortcut$values$regtype, c("lc", "ll", "lp"))
    } else {
      "lc"
    }
    if (identical(regtype, "lc") && (basis.named || degree.named || bernstein.named))
      stop("regtype='lc' does not accept basis/degree/bernstein.basis; use regtype='lp' for local-polynomial controls")
    if (identical(regtype, "ll")) {
      if (degree.named)
        stop("regtype='ll' uses canonical LP(degree=1, basis='glp'); remove 'degree' or use regtype='lp'")
      if (basis.named && !identical(match.arg(basis), "glp"))
        stop("regtype='ll' uses canonical basis='glp'; use regtype='lp' for alternate LP bases")
      if (bernstein.named && isTRUE(bernstein.basis))
        stop("regtype='ll' uses canonical bernstein.basis=FALSE; use regtype='lp' for Bernstein LP")
    }

    bernstein.value <- if (!is.null(nomad.shortcut$values$bernstein.basis)) {
      nomad.shortcut$values$bernstein.basis
    } else {
      bernstein.basis
    }
    degree.select.value <- if (!is.null(nomad.shortcut$values$degree.select)) nomad.shortcut$values$degree.select else "manual"
    degree.setup <- npSetupGlpDegree(
      regtype = regtype,
      degree = degree,
      ncon = sum(x.info$icon),
      degree.select = degree.select.value
    )
    spec <- npCanonicalConditionalRegSpec(
      regtype = regtype,
      basis = basis,
      degree = degree.setup,
      bernstein.basis = bernstein.value,
      ncon = sum(x.info$icon),
      where = "npcdensbw"
    )
    pregtype <- switch(spec$regtype,
                       lc = "Local-Constant",
                       ll = "Local-Linear",
                       lp = "Local-Polynomial")

    search.mc.names <- names(mc)
    lp.dot.args <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    if (length(nomad.opts))
      lp.dot.args$nomad.opts <- nomad.opts
    .np_degree_reject_unknown_dots(
      lp.dot.args,
      "npcdensbw",
      allowed = c("random.seed", "mads.nmulti", "nomad.nmulti", "nomad.opts")
    )
    random.seed.value <- .np_degree_extract_random_seed(lp.dot.args)
    search.engine.value <- if (!is.null(nomad.shortcut$values$search.engine)) nomad.shortcut$values$search.engine else "nomad+powell"
    degree.min.value <- nomad.shortcut$values$degree.min
    degree.max.value <- nomad.shortcut$values$degree.max
    degree.start.value <- if ("degree.start" %in% search.mc.names) degree.start else NULL
    degree.restarts.value <- if ("degree.restarts" %in% search.mc.names) degree.restarts else 0L
    degree.max.cycles.value <- if ("degree.max.cycles" %in% search.mc.names) degree.max.cycles else 20L
    degree.verify.value <- if (!is.null(nomad.shortcut$values$degree.verify)) nomad.shortcut$values$degree.verify else FALSE
    degree.search <- .npcdensbw_degree_search_controls(
      regtype = regtype,
      regtype.named = regtype.named,
      ncon = sum(x.info$icon),
      nobs = NROW(xdat),
      basis = if (basis.named) basis else "glp",
      degree.select = degree.select.value,
      search.engine = search.engine.value,
      degree.min = degree.min.value,
      degree.max = degree.max.value,
      degree.start = degree.start.value,
      degree.restarts = degree.restarts.value,
      degree.max.cycles = degree.max.cycles.value,
      degree.verify = degree.verify.value,
      bernstein.basis = bernstein.value,
      bernstein.named = bernstein.named,
      nomad.source = nomad.shortcut$metadata$source,
      nomad.auto.filled = nomad.shortcut$metadata$auto.filled
    )
    if (!is.null(degree.search) &&
        "bwsolver" %in% search.mc.names &&
        npBwsolverUsesMads(bwsolver)) {
      stop("bwsolver is for fixed-degree bandwidth searches; use search.engine for automatic degree search")
    }
    mads.inner.named <- "mads.nmulti" %in% names(lp.dot.args)
    if (mads.inner.named) {
      npValidateNonNegativeInteger(lp.dot.args$mads.nmulti, "mads.nmulti")
      if (!is.null(degree.search) ||
          !("bwsolver" %in% search.mc.names && npBwsolverUsesMads(bwsolver))) {
        stop("mads.nmulti is only supported for fixed-degree MADS searches")
      }
    }
    nomad.inner <- .np_nomad_validate_inner_multistart(
      call_names = mc.names,
      dot.args = lp.dot.args,
      nomad.nmulti = nomad.nmulti,
      regtype = regtype,
      automatic.degree.search = !is.null(degree.search),
      search.engine = if (is.null(degree.search)) "" else degree.search$engine
    )
    nomad.inner.named <- nomad.inner$named
    nomad.inner.nmulti <- nomad.inner$nmulti

    if (!is.null(degree.search)) {
      spec$bernstein.basis <- degree.search$bernstein.basis
      spec$bernstein.basis.engine <- degree.search$bernstein.basis
    }

    ## first grab dummy args for bandwidth() and perform 'bootstrap'
    ## bandwidth() call

    mc.names <- names(mc)
    margs <- c("bwmethod", "bwscaling", "bwtype", "cxkertype", "cxkerorder",
               "cxkerbound", "cxkerlb", "cxkerub",
               "cykertype", "cykerorder", "cykerbound", "cykerlb", "cykerub",
               "uxkertype", "uykertype", "oxkertype", "oykertype")

    m <- match(margs, mc.names, nomatch = 0)
    any.m <- any(m != 0)

    y.idx <- seq_len(length(ydat))
    x.idx <- seq_len(length(xdat))
    bw.args <- list(
      xbw = bws[length(ydat) + x.idx],
      ybw = bws[y.idx],
      nobs = nrow(xdat),
      xdati = x.info,
      ydati = y.info,
      xnames = names(xdat),
      ynames = names(ydat),
      bandwidth.compute = bandwidth.compute,
      regtype = spec$regtype,
      pregtype = pregtype,
      basis = spec$basis,
      degree = spec$degree,
      bernstein.basis = spec$bernstein.basis,
      regtype.engine = spec$regtype.engine,
      basis.engine = spec$basis.engine,
      degree.engine = spec$degree.engine,
      bernstein.basis.engine = spec$bernstein.basis.engine
    )
    if (any.m) {
      nms <- mc.names[m]
      bw.args[nms] <- mget(nms, envir = environment(), inherits = FALSE)
    }
    reg.args <- bw.args[setdiff(names(bw.args), c("xbw", "ybw", "nobs", "xdati", "ydati", "xnames", "ynames", "bandwidth.compute"))]
    reg.args$scale.factor.search.lower <- scale.factor.search.lower
    reg.args$cvls.quadrature.grid <- cvls.quadrature.grid
    reg.args$cvls.quadrature.extend.factor <- cvls.quadrature.extend.factor
    reg.args$cvls.quadrature.points <- cvls.quadrature.points
    reg.args$cvls.quadrature.ratios <- cvls.quadrature.ratios
    if (is.null(degree.search)) {
      tbw <- do.call(conbandwidth, bw.args)
      .npRmpi_require_active_slave_pool(where = "npcdensbw()")
      if (.npRmpi_master_local_entry_needed()) {
        .np.local.entry <- new.env(parent=emptyenv())
        on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
        .npRmpi_local_entry_begin(.np.local.entry)
      }
      keep_local_prepared_nn <- bandwidth.compute &&
        identical(tbw$regtype.engine, "lp") &&
        identical(tbw$method %in% c("cv.ml", "cv.ls"), TRUE) &&
        identical(tbw$type %in% c("generalized_nn", "adaptive_nn"), TRUE)
      if (.npRmpi_autodispatch_active() &&
          !keep_local_prepared_nn)
        return(.npRmpi_autodispatch_call(
          .npRmpi_autodispatch_expand_dots_call(
          .np_omit_missing_na_call(match.call(expand.dots = FALSE), environment())),
          parent.frame(), owner.name = "npcdensbw.default"))
    }
    reg.bwmethod <- if (is.null(reg.args$bwmethod)) "cv.ls" else reg.args$bwmethod
    if (isTRUE(bandwidth.compute) &&
        identical(as.character(reg.bwmethod)[1L], "cv.ls")) {
      .npcdensbw_warn_infinite_response_quadrature(
        reg.args$cykerlb,
        reg.args$cykerub,
        reg.args$cykerbound,
        points.supplied = "cvls.quadrature.points" %in% mc.names
      )
    }
    npWarnIgnoredUniformKernelOrder(
      call.names = mc.names,
      kernel.type = if ("cxkertype" %in% mc.names) cxkertype else "gaussian",
      order.arg = "cxkerorder"
    )
    npWarnIgnoredUniformKernelOrder(
      call.names = mc.names,
      kernel.type = if ("cykertype" %in% mc.names) cykertype else "gaussian",
      order.arg = "cykerorder"
    )
    ## next grab dummies for actual bandwidth selection and perform call

    mc.names <- names(mc)
    margs <- c("nmulti", "nomad.remin", "powell.remin", "bwsolver", "itmax", "ftol",
               "tol", "small", "memfac",
               "lbc.dir", "dfc.dir", "cfac.dir","initc.dir",
               "lbd.dir", "hbd.dir", "dfac.dir", "initd.dir",
               "scale.factor.init.lower", "scale.factor.init.upper", "scale.factor.init",
               "lbd.init", "hbd.init", "dfac.init",
               "scale.init.categorical.sample",
               "transform.bounds",
               "cvls.quadrature.grid",
               "cvls.quadrature.extend.factor",
               "cvls.quadrature.points",
               "cvls.quadrature.ratios",
               "nomad.opts",
               "invalid.penalty",
               "penalty.multiplier")
    m <- match(margs, mc.names, nomatch = 0)
    any.m <- any(m != 0)

    if (any.m) {
      nms <- mc.names[m]
      opt.args <- mget(nms, envir = environment(), inherits = FALSE)
    } else {
      opt.args <- list()
    }
    opt.args <- c(list(bandwidth.compute = bandwidth.compute), opt.args)
    if ("mads.nmulti" %in% names(lp.dot.args))
      opt.args$mads.nmulti <- lp.dot.args$mads.nmulti
    if ("nomad.opts" %in% names(lp.dot.args))
      opt.args$nomad.opts <- lp.dot.args$nomad.opts

    if (!is.null(degree.search)) {
      # Keep search setup, degree admission and all child fits on one sample.
      train.df <- data.frame(xdat, ydat)
      rows.omit <- attr(na.omit(train.df), "na.action")
      keep.rows <- rep_len(TRUE, NROW(xdat))
      if (length(rows.omit)) keep.rows[as.integer(rows.omit)] <- FALSE
      if (!any(keep.rows)) stop("Data has no rows without NAs")
      search.xdat <- .np_data_rows(xdat, keep.rows)
      search.ydat <- .np_data_rows(ydat, keep.rows)
      degree.search$nobs <- sum(keep.rows)

      eval_fun <- function(degree.vec) {
        cell.reg.args <- reg.args
        cell.reg.args$regtype <- "lp"
        cell.reg.args$pregtype <- "Local-Polynomial"
        cell.reg.args$degree <- as.integer(degree.vec)
        cell.reg.args$bernstein.basis <- degree.search$bernstein.basis
        cell.reg.args$regtype.engine <- "lp"
        cell.reg.args$degree.engine <- as.integer(degree.vec)
        cell.reg.args$bernstein.basis.engine <- degree.search$bernstein.basis
        cell.bws <- .npcdensbw_run_fixed_degree(
          xdat = search.xdat,
          ydat = search.ydat,
          bws = bws,
          reg.args = cell.reg.args,
          opt.args = opt.args
        )
        list(
          objective = as.numeric(cell.bws$fval[1L]),
          payload = cell.bws,
          num.feval = if (!is.null(cell.bws$num.feval)) as.numeric(cell.bws$num.feval[1L]) else NA_real_,
          nn.cache = cell.bws$nn.cache
        )
      }

      if (isTRUE(degree.search$singleton)) {
        search.result <- .np_degree_singleton_search_result(
          degree.search = degree.search,
          eval_result = eval_fun(degree.search$fixed.degree),
          direction = "max",
          objective_name = "fval"
        )
      } else if (identical(degree.search$engine, "cell")) {
        search.result <- .np_degree_search(
          method = degree.search$method,
          candidates = degree.search$candidates,
          baseline_degree = degree.search$baseline.degree,
          start_degree = degree.search$start.degree,
          restarts = degree.search$restarts,
          max_cycles = degree.search$max.cycles,
          verify = degree.search$verify,
          eval_fun = eval_fun,
          direction = "max",
          trace_level = "full",
          objective_name = "fval",
          source = degree.search$source,
          reason = degree.search$reason
        )
      } else {
        search.result <- .npcdensbw_nomad_search(
          xdat = search.xdat,
          ydat = search.ydat,
          bws = bws,
          reg.args = reg.args,
          opt.args = opt.args,
          degree.search = degree.search,
          nomad.inner.nmulti = nomad.inner.nmulti,
          random.seed = random.seed.value,
          nomad.opts = if (is.null(opt.args$nomad.opts)) list() else opt.args$nomad.opts,
          source = degree.search$source,
          reason = degree.search$reason,
          progress_label = .np_degree_search_label(degree.search$engine, degree.search$source)
        )
      }
      tbw <- .npcdensbw_attach_degree_search(
        bws = search.result$best_payload,
        search_result = search.result
      )
      tbw$rows.omit <- if (length(rows.omit)) rows.omit else NA
      tbw$nobs.omit <- length(rows.omit)
    } else {
      tbw <- .npcdensbw_build_conbandwidth(
        xdat = xdat,
        ydat = ydat,
        bws = bws,
        bandwidth.compute = bandwidth.compute,
        reg.args = reg.args
      )
      bwsel.args <- c(list(xdat = xdat, ydat = ydat, bws = tbw), opt.args)
      tbw <- .np_progress_select_bandwidth_enhanced(
        "Selecting conditional density bandwidth",
        do.call(npcdensbw.conbandwidth, bwsel.args)
      )
    }

    mc <- match.call(expand.dots = FALSE)
    environment(mc) <- parent.frame()
    tbw$call <- .np_public_replay_call(mc, "npcdensbw")
    tbw <- .np_attach_nomad_shortcut(tbw, nomad.shortcut$metadata)

    return(.np_bw_finish_names(.np_bws_retain_native_training(tbw, xdat = xdat, ydat = ydat), bw.labels))
  }
