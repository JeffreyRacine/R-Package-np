npcdist <-
  function(bws, ...){
    mc <- match.call(expand.dots = FALSE)
    .np_validate_public_dots(mc[["..."]], "npcdist")
    if (!missing(bws) && "na.action" %in% names(mc[["..."]]))
      .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npcdist")
    args <- .np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment(),
      data.roles = c("txdat", "tydat"),
      call = sys.call(), caller = parent.frame())

    if (!missing(bws)){
      if (is.recursive(bws)){
        if (length(args) && inherits(bws, "condbandwidth"))
          .np_check_saved_bandwidth_formula(bws, args, "npcdist")
        if (!is.null(bws$formula) && is.null(args$txdat))
          UseMethod("npcdist",bws$formula)
        else if (!is.null(bws$call) && is.null(args$txdat))
          UseMethod("npcdist",bws$call)
        else if (!is.call(bws))
          UseMethod("npcdist",bws)
        else
          UseMethod("npcdist",NULL)
      } else {
        UseMethod("npcdist", NULL)
      }
    } else {
      UseMethod("npcdist", NULL)
    }
  }

npcdist.formula <-
  function(bws, data = NULL, newdata = NULL, ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npcdist", data = data, newdata = newdata)

    dots <- .np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    frame.state <- dots[[".np.formula.state", exact = TRUE]]
    dots$.np.formula.state <- NULL
    dots$formula <- NULL
    tt <- terms(bws)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(bws$call), nomatch = 0)
    tmf <- bws$call[c(1,m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    if (!missing(data) && !is.null(data))
      tmf[["data"]] <- data
    mf.args <- as.list(tmf)[-1L]
    umf <- tmf <- if (is.null(frame.state))
      .np_bws_formula_model_frame(bws, mf.args,
        data.override = !missing(data) && !is.null(data), overrides = dots) else
        .np_formula_frame_take(frame.state)
    if ("tydat" %in% names(dots)) {
      umf <- tmf <- .np_formula_replace_response(tmf, bws, dots[["tydat"]],
                                                 dots, data.override = !is.null(data))
      dots$tydat <- NULL
      dots$na.action <- NULL
    }
    tt <- attr(tmf, "terms")
    bws <- .np_bws_retain_fit_frame(bws, tmf)

    tydat <- tmf[, bws$variableNames[["response"]], drop = FALSE]
    txdat <- tmf[, bws$variableNames[["terms"]], drop = FALSE]

    has.eval <- !is.null(newdata) && !any(c("exdat", "eydat") %in% names(dots))
    if (has.eval) {
      npValidateNewdataFormula(newdata, tt, include.response = TRUE)
      umf.args <- list(formula = tt, data = newdata)
      umf <- do.call(.np_formula_model_frame, umf.args, envir = parent.frame())
      emf <- umf
      
      eydat <- emf[, bws$variableNames[["response"]], drop = FALSE]
      exdat <- emf[, bws$variableNames[["terms"]], drop = FALSE]
    }

    cd.args <- list(txdat = txdat, tydat = tydat)
    if (has.eval) {
      cd.args$exdat <- exdat
      cd.args$eydat <- eydat
    }
    cd.args$bws <- bws
    dots$na.action <- NULL
    ev <- do.call(npcdist, c(cd.args, .np_formula_options(dots, "npcdist.formula")))

    ev$omit <- .np_formula_output_action(ev, umf, has.eval)
    ev$rows.omit <- as.vector(ev$omit)
    ev$nobs.omit <- length(ev$rows.omit)
    train.omit <- as.vector(attr(tmf, "na.action"))
    eval.omit <- if (isTRUE(ev$trainiseval)) integer(0) else as.vector(ev$omit)
    ev$train.rows.omit <- if (length(train.omit)) train.omit else NA
    ev$train.nobs.omit <- length(train.omit)
    ev$eval.rows.omit <- if (length(eval.omit)) eval.omit else NA
    ev$eval.nobs.omit <- length(eval.omit)

    ev$condist <- napredict(ev$omit, ev$condist)
    if (!is.null(ev$conderr))
      ev$conderr <- napredict(ev$omit, ev$conderr)
    if (!is.null(ev$condist.raw))
      ev$condist.raw <- napredict(ev$omit, ev$condist.raw)

    if(ev$gradients){
        ev$congrad <- napredict(ev$omit, ev$congrad)
        if (!is.null(ev$congerr))
          ev$congerr <- napredict(ev$omit, ev$congerr)
    }

    return(.np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame()))
  }

npcdist.call <-
  function(bws, ...) {
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npcdist", native = TRUE)

  .np_reject_native_data(substitute(list(...))[-1L])

    result <- do.call(npcdist, .np_retained_training_args(
      bws, c(txdat = "xdat", tydat = "ydat"), .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE), npcdist.condbandwidth))
    .np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame())
  }


npcdist.condbandwidth <-
  function(bws,
           txdat = stop("invoked without training data 'txdat'"),
           tydat = stop("invoked without training data 'tydat'"),
           exdat, eydat, gradients = FALSE,
           gradient.order = 1L,
           proper = FALSE,
           proper.method = c("isotonic"),
           proper.control = list(),
           ..., se = FALSE){
  grid.vectors <- list()
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npcdist", native = TRUE)

  .np_reject_native_data(substitute(list(...))[-1L])


    se <- npValidateScalarLogical(se, "se")
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    lp.first.se.demand <- .np_conditional_first_se_demand(
      dots[[".np_lp_first_se_demand", exact = TRUE]], bws$xncon)
    cat.se.demand <- .np_conditional_cat_se_demand(
      dots[[".np_conditional_cat_se_demand", exact = TRUE]],
      bws$xnuno + bws$xnord)
    dispatch.call <- .np_omit_missing_na_call(match.call(), environment())
    dispatch.call$se <- se
    dispatch.call$.np_lp_first_se_demand <- lp.first.se.demand
    dispatch.call$.np_conditional_cat_se_demand <- cat.se.demand
    fit.start <- proc.time()[3]
    fit.progress.handoff <- isTRUE(dots$.np_fit_progress_handoff)
    gradients <- npValidateScalarLogical(gradients, "gradients")
    proper.args <- .np_condist_validate_proper_args(
      proper = proper,
      proper.method = proper.method,
      proper.control = proper.control
    )
    .npRmpi_require_active_slave_pool(where = "npcdist()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    .npRmpi_guard_no_auto_object_in_manual_bcast(bws, where = "npcdist()")
    reg.spec.preflight <- npConditionalRegEngineSpec(bws, where = "npcdist")
    glp.gradient.order.preflight <- npConditionalGradientOrder(
      bws = bws,
      reg.engine = reg.spec.preflight$reg.engine,
      gradient.order = gradient.order,
      where = "npcdist"
    )
    lp.degree0.lc.gradient.preflight <- isTRUE(gradients) &&
      npGlpDegree0FirstDerivativeLcOk(
        regtype.engine = reg.spec.preflight$reg.engine,
        degree.engine = reg.spec.preflight$degree.engine,
        gradient.order = glp.gradient.order.preflight,
        ncon = bws$xncon
      )
    glp.gradient.available.preflight <- NULL
    glp.gradient.partial.preflight <- FALSE
    if (isTRUE(gradients) &&
        identical(reg.spec.preflight$reg.engine, "lp") &&
        (bws$xncon > 0L)) {
      glp.gradient.available.preflight <- npGlpGradientAvailability(
        regtype.engine = reg.spec.preflight$reg.engine,
        degree.engine = reg.spec.preflight$degree.engine,
        gradient.order = glp.gradient.order.preflight,
        ncon = bws$xncon
      )
      if (!any(glp.gradient.available.preflight) &&
          (bws$xnuno + bws$xnord == 0L)) {
        stop("npcdist has no available derivative components for the requested gradient.order and fitted polynomial degree",
             call. = FALSE)
      }
      glp.gradient.partial.preflight <- !lp.degree0.lc.gradient.preflight &&
        any(!glp.gradient.available.preflight)
    }
    if (isTRUE(gradients) &&
        identical(reg.spec.preflight$reg.engine, "lp") &&
        (bws$xncon > 0L) &&
        !lp.degree0.lc.gradient.preflight &&
        all(reg.spec.preflight$degree.engine == 0L)) {
      stop("regtype='lp' with degree=0 does not support derivatives; use gradients=FALSE for fitted/predicted values")
    }
    if (isTRUE(gradients) &&
        identical(reg.spec.preflight$reg.engine, "lp") &&
        !glp.gradient.partial.preflight) {
      npValidateGlpGradientDegree(
        regtype.engine = reg.spec.preflight$reg.engine,
        degree.engine = reg.spec.preflight$degree.engine,
        gradient.order = glp.gradient.order.preflight,
        ncon = bws$xncon,
        where = "npcdist"
      )
    }
    if (.npRmpi_autodispatch_active() &&
        !isTRUE(getOption("npRmpi.local.regression.mode", FALSE)) &&
        !.npRmpi_session_has_active_pool(comm = 1L)) {
      result <- .npRmpi_with_local_cdist_eval(.npRmpi_eval_without_dispatch(dispatch.call, parent.frame()))
      return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors))
    }
    if (.npRmpi_autodispatch_active()) {
      out <- .npRmpi_autodispatch_call(dispatch.call, parent.frame(), owner.name = "npcdist.condbandwidth")
      out <- .npRmpi_restore_nomad_fit_bws_metadata(out, bws)
      if (inherits(out, "condistribution") &&
          !is.null(out$proper.requested) &&
          !is.null(out$proper.applied) &&
          !is.null(out$proper.info))
        return(.np_restore_grid_names(out, match.call(expand.dots = FALSE), parent.frame(), grid.vectors))
      result <- .np_condist_finalize_proper_object(
        object = out,
        proper = proper.args$proper.requested,
        proper.method = proper.args$proper.method,
        proper.control = proper.args$proper.control,
        where = "npcdist()"
      )
      return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors))
    }

    native.newdata <- dots[["newdata", exact = TRUE]]
    if (missing(exdat) && missing(eydat) && !is.null(native.newdata)) {
      native.eval <- .np_native_newdata_parts(
        native.newdata, list(exdat = bws$xnames, eydat = bws$ynames), "npcdist")
      exdat <- native.eval$exdat
      eydat <- native.eval$eydat
    }

    if (xor(missing(exdat),missing(eydat)))
      stop("evaluation data must be supplied for both 'exdat' and 'eydat'")

    no.exy = missing(exdat)
  allow.external <- !no.exy && !isTRUE(dots[[".np.require.complete", exact = TRUE]])
  defer.empty <- isTRUE(dots[[".np.defer.empty.rows", exact = TRUE]])

    grid.vectors$txdat <- .np_grid_vector(txdat)
    txdat = toFrame(txdat)
    grid.vectors$tydat <- .np_grid_vector(tydat)
    tydat = toFrame(tydat)
    .np_require_paired_rows(txdat, tydat, "txdat", "tydat")
    bws <- .np_bws_retain_native_training(bws, xdat = txdat, ydat = tydat)

    if (!no.exy){
      grid.vectors$exdat <- .np_grid_vector(exdat)
      exdat = toFrame(exdat)
      grid.vectors$eydat <- .np_grid_vector(eydat)
      eydat = toFrame(eydat)
      .np_require_paired_rows(exdat, eydat, "exdat", "eydat")

      if (! txdat %~% exdat )
        stop("'txdat' and 'exdat' are not similar data frames!")

      if (! tydat %~% eydat )
        stop("'tydat' and 'eydat' are not similar data frames!")

    }

    if (length(bws$xbw) != length(txdat))
      stop("length of bandwidth vector does not match number of columns of 'txdat'")

    if (length(bws$ybw) != length(tydat))
      stop("length of bandwidth vector does not match number of columns of 'tydat'")

    beta.kernel <- identical(bws[["cxkertype", exact = TRUE]], "beta") ||
      identical(bws[["cykertype", exact = TRUE]], "beta")
    npValidateConditionalBetaBandwidthObject(bws, where = "npcdist")
    if ((any(bws$ixcon) &&
         !all(vapply(txdat[, bws$ixcon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
        (any(bws$ixord) &&
         !all(vapply(txdat[, bws$ixord, drop = FALSE], inherits, logical(1), "ordered"))) ||
        (any(bws$ixuno) &&
         !all(vapply(txdat[, bws$ixuno, drop = FALSE], inherits, logical(1), "factor"))))
      stop("supplied bandwidths do not match 'txdat' in type")

    if ((any(bws$iycon) &&
         !all(vapply(tydat[, bws$iycon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
        (any(bws$iyord) &&
         !all(vapply(tydat[, bws$iyord, drop = FALSE], inherits, logical(1), "ordered"))) ||
        (any(bws$iyuno) &&
         !all(vapply(tydat[, bws$iyuno, drop = FALSE], inherits, logical(1), "factor"))))
      stop("supplied bandwidths do not match 'tydat' in type")

    npValidateConditionalExtendedNn(bws, where = "npcdist")
    
    ## catch and destroy NA's
    keep.rows <- rep_len(TRUE, nrow(txdat))
    train.rows.omit <- attr(na.omit(data.frame(txdat, tydat)), "na.action")
    if (length(train.rows.omit) > 0L)
      keep.rows[as.integer(train.rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Data has no rows without NAs")

    txdat <- .np_data_rows(txdat, keep.rows)
    tydat <- .np_data_rows(tydat, keep.rows)

    eval.rows.omit <- integer(0)
    if (!no.exy){
      keep.eval <- rep_len(TRUE, nrow(exdat))
      eval.rows.omit <- attr(na.omit(data.frame(exdat, eydat)), "na.action")
      if (length(eval.rows.omit) > 0L)
        keep.eval[as.integer(eval.rows.omit)] <- FALSE

      if (!any(keep.eval))
        stop("Data has no rows without NAs")

      exdat <- .np_data_rows(exdat, keep.eval)
      eydat <- .np_data_rows(eydat, keep.eval)
    }


    tnrow = nrow(txdat)
    enrow = (if (no.exy) tnrow else nrow(exdat))

    ## re-assign levels in training and evaluation data to ensure correct
    ## conversion to numeric type.
    
    txdat <- adjustLevels(txdat, bws$xdati)
    tydat <- adjustLevels(tydat, bws$ydati)
    
    if (!no.exy){
      exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
      eydat <- adjustLevels(eydat, bws$ydati, allowNewCells = TRUE)
      npKernelBoundsCheckEval(exdat, bws$ixcon, bws$cxkerlb, bws$cxkerub, argprefix = "cxker")
      npKernelBoundsCheckEval(eydat, bws$iycon, bws$cykerlb, bws$cykerub, argprefix = "cyker")
    }

  proper.slice.context <- list(
    allow.external = allow.external,
      txdat = txdat,
      tydat = tydat,
      exdat = if (no.exy) NULL else exdat,
      eydat = if (no.exy) NULL else eydat
    )

    ## grab the evaluation data before it is converted to numeric
    if(no.exy){
      txeval <- txdat
      tyeval <- tydat
    } else {
      txeval <- exdat
      tyeval <- eydat
    }

    ## at this stage, data to be sent to the c routines must be converted to
    ## numeric type.
    
    training.x <- txdat
    training.y <- tydat
    tydat = toMatrix(tydat)

    tyuno = tydat[, bws$iyuno, drop = FALSE]
    tycon = tydat[, bws$iycon, drop = FALSE]
    tyord = tydat[, bws$iyord, drop = FALSE]


    txdat = toMatrix(txdat)

    txuno = txdat[, bws$ixuno, drop = FALSE]
    txcon = txdat[, bws$ixcon, drop = FALSE]
    txord = txdat[, bws$ixord, drop = FALSE]

    if (!no.exy){
      eydat = toMatrix(eydat)

      eyuno = eydat[, bws$iyuno, drop = FALSE]
      eycon = eydat[, bws$iycon, drop = FALSE]
      eyord = eydat[, bws$iyord, drop = FALSE]


      exdat = toMatrix(exdat)

      exuno = exdat[, bws$ixuno, drop = FALSE]
      excon = exdat[, bws$ixcon, drop = FALSE]
      exord = exdat[, bws$ixord, drop = FALSE]
    } else {
      eyuno = data.frame()
      eycon = data.frame()
      eyord = data.frame()

      exuno = data.frame()
      excon = data.frame()
      exord = data.frame()
    }

    reg.spec <- npConditionalRegEngineSpec(bws, where = "npcdist")
    reg.engine <- reg.spec$reg.engine
    basis.engine <- reg.spec$basis.engine
    degree.engine <- reg.spec$degree.engine
    bernstein.engine <- reg.spec$bernstein.engine
    glp.gradient.order <- npConditionalGradientOrder(
      bws = bws,
      reg.engine = reg.engine,
      gradient.order = gradient.order,
      where = "npcdist"
    )
    lp.degree0.lc.gradient <- isTRUE(gradients) &&
      npGlpDegree0FirstDerivativeLcOk(
        regtype.engine = reg.engine,
        degree.engine = degree.engine,
        gradient.order = glp.gradient.order,
        ncon = bws$xncon
      )
    glp.gradient.available <- NULL
    glp.gradient.partial <- FALSE
    if (isTRUE(gradients) &&
        identical(reg.engine, "lp") &&
        (bws$xncon > 0L)) {
      glp.gradient.available <- npGlpGradientAvailability(
        regtype.engine = reg.engine,
        degree.engine = degree.engine,
        gradient.order = glp.gradient.order,
        ncon = bws$xncon
      )
      if (!any(glp.gradient.available) && (bws$xnuno + bws$xnord == 0L)) {
        npStopGlpGradientNoneAvailable(
          where = "npcdist",
          action = "compute",
          degree.engine = degree.engine,
          gradient.order = glp.gradient.order,
          available = glp.gradient.available,
          con.names = colnames(txdat)[bws$ixcon]
        )
      }
      glp.gradient.partial <- !lp.degree0.lc.gradient &&
        any(!glp.gradient.available)
      if (glp.gradient.partial && any(!glp.gradient.available)) {
        npWarnGlpGradientPartialAvailability(
          where = "npcdist",
          degree.engine = degree.engine,
          gradient.order = glp.gradient.order,
          available = glp.gradient.available,
          con.names = colnames(txdat)[bws$ixcon]
        )
      }
    }
    glp.categorical.effects <- npGlpCategoricalEffectsRequired(
      regtype.engine = reg.engine,
      degree.engine = degree.engine,
      ncat = bws$xnuno + bws$xnord,
      gradients = gradients
    )
    if (isTRUE(gradients) &&
        identical(reg.engine, "lp") &&
        (bws$xncon > 0L) &&
        !lp.degree0.lc.gradient &&
        all(degree.engine == 0L) &&
        (bws$xnuno + bws$xnord == 0L)) {
      stop("regtype='lp' with degree=0 does not support derivatives; use gradients=FALSE for fitted/predicted values")
    }
    if (isTRUE(gradients) &&
        identical(reg.engine, "lp") &&
        !glp.gradient.partial) {
      npValidateGlpGradientDegree(
        regtype.engine = reg.engine,
        degree.engine = degree.engine,
        gradient.order = glp.gradient.order,
        ncon = bws$xncon,
        where = "npcdist"
      )
    }

    reg.c <- npRegtypeToC(
      regtype = if (identical(reg.engine, "lp") && !lp.degree0.lc.gradient) "lp" else "lc",
      degree = if (lp.degree0.lc.gradient) rep.int(0L, bws$xncon) else degree.engine,
      ncon = bws$xncon,
      context = "npcdist"
    )
    degree.c <- if (bws$xncon > 0L) {
      as.integer(if (is.null(reg.c$degree)) rep.int(0L, bws$xncon) else reg.c$degree)
    } else {
      integer(0)
    }
    basis.code <- as.integer(npLpBasisCode(basis.engine))
  do.compiled.gradients <- isTRUE(gradients) && !glp.gradient.partial
  higher.se.request <- .np_conditional_higher_se_request(
    se, gradients, reg.engine, glp.gradient.order, glp.gradient.available)
    first.se.request <- if (!se) NULL else .np_conditional_first_se_request(
      gradients, glp.gradient.partial, degree.engine, glp.gradient.order,
      glp.gradient.available, lp.first.se.demand)
    cat.se.request <- if (!se) NULL else .np_conditional_cat_se_request(
      gradients, glp.gradient.partial, glp.categorical.effects,
      bws, cat.se.demand)

    native.xbw <- .npcdhat_physical_bandwidth(bws, "x")
    native.ybw <- .npcdhat_physical_bandwidth(bws, "y")
    myopti <- list(
        num_obs_train = tnrow,
        num_obs_eval = enrow,
        int_LARGE_SF = SF_ARB,
        BANDWIDTH_den_extern = switch(bws$type,
            fixed = BW_FIXED,
            generalized_nn = BW_GEN_NN,
            adaptive_nn = BW_ADAP_NN),
        int_MINIMIZE_IO=if (isTRUE(getOption("np.messages"))) IO_MIN_FALSE else IO_MIN_TRUE,
        xkerneval = switch(bws$cxkertype,
            gaussian = CKER_GAUSS + bws$cxkerorder/2 - 1,
            epanechnikov = CKER_EPAN + bws$cxkerorder/2 - 1,
            uniform = CKER_UNI,
            beta = CKER_COORDINATE
),
        ykerneval = switch(bws$cykertype,
            gaussian = CKER_GAUSS + bws$cykerorder/2 - 1,
            epanechnikov = CKER_EPAN + bws$cykerorder/2 - 1,
            uniform = CKER_UNI,
            beta = CKER_COORDINATE
),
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
        num_yuno = bws$ynuno,
        num_yord = bws$ynord,
        num_ycon = bws$yncon,
        num_xuno = bws$xnuno,
        num_xord = bws$xnord,
        num_xcon = bws$xncon,
        no.exy = no.exy,
        gradients = do.compiled.gradients,
        ymcv.numRow = attr(bws$ymcv, "num.row"),
        xmcv.numRow = attr(bws$xmcv, "num.row"),
        densOrDist = NP_DO_DIST,
        int_do_tree = if (beta.kernel) DO_TREE_NO else .npcdistbw_tree_code(
          bws = bws,
          ncon = bws$yncon + bws$xncon,
          ncat = bws$ynuno + bws$ynord + bws$xnuno + bws$xnord,
          fit.context = TRUE))
    myopti <- c(myopti, npConditionalKernelDescriptorOptions(bws),
                list(gnn.lp.fit.tree = .np_conditional_gnn_lp_fit_tree_eligible(bws) &&
                       identical(reg.c$code, REGTYPE_LP)))

    cxker.bounds.c <- npKernelBoundsMarshal(bws$cxkerlb[bws$ixcon], bws$cxkerub[bws$ixcon])
    cyker.bounds.c <- npKernelBoundsMarshal(bws$cykerlb[bws$iycon], bws$cykerub[bws$iycon])

    rows.plan <- .np_conditional_rows(bws, myopti, reg.c$code,
      .np_fit_columns(training.x, txdat), .np_fit_columns(training.y, tydat),
      .np_fit_columns(txeval, if (no.exy) txdat else exdat),
      .np_fit_columns(tyeval, if (no.exy) tydat else eydat),
      original = .np_profile_query(enrow, bws$xncon + bws$yncon, txeval, tyeval,
        eligible = (!no.exy || (enrow >= 32L && isTRUE(myopti$int_do_tree == DO_TREE_NO))) && is.null(higher.se.request) &&
          .np_profile_query_type(bws[["type", exact = TRUE]], no.exy) && !beta.kernel))
    query.map <- rows.plan[["query", exact = TRUE]]
    query.n <- enrow
    if (!is.null(query.map)) {
      query.n <- query.map$G
      myopti$num_obs_eval <- query.n
      if (no.exy) {
        myopti$no.exy <- FALSE
        exuno <- txuno
        exord <- txord
        excon <- txcon
        eyuno <- tyuno
        eyord <- tyord
        eycon <- tycon
      }
      eyuno <- eyuno[query.map$first,,drop=FALSE]
      eyord <- eyord[query.map$first,,drop=FALSE]
      eycon <- eycon[query.map$first,,drop=FALSE]
      exuno <- exuno[query.map$first,,drop=FALSE]
      exord <- exord[query.map$first,,drop=FALSE]
      excon <- excon[query.map$first,,drop=FALSE]
    }
    myout <- .np_with_nn_radius_context(.np_with_compiled_fit_progress(
      label = "Fitting conditional distribution",
      total = .np_condensdist_fit_total(bws = bws, tnrow = tnrow, enrow = query.n),
      handoff = fit.progress.handoff,
      handoff.detail = if (fit.progress.handoff) "starting" else NULL,
    .np_conditional_native_call(higher.se.request,
            as.double(tyuno), as.double(tyord), as.double(tycon),
            as.double(txuno), as.double(txord), as.double(txcon),
            as.double(eyuno), as.double(eyord), as.double(eycon),
            as.double(exuno), as.double(exord), as.double(excon),
            as.double(c(native.xbw[bws$ixcon], native.ybw[bws$iycon],
                        native.ybw[bws$iyuno], native.ybw[bws$iyord],
                        native.xbw[bws$ixuno], native.xbw[bws$ixord])),
            as.double(bws$ymcv), as.double(attr(bws$ymcv, "pad.num")),
            as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")),
            as.double(bws$nconfac), as.double(bws$ncatfac), as.double(bws$sdev),
            .np_fit_options(myopti, rows.plan, ".np.conditional.donors"),
            as.integer(query.n),
            as.integer(bws$xndim),
            as.double(cxker.bounds.c$lb),
            as.double(cxker.bounds.c$ub),
            as.double(cyker.bounds.c$lb),
            as.double(cyker.bounds.c$ub),
            as.integer(reg.c$code),
            as.integer(degree.c),
            as.integer(bernstein.engine),
            basis.code,
            first.se.request,
            cat.se.request,
            se, allow.external)
    ), continuous.names = c(bws[["xnames", exact = TRUE]][bws[["ixcon", exact = TRUE]]], bws[["ynames", exact = TRUE]][bws[["iycon", exact = TRUE]]]))
    myout <- .np_profile_density(myout, query.map, TRUE, FALSE)
    names(myout)[1] <- "condist"

    empty.rows <- attr(myout, ".np.empty.rows", exact = TRUE)

    base.rows <- attr(myout, ".np.empty.base.rows", exact = TRUE)

    first.se.native <- if (is.null(first.se.request)) NULL else myout$congerr
    if(gradients){
      if (!glp.gradient.partial) {
        myout$congrad = matrix(data=myout$congrad, nrow = enrow, ncol = bws$xndim, byrow = FALSE)
        rorder = numeric(bws$xndim)
        xidx <- seq_len(bws$xndim)
        rorder[c(xidx[bws$ixcon], xidx[bws$ixuno], xidx[bws$ixord])] <- xidx
        myout$congrad = myout$congrad[, rorder, drop = FALSE]

        if (se) {
          myout$congerr = matrix(data=myout$congerr, nrow = enrow, ncol = bws$xndim, byrow = FALSE)
          myout$congerr = myout$congerr[, rorder, drop = FALSE]
        }
      } else {
        myout$congrad <- matrix(NA_real_, nrow = enrow, ncol = bws$xndim)
        if (se) myout$congerr <- matrix(NA_real_, nrow = enrow, ncol = bws$xndim)
      }

      if (identical(reg.engine, "lp") && bws$xncon > 0L && !lp.degree0.lc.gradient) {
        cont.idx <- which(bws$ixcon)
        hat.gradient.idx <- if (glp.gradient.partial) {
          which(glp.gradient.available)
        } else {
          which(glp.gradient.order > 1L)
        }
        if (length(hat.gradient.idx)) {
          rhs <- rep.int(1.0, nrow(proper.slice.context$txdat))
          for (jj in hat.gradient.idx) {
            svec <- integer(bws$xncon)
            svec[jj] <- glp.gradient.order[jj]
            hat.args <- list(
              bws = bws,
              txdat = proper.slice.context$txdat,
              tydat = proper.slice.context$tydat,
              y = rhs,
              output = "apply",
              s = svec
            )
            if (!no.exy) {
              hat.args$exdat <- proper.slice.context$exdat
              hat.args$eydat <- proper.slice.context$eydat
            }
          if (!is.null(higher.se.request) && higher.se.request[jj]) {
            higher <- .np_conditional_higher_hat(hat.args, cdf = TRUE,
              base.rows = base.rows, allow.external = allow.external)
            myout$congrad[, cont.idx[jj]] <- as.vector(higher$value)
            myout$congerr[, cont.idx[jj]] <- .np_conditional_higher_se(
              myout[["variance_metadata", exact = TRUE]], higher$norm, enrow, base.rows)
          } else {
            myout$congrad[, cont.idx[jj]] <- as.vector(.np_conditional_higher_hat(hat.args, cdf = TRUE,
              base.rows = base.rows, allow.external = allow.external, return.norm = FALSE))
            if (se) myout$congerr[, cont.idx[jj]] <- NA_real_
          }
          }
        }
      }
      if ((glp.gradient.partial || glp.categorical.effects) &&
          (bws$xnuno + bws$xnord > 0L)) {
        cat.grad <- npConditionalCategoricalFirstDifferences(
          hat.fun = npcdisthat,
          bws = bws,
          txdat = proper.slice.context$txdat,
          tydat = proper.slice.context$tydat,
          exdat = proper.slice.context$exdat,
          eydat = proper.slice.context$eydat,
          where = "npcdist",
          allow.external = allow.external, base.rows = base.rows,
          .np.defer.empty.rows = TRUE,
          se.demand = if (se) cat.se.demand else FALSE
        )
        cat.rows <- attr(cat.grad, ".np.empty.rows", exact = TRUE)
        if (!is.null(cat.rows))
          empty.rows <- if (is.null(empty.rows)) cat.rows else pmax(empty.rows, cat.rows)
        cat.idx <- which(bws$ixuno | bws$ixord)
        myout$congrad[, cat.idx] <- cat.grad[, cat.idx, drop = FALSE]
        if (se) myout$congerr[, cat.idx] <- if (any(cat.se.demand))
          attr(cat.grad, ".np.categorical.se", exact = TRUE)[, cat.idx, drop = FALSE] else NA_real_
      }
    } else {
      myout$congrad = NA
      myout$congerr = if (se) NA else NULL
    }


    myout <- .np_conditional_merge_first_se(
      myout, first.se.native, first.se.request, bws, enrow)
    fit.elapsed <- proc.time()[3] - fit.start
    optim.time <- if (!is.null(bws$total.time) && is.finite(bws$total.time)) as.double(bws$total.time) else NA_real_
    total.time <- fit.elapsed + (if (is.na(optim.time)) 0.0 else optim.time)

    out <- condistribution(bws = bws,
                           xeval = txeval,
                           yeval = tyeval,
                           condist = myout$condist, conderr = myout$conderr,
                           congrad = myout$congrad, congerr = myout$congerr,
                           ntrain = tnrow, trainiseval = no.exy, gradients = gradients,
                           gradient.order = if (identical(reg.engine, "lp")) glp.gradient.order else NULL,
                           rows.omit = if (no.exy) train.rows.omit else eval.rows.omit,
                           train.rows.omit = train.rows.omit,
                           eval.rows.omit = if (no.exy) integer(0) else eval.rows.omit,
                           timing = bws$timing, total.time = total.time,
                           optim.time = optim.time, fit.time = fit.elapsed, se = se)
    out <- .np_profile_report(out, query.map, enrow, if (no.exy) "Training" else "Evaluation")
    if (no.exy && is.null(query.map)) out <- .np_profile_describe(out, "Training", txeval, tyeval)
    out <- .np_conditional_policy_stamp(out)
    out$nomad.time <- if (!is.null(bws$nomad.time) && is.finite(bws$nomad.time)) as.double(bws$nomad.time) else NA_real_
    out$powell.time <- if (!is.null(bws$powell.time) && is.finite(bws$powell.time)) as.double(bws$powell.time) else NA_real_

  if (!is.null(base.rows)) attr(out, ".np.empty.base.rows") <- base.rows
  out <- .np_condist_finalize_proper_object(
      object = out,
      proper = proper.args$proper.requested,
      proper.method = proper.args$proper.method,
      proper.control = proper.args$proper.control,
      slice.context = proper.slice.context,
      where = "npcdist()"
    )
  if (!is.null(base.rows)) attr(out, ".np.empty.base.rows") <- base.rows
  empty.rows <- .npreg_merge_empty_rows(empty.rows,
    attr(out, ".np.empty.rows", exact = TRUE))
  result <- .npreg_finish_empty_rows(out, empty.rows,
    omitted = if (no.exy) integer(0) else eval.rows.omit,
    defer = defer.empty, owner = "npcdist")
  .np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors)


  }

npcdist.default <- function(bws, txdat, tydat, nomad = FALSE, ...){
  grid.vectors <- list()
  .npRmpi_require_active_slave_pool(where = "npcdist()")
  if (.npRmpi_master_local_entry_needed()) {
    .np.local.entry <- new.env(parent=emptyenv())
    on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
    .npRmpi_local_entry_begin(.np.local.entry)
  }
  .npRmpi_guard_no_auto_object_in_manual_bcast(bws, where = "npcdist()")
  nomad <- npValidateNomadControl(nomad, "nomad")
  sc <- .np_formula_default_call(sys.call(), sys.function(), parent.frame())
  sc.names <- names(sc)

  ## here we check to see if the function was called with tdat =
  ## if it was, we need to catch that and map it to dat =
  ## otherwise the call is passed unadulterated to npudensbw

  bws.named <- any(sc.names == "bws")
  txdat.named <- any(sc.names == "txdat")
  tydat.named <- any(sc.names == "tydat")

  no.bws <- missing(bws)
  no.txdat <- missing(txdat)
  no.tydat <- missing(tydat)
  has.explicit.bws <- (!no.bws) && isa(bws, "condbandwidth")
  bws.formula <- (!no.bws) && inherits(bws, "formula")
  if (!missing(txdat) && "data" %in% sc.names)
    .np_data_argument_preflight(substitute(txdat), "txdat", sys.call(), parent.frame(), value = txdat)
  txdat.formula <- (!no.txdat) && inherits(txdat, "formula")
  dots <- .np_formula_dispatch_args(
    NULL, substitute(list(...))[-1L], environment())
  dots.formula <- (length(dots) > 0L && inherits(dots[[1L]], "formula")) ||
    (!is.null(dots$formula) && inherits(dots$formula, "formula"))
  regtype.request <- if (has.explicit.bws) {
    if (is.null(bws$regtype.engine)) {
      if (is.null(bws$regtype)) "lc" else as.character(bws$regtype)
    } else {
      as.character(bws$regtype.engine)
    }
  } else if ("regtype" %in% sc.names) {
    as.character(eval(sc$regtype, parent.frame()))
  } else {
    "lc"
  }
  bwtype.request <- if (has.explicit.bws) {
    if (is.null(bws$type)) "fixed" else as.character(bws$type)
  } else if ("bwtype" %in% sc.names) {
    as.character(eval(sc$bwtype, parent.frame()))
  } else {
    "fixed"
  }
  uses.nomad.degree.search <- FALSE
  if (!has.explicit.bws && !bws.formula && !txdat.formula && !dots.formula) {
    sc.bw.dispatch <- sc
    sc.bw.dispatch[[1]] <- quote(npcdistbw)
    ostxy.dispatch <- c("txdat", "tydat")
    nstxy.dispatch <- c("xdat", "ydat")
    m.txy.dispatch <- match(ostxy.dispatch, names(sc.bw.dispatch), nomatch = 0)
    if (any(m.txy.dispatch > 0))
      names(sc.bw.dispatch)[m.txy.dispatch] <- nstxy.dispatch[m.txy.dispatch > 0]
    sc.bw.dispatch$newdata <- NULL
    sc.bw.dispatch$exdat <- NULL
    sc.bw.dispatch$eydat <- NULL
    sc.bw.dispatch$gradients <- NULL
    sc.bw.dispatch$gradient.order <- NULL
    sc.bw.dispatch$proper <- NULL
    sc.bw.dispatch$proper.method <- NULL
    sc.bw.dispatch$proper.control <- NULL
    uses.nomad.degree.search <- .np_bw_call_uses_nomad_degree_search(
      sc.bw.dispatch,
      caller_env = parent.frame()
    )
  }
  keep_local_cvls_nn <- if (has.explicit.bws) {
    identical(bws$method, "cv.ls") &&
      (identical(bwtype.request[1L], "adaptive_nn") ||
       ((identical(regtype.request[1L], "lp") || identical(regtype.request[1L], "ll")) &&
        identical(bwtype.request[1L], "generalized_nn")))
  } else {
    (identical(regtype.request[1L], "lp") || identical(regtype.request[1L], "ll")) &&
      identical(bwtype.request[1L] %in% c("generalized_nn", "adaptive_nn"), TRUE)
  }
  if (has.explicit.bws &&
      .npRmpi_autodispatch_active() &&
      !npNomadControlRequested(nomad) &&
      !isTRUE(getOption("npRmpi.local.regression.mode", FALSE)) &&
      !.npRmpi_session_has_active_pool(comm = 1L)) {
    result <- .npRmpi_with_local_cdist_eval(.npRmpi_eval_without_dispatch(match.call(), parent.frame()))
    return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors, keep.literal.training = TRUE))
  }
  if (.npRmpi_autodispatch_active() &&
      (missing(bws) || "bws" %in% names(sc)) &&
      !npNomadControlRequested(nomad) &&
      !uses.nomad.degree.search &&
      !keep_local_cvls_nn &&
      !bws.formula &&
      !txdat.formula &&
      !dots.formula) {
    result <- .npRmpi_autodispatch_call(.np_omit_missing_na_call(match.call(), environment()), parent.frame(), owner.name = "npcdist.default")
    return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors, keep.literal.training = TRUE))
  }

  ## autodispatch normalizes calls via match.call(), which can turn an
  ## originally unnamed formula first argument into named bws=... .
  ## Preserve legacy formula behavior by rewriting npcdistbw() call shape.
  if (bws.named && no.txdat && no.tydat && inherits(bws, "formula")) {
    sc$`bws` <- NULL
    sc$formula <- bws
    sc.bw <- sc
    sc.bw[[1]] <- quote(npcdistbw)
    bws.named <- FALSE
  } else {
    sc.bw <- sc
    sc.bw[[1]] <- quote(npcdistbw)
  }

  ## if bws was passed in explicitly, do not compute bandwidths
    
  if(txdat.named) {
    if ("data" %in% sc.names)
      .np_data_argument_preflight(substitute(txdat), "txdat", sys.call(), parent.frame(), value = txdat)
    # Preserve vector syntax before coercion gives it the formal's name.
    original.name <- if (is.null(dim(txdat)))
      paste(deparse(.np_formula_dot_expression(substitute(txdat), parent.frame())), collapse = "") else NULL
    grid.vectors$txdat <- .np_grid_vector(txdat)
    txdat <- toFrame(txdat)
    if (!is.null(original.name)) names(txdat) <- original.name
  }

  if(tydat.named) {
    if ("data" %in% sc.names)
      .np_data_argument_preflight(substitute(tydat), "tydat", sys.call(), parent.frame(), value = tydat)
    # Preserve vector syntax before coercion gives it the formal's name.
    original.name <- if (is.null(dim(tydat)))
      paste(deparse(.np_formula_dot_expression(substitute(tydat), parent.frame())), collapse = "") else NULL
    grid.vectors$tydat <- .np_grid_vector(tydat)
    tydat <- toFrame(tydat)
    if (!is.null(original.name)) names(tydat) <- original.name
  }

  if(bws.named && !bws.formula){
    sc.bw$bandwidth.compute <- FALSE
  }

  ostxy <- c('txdat','tydat')
  nstxy <- c('xdat','ydat')
  
  m.txy <- match(ostxy, names(sc.bw), nomatch = 0)

  if(any(m.txy > 0)) {
    names(sc.bw)[m.txy] <- nstxy[m.txy > 0]
  }
  sc.bw$newdata <- NULL
  sc.bw$exdat <- NULL
  sc.bw$eydat <- NULL
  sc.bw$gradients <- NULL
  sc.bw$gradient.order <- NULL
  sc.bw$se <- NULL
  sc.bw$proper <- NULL
  sc.bw$proper.method <- NULL
  sc.bw$proper.control <- NULL
  sc.bw <- .np_public_dots_filter_call(sc.bw, "npcdistbw")
  formula.input <- .np_formula_dispatch_args(
    NULL, substitute(list(...))[-1L], environment())[["formula", exact = TRUE]]
  frame.state <- if (!has.explicit.bws &&
      (bws.formula || (!no.txdat && inherits(txdat, "formula")) ||
       inherits(formula.input, "formula"))) new.env(parent = emptyenv()) else NULL
  if (!is.null(frame.state)) {
    sc.bw$.np.formula.state <- frame.state
    on.exit(rm(list = ls(frame.state, all.names = TRUE), envir = frame.state), add = TRUE)
  }
    
  use.outer.bandwidth.progress <- !.np_bw_call_uses_nomad_degree_search(
    sc.bw,
    caller_env = parent.frame()
  )

  tbw <- if (!has.explicit.bws) {
    if (use.outer.bandwidth.progress) {
      .np_progress_select_bandwidth_enhanced(
        "Selecting conditional distribution bandwidth",
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
      )
    } else {
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
    }
  } else {
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
  }

  call.args <- list(bws = tbw)
  if (!is.null(frame.state)) call.args$.np.formula.state <- frame.state
  if (no.bws) {
    if (is.null(frame.state)) {
      call.args$txdat <- txdat
      call.args$tydat <- tydat
    }
  } else {
    if (txdat.named) call.args$txdat <- txdat
    if (tydat.named) call.args$tydat <- tydat
    if ((!bws.named) && (!txdat.named) && (!no.tydat) && (!tydat.named)) {
      call.args <- c(call.args, list(tydat))
    }
  }
  if (!has.explicit.bws)
    call.args$.np_fit_progress_handoff <- TRUE
  fit.dots <- if (!is.null(tbw[["formula", exact = TRUE]]))
    .np_formula_options(.np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment()), "npcdist.default")
  else .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
  result <- do.call(npcdist, c(call.args, fit.dots))
  .np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors, keep.literal.training = TRUE)
}
