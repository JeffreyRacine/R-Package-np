.np_plot_regression_envelope_routes <- function(bws, new.bias, requested, effective,
                                                method, band, law, wild, gradients, gradient.order) {
  # Read the requested construction before an omitted choice resolves to absolute.
  explicit.mammen <- new.bias &&
    requested %in% c("absolute", "basic-local-envelope") &&
    identical(method, "bootstrap") &&
    band %in% c("simultaneous", "pointwise", "bonferroni", "all") &&
    law == "wild" &&
    wild == "mammen" &&
    (!gradients || all(gradient.order[bws$icon] == 1L))
  explicit.ann <- explicit.mammen && .np_bias_beta_nn_mean(bws, "adaptive_nn", 1L)
  explicit.nn <- explicit.mammen && .np_bias_explicit_nn_target(bws, gradients)
  if (new.bias && identical(requested, "basic-local-envelope") &&
      identical(method, "bootstrap") &&
      band %in% c("simultaneous", "pointwise", "bonferroni", "all") &&
      (!gradients || all(gradient.order[bws$icon] == 1L)) &&
      .np_bias_gnn_local_pairs(bws, gradients, law,
                               requested))
    explicit.nn <- TRUE
  if (explicit.nn && identical(bws[["ckertype"]], "gaussian"))
    explicit.nn <- identical(effective, "basic-local-envelope") ||
      (!gradients && explicit.mammen && identical(bws[["type"]], "generalized_nn") &&
       identical(effective, "absolute"))
  if (explicit.nn && .np_bias_beta_nn_mean(bws, "adaptive_nn", 3L))
    explicit.nn <- band %in% c("simultaneous", "bonferroni") &&
      identical(effective, "basic-local-envelope")
  if (explicit.nn && gradients && identical(bws[["ckertype"]], "beta") &&
      identical(bws[["type"]], "generalized_nn") && isTRUE(bws[["degree"]] == 2L))
    explicit.nn <- band %in% c("pointwise", "simultaneous") ||
      identical(effective, "basic-local-envelope")
  wild.local.envelope <- identical(effective,"basic-local-envelope") &&
    law=="wild" &&
    wild=="mammen"
  if (effective %in% c("basic-envelope", "basic-local-envelope") &&
      !((law %in% c("inid", "fixed", "geom") &&
         (identical(bws[["type", exact=TRUE]], "fixed") ||
          (.np_bias_regression_nn_zero(bws, c("epanechnikov", "uniform", "beta")) ||
           .np_bias_regression_nn_first_order(bws, "epanechnikov")) ||
          (identical(effective, "basic-local-envelope") &&
           bws[["type", exact=TRUE]] %in% c("generalized_nn", "adaptive_nn")))) ||
        (wild.local.envelope &&
         (explicit.ann || explicit.nn || .np_bias_beta_gnn_mean(bws) || identical(bws[["type", exact=TRUE]], "fixed") ||
          (.np_bias_regression_nn_zero(bws, c("epanechnikov", "uniform", "beta")) ||
           .np_bias_regression_nn_first_order(bws, "epanechnikov"))))))
    stop("basic-envelope requires inid, fixed or geom and fixed-bandwidth regression, degree-zero Epanechnikov/uniform/beta NN or first-order Epanechnikov NN; basic-local-envelope also supports other qualified NN pairs or qualified fixed/NN Mammen", call.=FALSE)
  list(nn=explicit.nn, ann=explicit.ann)
}

.np_plot_regression_section_ylab <- function(response, predictor, gradients, categorical, order) {
  if (!gradients)
    return(paste("", response))
  if (categorical)
    return(paste("Delta", response, "/ Delta", predictor))
  if (order > 1L)
    return(paste0("d^", order, " ", response, " / d ", predictor, "^", order))
  paste("d", response, "/ d", predictor)
}

.np_plot_rbandwidth_engine <-
  function(bws,
           xdat,
           ydat,
           fit.mean.train = NULL,
           data = NULL,
           xq = 0.5,
           xtrim = 0.0,
           neval = 50,
           common.scale = TRUE,
           perspective = TRUE,
           renderer = c("base", "rgl"),
           gradients = FALSE,
           gradient.order = 1L,
           main = NULL,
           type = NULL,
           border = NULL,
           cex = NULL,
           cex.axis = NULL,
           cex.lab = NULL,
           cex.main = NULL,
           cex.sub = NULL,
           col = NULL,
           ylab = NULL,
           xlab = NULL,
           zlab = NULL,
           sub = NULL,
           ylim = NULL,
           xlim = NULL,
           zlim = NULL,
           lty = NULL,
           lwd = NULL,
           theta = 0.0,
           phi = 20.0,
           view = c("rotate","fixed"),
           plot.behavior = c("plot","plot-data","data"),
           plot.errors.method = c("none","bootstrap","asymptotic"),
           plot.errors.boot.num = 9999,
           plot.errors.boot.method = c("wild", "inid", "fixed", "geom"),
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.wild = c("mammen", "rademacher"),
           plot.errors.boot.blocklen = NULL,
           plot.errors.center = c("estimate", "bias-corrected"),
           plot.errors.type = c("pmzsd","pointwise","bonferroni","simultaneous","all"),
           plot.errors.alpha = 0.05,
           plot.errors.style = c("band","bar"),
           plot.errors.bar = c("|","I"),
           plot.errors.bar.num = min(neval,25),
           plot.bxp = FALSE,
           plot.bxp.out = TRUE,
           plot.par.mfrow = TRUE,
           plot.data.overlay = TRUE,
           plot.rug = FALSE,
           ...,
           random.seed, .np.empty.report = NULL, .np.shape = NULL, gaussian.draws = 9999L,
           bias.control = NULL, plot.errors.boot.calibration = "default", .require.sd = FALSE, .ordinary.sd = FALSE){

    if (.np_data_formal_supplied(sys.call(), sys.function()))
      .np_plot_data_error()

    shape.display <- NULL
    saved.plot.style <- list(xlab = xlab, ylab = ylab,
        main = main, sub = sub, xlim = xlim, ylim = ylim, col = col,
        lty = lty, lwd = lwd, type = type,
        theta = theta, phi = phi, zlab = zlab, zlim = zlim)
    saved.common.ylim <- NULL
    publish.plot <- function(value) {
      attr(value,"np.reg.recipe") <- list(method=plot.errors.method, band=plot.errors.type,
        iterated=new.bias, calibration=effective.calibration,
        bootstrap=plot.errors.boot.method, wild=plot.errors.boot.wild)
      if (!is.null(shape.display)) {
        attr(value, "np.shape.plot") <- shape.display
        saved.plot.style <- utils::modifyList(list(main = "", xlab = gen.label(bws$xnames[1L], "X1"),
          ylab = .np_plot_regression_section_ylab(gen.label(bws$ynames, "Conditional Mean"),
            gen.label(bws$xnames[1L], "X1"), gradients, FALSE, 1L)),
          Filter(Negate(is.null), c(saved.plot.style, list(cex.axis = cex.axis, cex.lab = cex.lab,
            cex.main = cex.main, cex.sub = cex.sub))))
      }
      .np_plot_data_publish_display(value,
      coordinates = xdat, roles = rep("X", ncol(xdat)), response = observed.y,
      overlay = isTRUE(plot.data.overlay) && !gradients, rug = plot.rug,
      resampling = if (plot.errors.method == "bootstrap")
        list(law = plot.errors.boot.method,
             block_length = if (plot.errors.boot.method %in% c("fixed", "geom")) plot.errors.boot.blocklen,
             wild_multiplier = if (plot.errors.boot.method == "wild") plot.errors.boot.wild),
      common_ylim = saved.common.ylim, surface_zlim = zlim, legend = plot.legend,
      axes = list(X = bws$xnames), value_label = gen.label(bws$ynames, "Conditional Mean"),
      caption = if (!sub.supplied && plot.errors.method != "none")
        list(band = plot.errors.type, construction = interval.construction),
      style = utils::modifyList(plot.user.args, saved.plot.style),
      points_args = points.user.args, boxplot = plot.bxp,
      interval_style = list(style = plot.errors.style, bar = plot.errors.bar,
        bar_num = plot.errors.bar.num, boxplot_outliers = plot.bxp.out))
    }

    sub.supplied <- !missing(sub)

    reg.spec <- npValidatedConditionalRegSpec(
      bws,
      where = "plot.rbandwidth()",
      ncon.field = "ncon"
    )
    plot.gradient.order.label <- rep.int(1L, bws$ndim)
    plot.gradient.available <- rep.int(TRUE, bws$ndim)
    if (gradients && reg.spec$regtype %in% c("lc", "ll")) {
      npValidateFirstDerivativeOrder(
        regtype = reg.spec$regtype,
        gradient.order = gradient.order,
        ncon = bws$ncon,
        argname = "gradient.order",
        where = "plot.rbandwidth()"
      )
    }
    if (gradients && identical(reg.spec$regtype, "lp")) {
      go <- npValidateGlpGradientOrder(regtype = reg.spec$regtype,
                                       gradient.order = gradient.order,
                                       ncon = bws$ncon)
      if (length(go))
        plot.gradient.order.label[which(bws$icon)] <- go
      if (bws$ncon > 0L) {
        available <- npGlpGradientAvailability(
          regtype.engine = reg.spec$regtype.engine,
          degree.engine = reg.spec$degree.engine,
          gradient.order = go,
          ncon = bws$ncon
        )
        plot.gradient.available[which(bws$icon)] <- available
        if (!any(plot.gradient.available)) {
          npStopGlpGradientNoneAvailable(
            where = "plot.rbandwidth()",
            action = "plot",
            degree.engine = reg.spec$degree.engine,
            gradient.order = go,
            available = available,
            con.names = bws$xnames[bws$icon]
          )
        }
        if (any(!available)) {
          npWarnGlpGradientPartialAvailability(
            where = "plot.rbandwidth()",
            degree.engine = reg.spec$degree.engine,
            gradient.order = go,
            available = available,
            con.names = bws$xnames[bws$icon]
          )
        }
      }
    }

    engine.ctx <- .np_plot_engine_begin(plot.par.mfrow = plot.par.mfrow)
    plot.par.mfrow <- engine.ctx$plot.par.mfrow
    scalar_default <- .np_plot_scalar_default

    dots <- list(...)
    plot.legend <- if ("legend" %in% names(dots)) dots$legend else TRUE
    plot.user.args <- .np_plot_user_args(dots, "plot")
    points.user.args <- .np_plot_user_args(dots, "points")
    persp.user.args <- .np_plot_user_args(dots, "persp")
    bxp.user.args <- .np_plot_user_args(dots, "bxp")
    rgl.controls <- .np_plot_rgl_controls(dots, legend = plot.legend)
    if (!is.null(cex)) {
      if (is.null(plot.user.args$cex)) plot.user.args$cex <- cex
      if (is.null(points.user.args$cex)) points.user.args$cex <- cex
      if (is.null(bxp.user.args$cex)) bxp.user.args$cex <- cex
    }
    overlay.col <- points.user.args$col
    overlay.points.args <- points.user.args

    bxp.args <- bxp.user.args
    if (!is.null(col)) bxp.args$col <- col
    if (!is.null(lty)) bxp.args$lty <- lty
    if (!is.null(lwd)) bxp.args$lwd <- lwd
    if (!is.null(border)) bxp.args$border <- border

    miss.xy = c(missing(xdat),missing(ydat))
    
    if (any(miss.xy) && !all(miss.xy))
      stop("one of, but not both, xdat and ydat was specified")
    else if(all(miss.xy) && !is.null(bws$formula)){
      tt <- terms(bws)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(bws$call), nomatch = 0)
    tmf <- bws$call[c(1,m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    mf.args <- as.list(tmf)[-1L]
    umf <- tmf <- .np_bws_formula_model_frame(bws, mf.args)

      ydat <- model.response(tmf)
      .np_plot_require_response(ydat, bws, "plot.rbandwidth")
      xdat <- tmf[, .np_formula_term_names(attr(attr(tmf, "terms"),"term.labels")), drop = FALSE]
    } else {
      if(all(miss.xy) && (!is.null(bws$call) ||
         !is.null(bws[[".np.native.training", exact = TRUE]]))){
        xdat <- data.frame(.np_eval_bws_call_arg(bws, "xdat"))
        ydat = .np_eval_bws_call_arg(bws, "ydat")
      }
          
      .np_plot_require_response(ydat, bws, "plot.rbandwidth")

      ## catch and destroy NA's
      xdat = toFrame(xdat)
      keep.rows <- rep_len(TRUE, nrow(xdat))
      rows.omit <- attr(na.omit(data.frame(xdat, ydat)), "na.action")
      if (length(rows.omit) > 0L)
        keep.rows[as.integer(rows.omit)] <- FALSE

      if (!any(keep.rows))
        stop("Data has no rows without NAs")

      xdat <- .np_data_rows(xdat, keep.rows)
      ydat <- .np_data_rows(ydat, keep.rows, frame = FALSE)
    }

    observed.y <- ydat
    if (!is.null(.np.shape)) {
      s <- .np.shape$state
      same.x <- if (is.null(s$ordinal)) identical(as.double(xdat[[1L]]), s$sample) else
        identical(xdat[[1L]], s$x[[1L]])
      if (!same.x ||
          !isTRUE(all.equal(as.double(observed.y), s$y, tolerance = 8 * .Machine$double.eps)))
        stop("shape must use the original regression training data", call. = FALSE)
    }

    xq = double(bws$ndim)+xq
    xtrim = .np_plot_recycle_xtrim(xtrim, bws$ndim)

    if (missing(plot.errors.method) &
        any(!missing(plot.errors.boot.num), !missing(plot.errors.boot.method),
            !missing(plot.errors.boot.nonfixed),
            !missing(plot.errors.boot.blocklen))){
      stop(
        "errors must be set to \"bootstrap\" when bootstrap controls are supplied",
        call. = FALSE
      )
    }

    
    error.request <- .np_plot_normalize_error_request(plot.errors.method,
                                                      plot.errors.type)
    bias.request <- identical(as.character(plot.errors.center)[1L],"bias-corrected") &&
      error.request$method %in% c("asymptotic","bootstrap")
    bias.control <- .np_plot_legacy_bias_control(plot.errors.boot.calibration,
      bias.control, "regression", as.character(plot.errors.center)[1L], error.request$method)
    if (!is.null(bias.control) && !inherits(bias.control,"np_bias_control"))
      stop("bias.control must be created by np_bias_control()",call.=FALSE)
    if (!is.null(bias.control) && !bias.request)
      stop("bias.control requires center='bias-corrected' and inference errors",call.=FALSE)
    percentile.request <- identical(plot.errors.boot.calibration, "smoothed-percentile")
    if (percentile.request && missing(plot.errors.boot.method)) plot.errors.boot.method <- "residual"
    default.bias <- bias.request && is.null(bias.control)
    if (default.bias) bias.control <- if (percentile.request)
      np_bias_control(adaptation="none") else np_bias_control()
    if (bias.request) bias.control <- .np_bias_validate_control(bias.control)
    new.bias <- bias.request && identical(bias.control[["construction"]],"iterated")
    interval.construction <- if (.ordinary.sd) "ordinary-bootstrap-sd" else
      if (percentile.request) "smoothed-percentile" else if (new.bias) "iterated"
    if (!is.character(plot.errors.boot.calibration) || length(plot.errors.boot.calibration)!=1L ||
        is.na(plot.errors.boot.calibration) ||
        !plot.errors.boot.calibration %in% c("default","absolute","separate-tails","tail-envelope","basic-envelope","basic-local-envelope","symmetric-sd","asymmetric-sd","smoothed-percentile","legacy"))
      stop("invalid bootstrap calibration control",call.=FALSE)
    if (!plot.errors.boot.calibration %in% c("default","legacy") &&
        (!new.bias || error.request$method!="bootstrap" || error.request$type=="pmzsd"))
      stop("explicit bootstrap calibration requires iterated bias-corrected regression and empirical bands",call.=FALSE)
    effective.calibration <- if (new.bias) .np_bias_regression_calibration(bws,
      plot.errors.boot.calibration, error.request$method, error.request$type,
      as.character(plot.errors.boot.method)[1L], as.character(plot.errors.boot.wild)[1L],
      gradients = gradients, gradient.order = plot.gradient.order.label,
      default.controls = default.bias && missing(plot.errors.boot.wild)) else
      plot.errors.boot.calibration
    if (.require.sd && !(new.bias && is.null(.np.shape) &&
        isTRUE(bws$nuno == 0L &&
        ((bws$ncon == 1L && bws$nord == 0L) ||
         (bws$nord == 1L &&
          (bws$ncon == 1L || (bws$ncon == 0L && identical(bws$regtype, "lc"))) &&
          (error.request$method == "asymptotic" ||
           (identical(as.character(plot.errors.boot.method)[1L], "wild") &&
            identical(as.character(plot.errors.boot.wild)[1L], "mammen")))))) &&
        identical(bws$type,"fixed") && identical(bws$ckertype,"gaussian") &&
        identical(bws$ckerbound,"none") && isTRUE(bws$ckerorder == 2L) &&
        identical(effective.calibration,"absolute")))
      stop("This corrected plot has no verified SD construction. Omit interval to retain automatic selection.", call.=FALSE)
    routes <- .np_plot_regression_envelope_routes(bws, new.bias, plot.errors.boot.calibration,
      effective.calibration, error.request$method, error.request$type,
      as.character(plot.errors.boot.method)[1L], as.character(plot.errors.boot.wild)[1L],
      gradients, plot.gradient.order.label)
    if (bias.request && !new.bias && error.request$method=="asymptotic")
      stop("legacy bias correction requires errors='bootstrap'",call.=FALSE)
    if (new.bias && isTRUE(.npRmpi_autodispatch_called_from_bcast()))
      stop("iterated bias inference requires coordinator context; call plot from the master",call.=FALSE)
    if (new.bias && plot.bxp)
      stop("factor.boxplot is unavailable for iterated bias-corrected intervals",call.=FALSE)
    if (new.bias && as.character(plot.errors.boot.nonfixed)[1L]!="exact")
      stop("nonfixed='frozen' controls legacy resampling; omit it for iterated correction",call.=FALSE)
    if (percentile.request) {
      .np_reg_percentile_admit(bws, bias.control, plot.errors.alpha, plot.errors.boot.num,
        plot.errors.boot.method, plot.errors.boot.blocklen)
      if (gradients && any(plot.gradient.order.label[which(bws$icon)] != 1L))
        stop("regression smoothed-percentile supports first derivatives only", call.=FALSE)
      if (!identical(as.character(plot.errors.boot.wild)[1L], "mammen"))
        stop("wild weight controls do not apply to regression smoothed-percentile", call.=FALSE)
    }
    joint.request <- identical(error.request$method, "asymptotic") &&
      error.request$type %in% c("simultaneous", "all") && !new.bias
    if (!missing(gaussian.draws) && !joint.request && !(new.bias && error.request$method=="asymptotic"))
      stop("gaussian.draws requires asymptotic simultaneous or all bands", call. = FALSE)
    joint.eligible <- FALSE
    joint.residual <- NULL
    if (joint.request) {
      if (isTRUE(.npRmpi_autodispatch_called_from_bcast()))
        stop("asymptotic joint bands require coordinator context in an active session or attach pool; they cannot run inside mpi.bcast.cmd(...)",
             call. = FALSE)
      gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
      joint.eligible <- .np_plot_regression_joint_supported(bws)
    }
    normalized.opts <- .np_plot_normalize_common_options(
      plot.behavior = plot.behavior,
      plot.errors.method = plot.errors.method,
      plot.errors.boot.method = plot.errors.boot.method,
      plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
      plot.errors.boot.wild = plot.errors.boot.wild,
      plot.errors.boot.blocklen = plot.errors.boot.blocklen,
      plot.errors.center = plot.errors.center,
      plot.errors.type = plot.errors.type,
      plot.errors.alpha = plot.errors.alpha,
      plot.errors.style = plot.errors.style,
      plot.errors.bar = plot.errors.bar,
      xdat = xdat,
      common.scale = common.scale,
      ylim = ylim,
      allow_asymptotic_simultaneous = joint.eligible || new.bias,
      error.request = error.request,
      allow_asymptotic_bias = new.bias,
      defer_block_selection = new.bias, allow_residual = percentile.request
    )

    plot.behavior <- .npRmpi_plot_behavior_for_rank(normalized.opts$plot.behavior)
    # Data-only evaluation does not own the caller's graphics state.
    if (plot.behavior != "data")
      on.exit(.np_plot_restore_par(engine.ctx$oldpar), add = TRUE)
    plot.errors.method <- normalized.opts$plot.errors.method
    plot.errors.boot.method <- normalized.opts$plot.errors.boot.method
    plot.errors.boot.nonfixed <- normalized.opts$plot.errors.boot.nonfixed
    plot.errors.boot.wild <- normalized.opts$plot.errors.boot.wild
    plot.errors.boot.blocklen <- normalized.opts$plot.errors.boot.blocklen
    plot.errors.center <- normalized.opts$plot.errors.center
    plot.errors.type <- normalized.opts$plot.errors.type
    plot.errors.alpha <- normalized.opts$plot.errors.alpha
    plot.errors.style <- normalized.opts$plot.errors.style
    plot.errors.bar <- normalized.opts$plot.errors.bar
    common.scale <- normalized.opts$common.scale
    plot.errors <- normalized.opts$plot.errors
    bias.state <- if(new.bias).np_plot_activity_run("Preparing regression bias correction",
      .np_bias_regression_prepare(bws,xdat,ydat,bias.control,adapt=TRUE,
        explicit.nn=routes$nn, explicit.ann.mean=routes$ann && !gradients, explicit.ann.slope=routes$ann && gradients,
        calibration=effective.calibration,
        gradient.order=if(gradients)plot.gradient.order.label[which(bws$icon)] else NULL,
        law=if(percentile.request)"mammen" else if(plot.errors.method=="asymptotic")"gaussian" else
          if(plot.errors.boot.method=="wild")plot.errors.boot.wild else plot.errors.boot.method)) else NULL
    bias.capture <- !is.null(bias.state$adaptation) || !is.null(bias.state$local.inference) || !is.null(bias.state$main.capture)
    pairs.capture <- !is.null(bias.state$main.capture) && .np_bias_pairs_capture(bias.state)
    resolution.context <- if(new.bias) new.env(parent=emptyenv()) else NULL
    if(new.bias) {
      resolution.context$rows <- list();resolution.context$success <- FALSE
      on.exit(if(resolution.context$success) {
        if (percentile.request) {
          messages <- resolution.context$percentile.messages
          withCallingHandlers(.np_band_resolution_warn(resolution.context$rows), warning=function(w) {
            messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning")
          })
          if (length(messages)) warning(paste(unique(messages), collapse="; "), call.=FALSE)
        } else .np_band_resolution_warn(resolution.context$rows)
      },add=TRUE)
    }
    first.render <- .np_plot_first_render_state()
    on.exit(.np_plot_activity_end(first.render$activity), add = TRUE)
    overlay.ok <- .np_plot_overlay_enabled(
      plot.data.overlay = plot.data.overlay,
      plot.behavior = plot.behavior,
      gradients = gradients,
      plot.data.overlay.missing = missing(plot.data.overlay)
    )
    include.overlay.range <- overlay.ok ||
      (plot.behavior == "data" && isTRUE(plot.data.overlay) && !gradients)
    engine.trace <- function(event, fields = list()) {
      .npRmpi_bootstrap_transport_trace(
        what = "rbandwidth.engine",
        event = event,
        fields = fields
      )
    }
    rbw_hat_apply <- function(eval.df, s.vec = NULL) {
      hat.args <- list(
        bws = bws,
        txdat = xdat,
        exdat = eval.df,
        y = ydat,
        output = "apply"
      )
      if (!is.null(s.vec))
        hat.args$s <- as.integer(s.vec)
      # Keep the incumbent hat-apply owner. Only public LL/LP point rows
      # use its qualified empty-row policy; required bootstrap fits stay strict.
      value <- do.call(npreghat.rbandwidth,
        c(hat.args, list(.np.require.finite = !(bws$regtype %in% c("ll", "lp")),
                         .np.defer.empty.rows = TRUE)))
      flags <- attr(value, ".np.empty.rows", exact = TRUE)
      .npreg_publish_plot_rows(as.vector(value), flags, report = .np.empty.report)
    }
    surface.supported <- isTRUE((bws$ncon + bws$nord == 2) &&
                                (bws$nuno == 0) &&
                                !any(xor(bws$xdati$iord, bws$xdati$inumord)))
    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "plot.rbandwidth()",
      perspective = perspective,
      supported.route = surface.supported,
      view = as.character(view)[1L],
      gradients = gradients,
      plot.errors.method = plot.errors.method,
      plot.data.overlay = overlay.ok,
      plot.behavior = plot.behavior,
      allow.plot.errors = TRUE,
      allow.plot.data.overlay = TRUE
    )
    plot.rug <- .np_plot_validate_rug_request(
      plot.rug = plot.rug,
      route = "plot.rbandwidth()",
      supported.route = if (identical(renderer, "rgl")) {
        isTRUE(surface.supported && perspective)
      } else {
        TRUE
      },
      renderer = renderer,
      reason = if (identical(renderer, "rgl")) {
        "supported rgl surface routes"
      } else {
        "supported base plot routes"
      }
    )

    if (surface.supported && perspective && !gradients &&
        !any(xor(bws$xdati$iord, bws$xdati$inumord))){

      view = match.arg(view)
      .np_plot_progress_plan(1L)
      rotate = (view == "rotate")

      
      if (is.ordered(xdat[,1])){
        x1.eval = bws$xdati$all.ulev[[1]]
        x1.neval = length(x1.eval)
      } else {
        x1.neval = neval
        qi = trim.quantiles(xdat[,1], xtrim[1])
        x1.eval = seq(qi[1], qi[2], length.out = x1.neval)
      }

      if (is.ordered(xdat[,2])){
        x2.eval = bws$xdati$all.ulev[[2]]
        x2.neval = length(x2.eval)
      } else {
        x2.neval = neval
        qi = trim.quantiles(xdat[,2], xtrim[2])
        x2.eval = seq(qi[1], qi[2], length.out = x2.neval)
      }

      x.eval <- expand.grid(x1.eval, x2.eval)
      
      if (is.ordered(xdat[,1]))
        x1.eval <- (bws$xdati$all.dlev[[1]])[as.integer(x1.eval)]
      
      if (is.ordered(xdat[,2]))
        x2.eval <- (bws$xdati$all.dlev[[2]])[as.integer(x2.eval)]

      if (!is.null(bias.state$mixed)) {
        tobj <- .np_plot_activity_run("Computing regression plot fit",
          .npreg_publish_plot_rows(.np_bias_mixed_eval(bias.state,bws,xdat,ydat,
            setNames(x.eval,names(xdat)),FALSE,gradient.order,"mean"),report=.np.empty.report))
      } else if (pairs.capture) {
        engine.trace("direct.fit.start", list(slice=0L, gradients=gradients, n_eval=nrow(x.eval)))
        tobj <- .np_plot_regression_eval(bws,xdat,ydat,setNames(x.eval,names(xdat)),
          gradients=percentile.request,gradient.order=gradient.order,
          .np.empty.report=.np.empty.report,need.bias.capture=TRUE)
        engine.trace("direct.fit.done", list(slice=0L, gradients=gradients, n_eval=length(tobj$mean)))
      } else if ((plot.errors.method == "asymptotic" && !new.bias) || bias.capture) {
        tobj <- .np_plot_activity_run(
          if (bias.capture) "Computing regression plot fit" else "Computing regression plot asymptotic fit",
          {
            engine.trace(
              event = "npreg.start",
              fields = list(slice = 0L, gradients = gradients, n_eval = nrow(x.eval))
            )
            tobj = npreg(txdat = xdat, tydat = ydat,
              exdat = if(!is.null(bias.state$main.capture))setNames(x.eval,names(xdat)) else x.eval, bws = bws,
              se = TRUE,
              gradients = percentile.request,
              gradient.order = gradient.order,
              warn.glp.gradient = FALSE, .np.defer.empty.rows = TRUE,
              .np.fit.inference = bias.capture || (joint.eligible && .np_plot_regression_capture_supported(bws)))
            engine.trace(
              event = "npreg.done",
              fields = list(slice = 0L, gradients = gradients, n_eval = length(tobj$mean))
            )
            .npreg_publish_plot_rows(tobj, report = .np.empty.report)
          }
        )
      } else if (!identical(bws$type, "fixed")) {
        engine.trace(
          event = "direct.fit.start",
          fields = list(slice = 0L, gradients = gradients, n_eval = nrow(x.eval))
        )
        tobj <- .np_plot_regression_eval(
          bws = bws,
          xdat = xdat,
          ydat = ydat,
          exdat = x.eval,
          gradient.order = gradient.order,
          need.asymptotic = FALSE,
          .np.empty.report = .np.empty.report
        )
        engine.trace(
          event = "direct.fit.done",
          fields = list(slice = 0L, gradients = gradients, n_eval = length(tobj$mean))
        )
      } else {
        tobj <- .np_plot_activity_run(
          "Computing regression plot fit",
          {
            engine.trace(
              event = "hat.apply.start",
              fields = list(slice = 0L, gradients = gradients, n_eval = nrow(x.eval))
            )
            mean.hat <- rbw_hat_apply(
              eval.df = x.eval,
              s.vec = if (bws$ncon > 0L) integer(bws$ncon) else NULL
            )
            engine.trace(
              event = "hat.apply.done",
              fields = list(slice = 0L, gradients = gradients, n_eval = length(mean.hat))
            )
            list(
              mean = mean.hat,
              merr = rep_len(NA_real_, length(mean.hat))
            )
          }
        )
      }

      terr = matrix(data = tobj$merr, nrow = dim(x.eval)[1], ncol = 3)
      terr[,3] = NA
      joint.calibration <- NULL
      bias.inference <- NULL
      lerr.all <- NULL
      herr.all <- NULL
      
      treg = matrix(data = tobj$mean,
        nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

      if (new.bias || plot.errors.method == "bootstrap"){
        terr.obj <- if(new.bias).np_bias_plot_errors(bias.state,setNames(x.eval,names(xdat)),"mean",plot.errors.method,
          plot.errors.boot.method,plot.errors.boot.wild,plot.errors.alpha,plot.errors.boot.num,
          gaussian.draws,plot.errors.boot.blocklen,plot.errors.type,fit=tobj,resolution.context=resolution.context,calibration=plot.errors.boot.calibration,
          effective.calibration=effective.calibration) else compute.bootstrap.errors(xdat = xdat, ydat = ydat, .ordinary.sd = .ordinary.sd,
          exdat = x.eval,
          fit.mean.train = fit.mean.train,
          gradients = FALSE,
          gradient.order = gradient.order,
          slice.index = 0,
          plot.errors.boot.method = plot.errors.boot.method,
          plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
          plot.errors.boot.wild = plot.errors.boot.wild,
          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
          plot.errors.boot.num = plot.errors.boot.num,
          plot.errors.center = plot.errors.center,
          plot.errors.type = plot.errors.type,
          plot.errors.alpha = plot.errors.alpha,
          progress.target = NULL,
          bws = bws)
        terr <- terr.obj[["boot.err"]]
        terr.all <- terr.obj[["boot.all.err"]]
        if (new.bias || .ordinary.sd) bias.inference <- terr.obj[["inference"]]

        pc = (.np_plot_center_is_bias_corrected(plot.errors.center))
        center.val <- if(pc) terr[,3] else tobj$mean

      } else if (plot.errors.method == "asymptotic") {
        terr.obj <- .np_plot_asymptotic_error_from_se(
          se = tobj$merr,
          alpha = plot.errors.alpha,
          band.type = plot.errors.type,
          m = nrow(x.eval)
        )
        if (joint.eligible) {
          .np_plot_joint_try({
          if (any(!is.finite(tobj$merr)) || any(!is.finite(tobj$mean)))
            .np_plot_joint_unavailable("joint variability bands require identified finite uncertainty at every grid point",
                 call. = FALSE)
          joint <- .np_plot_activity_run("Computing joint regression surface influence",
            .np_plot_regression_joint_covariance(bws, xdat, ydat, x.eval,
                                                 factor = TRUE, fit = tobj))
          joint.se <- vapply(seq_len(nrow(x.eval)), function(i)
            sqrt(sum(joint$influence[i, ]^2)), numeric(1L))
          if (any(abs(joint.se - tobj$merr) > 1e-9 * pmax(1, abs(tobj$merr))))
            .np_plot_joint_unavailable("joint covariance does not reproduce the regression standard errors",
                 call. = FALSE)
          joint.calibration <- .np_plot_activity_run("Calibrating Gaussian surface maximum",
            .np_plot_gaussian_factor_calibrate(joint$influence,
              alpha = plot.errors.alpha, draws = gaussian.draws))
          simultaneous <- cbind(tobj$merr, tobj$merr) * joint.calibration$critical
          if (identical(plot.errors.type, "all"))
            terr.obj$all.err$simultaneous <- simultaneous
          else
            terr.obj$err <- simultaneous
          })
        }
        terr[,1:2] <- terr.obj$err
        terr.all <- terr.obj$all.err
        center.val <- tobj$mean
      }

      if (plot.errors) {
        lerr = matrix(data = center.val - terr[,1],
          nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

        herr = matrix(data = center.val + terr[,2],
          nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

        if (plot.errors.type == "all" && !is.null(terr.all)) {
          lerr.all <- lapply(terr.all, function(te)
            matrix(data = center.val - te[,1], nrow = x1.neval, ncol = x2.neval, byrow = FALSE))
          herr.all <- lapply(terr.all, function(te)
            matrix(data = center.val + te[,2], nrow = x1.neval, ncol = x2.neval, byrow = FALSE))
        }
      }

      if(is.null(zlim)) {
          zlim =
              if (plot.errors){
                  if (plot.errors.type == "all" && !is.null(lerr.all))
                    .np_plot_all_surface_range(tobj$mean, lerr, herr,
                                               lerr.all, herr.all)
                  else
                    .np_plot_finite_range(c(treg, lerr, herr))
              }
              else
                  c(min(tobj$mean),max(tobj$mean))
        if (include.overlay.range)
          zlim <- .np_plot_overlay_range(zlim, ydat)
      }
        
      if (plot.behavior != "plot"){
        r1 = npregression(bws = bws,
          eval = setNames(x.eval, bws$xnames),
          mean = as.double(treg),
          merr = terr[,1:2],
          ntrain = dim(xdat)[1])
          if (identical(plot.errors.method, "asymptotic"))
          r1[[".plot_std_error"]] <- tobj$merr
        if (plot.errors && identical(plot.errors.type, "all"))
          r1[[".plot_band_widths"]] <- terr.all
        r1[[".plot_rows"]] <- list(estimate = tobj$mean,
          corrected = terr[, 3L], widths = terr[, 1:2, drop = FALSE])
        r1$bias = NA
          r1$bias.corrected = NA
        if (!is.null(bias.inference)) {
          r1$inference <- bias.inference
          r1$band.errors <- terr.all
        }
        if (!is.null(joint.calibration)) {
          r1$band.calibration <- joint.calibration
          if (identical(plot.errors.type, "all")) r1$band.errors <- terr.all
        }

        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          r1 <- .np_plot_add_bias_fields(r1, as.double(treg), terr[,3])

        if (plot.behavior == "data") {
          if(new.bias) resolution.context$success <- TRUE
          return(publish.plot(list(r1 = r1)))
        }

      }

      xlab.val <- scalar_default(xlab, gen.label(bws$xnames[1], "X1"))
      ylab.val <- scalar_default(ylab, gen.label(bws$xnames[2], "X2"))
      zlab.val <- scalar_default(zlab, gen.label(bws$ynames, "Conditional Mean"))

      if (identical(renderer, "rgl")) {
        rgl.view <- .np_plot_rgl_view_angles(theta = theta, phi = phi)
        main.val <- if (!is.null(main)) main else NULL
        overlay.x1 <- xdat[,1]
        overlay.x2 <- xdat[,2]
        if (is.factor(overlay.x1) || is.ordered(overlay.x1))
          overlay.x1 <- (bws$xdati$all.dlev[[1]])[as.integer(overlay.x1)]
        if (is.factor(overlay.x2) || is.ordered(overlay.x2))
          overlay.x2 <- (bws$xdati$all.dlev[[2]])[as.integer(overlay.x2)]
        .np_plot_first_render_begin(first.render)
        rgl.out <- .np_plot_render_surface_rgl(
          automatic.limits = .np_plot_rgl_automatic_limits(saved.plot.style),
          xlim = xlim, ylim = ylim,
          x = x1.eval,
          y = x2.eval,
          z = treg,
          zlim = zlim,
          col = col,
          border = scalar_default(border, .np_plot_color("surface_border")),
          xlab = xlab.val,
          ylab = ylab.val,
          zlab = zlab.val,
          theta = rgl.view$theta,
          phi = rgl.view$phi,
          main = main.val,
          par3d.args = rgl.controls$par3d,
          view3d.args = rgl.controls$view3d,
          persp3d.args = rgl.controls$persp3d,
          grid3d.args = rgl.controls$grid3d,
          widget.args = rgl.controls$widget,
          draw.extras = function() {
            if (plot.rug) {
              .np_plot_draw_floor_rug_rgl(
                x1 = overlay.x1,
                x2 = overlay.x2,
                zlim = zlim
              )
            }
            if (plot.errors) {
              .np_plot_error_surfaces_rgl(
                construction = interval.construction,
                x = x1.eval,
                y = x2.eval,
                plot.errors.type = plot.errors.type,
                plot.errors.method = plot.errors.method,
                lerr = lerr,
                herr = herr,
                lerr.all = lerr.all,
                herr.all = herr.all,
                surface3d.args = rgl.controls$surface3d,
                legend3d.args = rgl.controls$legend3d
              )
            }
            if (overlay.ok) {
              .np_plot_overlay_points_rgl(
                x1 = overlay.x1,
                x2 = overlay.x2,
                y = ydat,
                points3d.args = rgl.controls$points3d
              )
            }
          }
        )
        .np_plot_first_render_end(first.render)
        if(new.bias) resolution.context$success <- TRUE
        return(.np_plot_rgl_finalize(
          rgl.out = rgl.out,
          plot.behavior = plot.behavior,
          plot.data = publish.plot(list(r1 = r1))
        ))
      }

      rotate.defaults <- .np_plot_rotate_defaults()
      dtheta = rotate.defaults$dtheta
      persp.col = grDevices::adjustcolor(
        .np_plot_persp_surface_colors(z = treg, col = col),
        alpha.f = .np_plot_surface_alpha("base")
      )
      frame.theta <- (0:((360 %/% dtheta - 1L) * rotate)) * dtheta + theta
      rotation.progress <- .np_plot_rotation_progress_begin(length(frame.theta))
      on.exit(.np_plot_rotation_progress_end(rotation.progress), add = TRUE)
      
      overlay.x1 <- xdat[,1]
      overlay.x2 <- xdat[,2]
      if (is.factor(overlay.x1) || is.ordered(overlay.x1))
        overlay.x1 <- (bws$xdati$all.dlev[[1]])[as.integer(overlay.x1)]
      if (is.factor(overlay.x2) || is.ordered(overlay.x2))
        overlay.x2 <- (bws$xdati$all.dlev[[2]])[as.integer(overlay.x2)]

        for (frame.idx in seq_along(frame.theta)){
          i <- frame.theta[[frame.idx]]
          .np_plot_first_render_begin(first.render)
          persp.args <- list(x = x1.eval,
                             y = x2.eval,
                             z = treg,
                             zlim = zlim,
                             col = persp.col,
                             border = scalar_default(border, .np_plot_color("surface_border")),
                             ticktype = "detailed",
                             cex.axis = scalar_default(cex.axis, par()$cex.axis),
                             cex.lab = scalar_default(cex.lab, par()$cex.lab),
                             cex.main = scalar_default(cex.main, par()$cex.main),
                             cex.sub = scalar_default(cex.sub, par()$cex.sub),
                             lwd = .np_plot_lwd("surface_border", scalar_default(lwd, par()$lwd)),
                             xlab = scalar_default(xlab, gen.label(bws$xnames[1], "X1")),
                             ylab = scalar_default(ylab, gen.label(bws$xnames[2], "X2")),
                             zlab = scalar_default(zlab, gen.label(bws$ynames,"Conditional Mean")),
                             theta = i,
                             phi = phi,
                             main = scalar_default(main, ""))
          persp.args <- .np_plot_merge_user_args(persp.args, persp.user.args)
          persp.args <- .np_plot_apply_limits(persp.args, xlim, ylim)
          persp.mat <- .np_plot_render_surface_base_frame(
            persp.args = persp.args,
            xlim = range(x1.eval, finite = TRUE),
            ylim = range(x2.eval, finite = TRUE),
            zlim = zlim
          )
          .np_plot_first_render_end(first.render)
          if (plot.rug) {
            .np_plot_draw_floor_rug_persp(
              x1 = overlay.x1,
              x2 = overlay.x2,
              zlim = zlim,
              persp.mat = persp.mat
            )
          }

          if (plot.errors){
            .np_plot_draw_error_wireframes_persp(
              x = x1.eval,
              y = x2.eval,
              persp.mat = persp.mat,
              plot.errors.type = plot.errors.type,
              lerr = lerr,
              herr = herr,
              lerr.all = lerr.all,
              herr.all = herr.all,
              border = scalar_default(border, .np_plot_color("context_border")),
              lwd = scalar_default(lwd, par()$lwd),
              annotation = .np_plot_variability_annotation_spec(
                construction = interval.construction,
                plot.errors.method = plot.errors.method,
                plot.errors.type = plot.errors.type,
                plot.errors.alpha = plot.errors.alpha,
                plot.errors.center = plot.errors.center,
                sub.supplied = sub.supplied,
                plot.args = persp.args,
                context = engine.ctx$annotation,
                continuous = isTRUE(bws$ncon == 2L),
                fixed = !isTRUE(rotate)
              )
            )
            if (plot.errors.type == "all" && !is.null(lerr.all) && !is.null(herr.all)) {
              .np_plot_draw_all_band_legend(
                construction = interval.construction,
                legend = plot.legend,
                x = "topright",
                lty = .np_plot_lty("solid"),
                lwd = .np_plot_lwd("band_all_surface", scalar_default(lwd, par()$lwd)),
                plot.errors.method = plot.errors.method,
                lerr.all = lerr.all,
                herr.all = herr.all
              )
            }
          }
          if (overlay.ok)
            do.call(.np_plot_overlay_points_persp,
                    c(list(x1 = overlay.x1,
                           x2 = overlay.x2,
                           y = ydat,
                           persp.mat = persp.mat),
                      overlay.points.args))

          rotation.progress <- .np_plot_rotation_progress_tick(rotation.progress, done = frame.idx)
          Sys.sleep(if (isTRUE(rotate)) rotate.defaults$sleep else 0.5)
        }

      if (plot.behavior == "plot-data") {
        if(new.bias) resolution.context$success <- TRUE
        return(publish.plot(list(r1 = r1)))
      }

    } else {

      plot.layout <- .np_plot_layout_begin(
        plot.behavior = plot.behavior,
        plot.par.mfrow = plot.par.mfrow,
        mfrow = n2mfrow(bws$ndim)
      )
      .np_plot_progress_plan(if (gradients) sum(plot.gradient.available) else bws$ndim)

      ev = xdat[1,,drop = FALSE]

      for (i in seq_len(bws$ndim))
        ev[1,i] = uocquantile(xdat[,i], prob=xq[i])

      maxneval = max(c(sapply(xdat,nlevels),neval))

      exdat = xdat[rep(1, maxneval), , drop = FALSE]

      for (i in seq_len(bws$ndim))
        exdat[,i] = ev[1,i]
      
      if (common.scale){
        data.eval = matrix(data = NA, nrow = maxneval, ncol = bws$ndim)
        data.err = matrix(data = NA, nrow = maxneval, ncol = 3*bws$ndim)
        data.err.all = vector("list", bws$ndim)
        allei = as.data.frame(matrix(data = NA, nrow = maxneval, ncol = bws$ndim))
        all.bxp = list()
      }

      plot.out = list()

      temp.err = matrix(data = NA_real_, nrow = maxneval, ncol = 3)
      temp.mean = replicate(maxneval, NA)

      ## plotting expressions
      
      plot.bootstrap = plot.errors.method == "bootstrap"

      plotOnEstimate = (plot.errors.center == "estimate")
      ribbon.diagnostic <- logical(bws$ndim)


      for (i in seq_len(bws$ndim)){
        temp.err[,] = NA
        temp.mean[] =  NA
        temp.boot = list()
        temp.all.err <- NULL
        joint.calibration <- NULL
        bias.inference <- NULL

        xi.factor = is.factor(xdat[,i])
        component.available <- !isTRUE(gradients) || plot.gradient.available[i]

        if (xi.factor){
          ei = if (new.bias) .np_bias_observed_factor_values(xdat[,i]) else levels(xdat[,i])
          ei = .np_factor_with_levels(ei, levels = levels(xdat[,i]),
                                      ordered = !is.null(.np.shape$state$ordinal) || is.ordered(ei))
          xi.neval = length(ei)
        } else {
          xi.neval = neval
          qi = trim.quantiles(xdat[,i], xtrim[i])
          ei = seq(qi[1], qi[2], length.out = neval)
        }

        if (xi.neval < maxneval){
          ei[(xi.neval+1):maxneval] = NA
        }
        
        eval.slice <- subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE]
        if (!is.null(bias.state$mixed)) {
          target <- if(!gradients)"mean" else if(xi.factor)paste0("c",i) else paste0("d",match(i,which(bws$icon)))
          tr <- .np_plot_activity_run("Computing regression plot fit",
            .npreg_publish_plot_rows(.np_bias_mixed_eval(bias.state,bws,xdat,ydat,
              eval.slice,gradients,gradient.order,target),report=.np.empty.report))
        } else if (pairs.capture) {
          engine.trace("direct.fit.start", list(slice=i, gradients=gradients, n_eval=xi.neval))
          tr <- .np_plot_regression_eval(bws,xdat,ydat,eval.slice,
            gradients=gradients || percentile.request,gradient.order=gradient.order,
            .np.empty.report=.np.empty.report,need.bias.capture=TRUE)
          engine.trace("direct.fit.done", list(slice=i, gradients=gradients, n_eval=length(tr$mean)))
        } else if (!gradients && !bias.capture &&
            (plot.errors.method != "asymptotic" || new.bias) &&
            identical(bws$type, "fixed")) {
          tr <- .np_plot_activity_run(
            "Computing regression plot fit",
            {
              engine.trace(
                event = "hat.apply.start",
                fields = list(slice = i, gradients = gradients, n_eval = xi.neval)
              )
              tr <- list(
                mean = rbw_hat_apply(
                  eval.df = eval.slice,
                  s.vec = if (bws$ncon > 0L) integer(bws$ncon) else NULL
                ),
                merr = rep_len(NA_real_, xi.neval)
              )
              engine.trace(
                event = "hat.apply.done",
                fields = list(slice = i, gradients = gradients, n_eval = xi.neval)
              )
              tr
            }
          )
        } else if ((plot.errors.method == "asymptotic" && !new.bias) || bias.capture) {
          tr <- .np_plot_activity_run(
            if (bias.capture) "Computing regression plot fit" else "Computing regression plot asymptotic fit",
            {
              engine.trace(
                event = "npreg.start",
                fields = list(slice = i, gradients = gradients, n_eval = xi.neval)
              )
              tr <- if (gradients && identical(bws$regtype, "lp")) {
                suppressWarnings(npreg(txdat = xdat, tydat = ydat,
                  exdat = eval.slice, bws = bws,
                  se = TRUE,
                  gradients = gradients || percentile.request,
                  gradient.order = gradient.order,
                  warn.glp.gradient = FALSE, .np.defer.empty.rows = TRUE,
                  .np.fit.inference = bias.capture || (joint.eligible && !(gradients && xi.factor) &&
                    .np_plot_regression_capture_supported(bws))))
              } else {
                npreg(txdat = xdat, tydat = ydat,
                  exdat = eval.slice, bws = bws,
                  se = TRUE,
                  gradients = gradients || percentile.request,
                  gradient.order = gradient.order,
                  warn.glp.gradient = FALSE, .np.defer.empty.rows = TRUE,
                  .np.fit.inference = bias.capture || (joint.eligible && !(gradients && xi.factor) &&
                    .np_plot_regression_capture_supported(bws)))
              }
              engine.trace(
                event = "npreg.done",
                fields = list(slice = i, gradients = gradients, n_eval = xi.neval)
              )
              .npreg_publish_plot_rows(tr, report = .np.empty.report)
            }
          )
        } else {
          engine.trace(
            event = "direct.fit.start",
            fields = list(slice = i, gradients = gradients, n_eval = xi.neval)
          )
          tr <- .np_plot_regression_eval(
            bws = bws,
            xdat = xdat,
            ydat = ydat,
            exdat = eval.slice,
            gradients = gradients,
            gradient.order = gradient.order,
            need.asymptotic = FALSE,
          .np.empty.report = .np.empty.report
          )
          engine.trace(
            event = "direct.fit.done",
            fields = list(slice = i, gradients = gradients, n_eval = xi.neval)
          )
        }

        temp.mean[seq_len(xi.neval)] = if (gradients) tr$grad[, i] else tr$mean
        if (!is.null(.np.shape)) {
          shape.grid <- ei[seq_len(xi.neval)]
          # The ordinary fit and its inference keep their own response and center.
          if (gradients) {
            # Unit weights reproduce the unrestricted curve, including its undefined rows.
            # Both fits use the same kernel rows, already reported by the unrestricted fit.
            constrained <- if (all(s$weights == 1)) tr else
              .np_plot_regression_eval(bws, s$x, s$y * unname(s$weights),
                .np_shape_frame(shape.grid, names(s$x)), gradients = TRUE,
                .np.empty.report = function(...) invisible(NULL))
            overlay <- as.double(constrained$grad[, i])
            level <- constrained$mean  # Shape diagnostics certify the fitted level.
          } else {
            level <- if (all(s$weights == 1)) tr$mean else
              as.double(npreghat.rbandwidth(bws, txdat = s$x, exdat = .np_shape_frame(shape.grid, names(s$x)),
                y = s$y * unname(s$weights), output = "apply"))
            overlay <- level
          }
          shape.display <- list(estimate = overlay, legend = plot.legend,
            construction = interval.construction,
            diagnostics = .np_shape_plot_check(list(bws = bws), s, shape.grid, level))
        }

        if (plot.errors && component.available){
          if (new.bias) {
            target <- if(!gradients)"mean" else if(xi.factor)paste0("c",i) else paste0("d",match(i,which(bws$icon)))
            corrected <- .np_bias_plot_errors(bias.state,
              subcol(exdat,ei,i)[seq_len(xi.neval),,drop=FALSE],target,plot.errors.method,
              plot.errors.boot.method,plot.errors.boot.wild,plot.errors.alpha,plot.errors.boot.num,
              gaussian.draws,plot.errors.boot.blocklen,plot.errors.type,fit=tr,resolution.context=resolution.context,calibration=plot.errors.boot.calibration,
              effective.calibration=effective.calibration,
              automatic.slope=default.bias && gradients && is.null(.np.shape),
              require.sd=.require.sd)
            temp.err[seq_len(xi.neval),] <- corrected[["boot.err"]]
            temp.all.err <- corrected[["boot.all.err"]]
            bias.inference <- corrected[["inference"]]
            cal <- .np_plot_calibration_record(bias.inference)
            ribbon.diagnostic[i] <- isTRUE(cal$diagnostic.only) || identical(cal$attainable, FALSE)
            if (isTRUE(.np.shape$constrained.band))
              shape.display$corrected.fit <- .np_shape_band_fit(s, bws, bias.state, ei, gradients)
          } else if (plot.errors.method == "asymptotic") {
            asym.obj <- .np_plot_asymptotic_error_from_se(
              se = if (gradients) tr$gerr[,i] else tr$merr,
              alpha = plot.errors.alpha,
              band.type = plot.errors.type,
              m = xi.neval
            )
            if (joint.eligible) {
              .np_plot_joint_try({
              target.se <- if (gradients) tr$gerr[, i] else tr$merr
              target.value <- if (gradients) tr$grad[, i] else tr$mean
              deriv <- NULL
              if (gradients && !xi.factor) {
                deriv <- integer(bws$ncon)
                deriv[match(i, which(bws$icon))] <- plot.gradient.order.label[i]
              }
              if (any(!is.finite(target.se)) || any(!is.finite(target.value)))
                .np_plot_joint_unavailable("joint variability bands require identified finite uncertainty at every grid point",
                     call. = FALSE)
              joint <- .np_plot_activity_run("Computing joint regression plot covariance",
                .np_plot_regression_joint_covariance(bws, xdat, ydat,
                  subcol(exdat, ei, i)[seq_len(xi.neval), , drop = FALSE],
                  residual = joint.residual, deriv = deriv,
                  categorical.index = if (gradients && xi.factor) i else NULL,
                  fit = tr))
              if (is.null(tr[["fit.inference", exact = TRUE]]))
                joint.residual <- joint$residual
              joint.se <- sqrt(diag(joint$covariance))
              if (gradients && any(abs(joint$estimate - target.value) >
                                   1e-9 * pmax(1, abs(target.value))))
                .np_plot_joint_unavailable("joint influence map does not reproduce the regression gradient",
                     call. = FALSE)
              if (any(abs(joint.se - target.se) > 1e-9 * pmax(1, abs(target.se))))
                .np_plot_joint_unavailable("joint covariance does not reproduce the regression standard errors",
                     call. = FALSE)
              joint.calibration <- .np_plot_activity_run("Calibrating Gaussian plot maximum",
                .np_plot_gaussian_calibrate(joint$covariance,
                  alpha = plot.errors.alpha, draws = gaussian.draws))
              simultaneous <- cbind(target.se, target.se, deparse.level = 0L) * joint.calibration$critical
              if (identical(plot.errors.type, "all"))
                asym.obj$all.err$simultaneous <- simultaneous
              else
                asym.obj$err <- simultaneous
              })
            }
            temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
            temp.all.err <- asym.obj$all.err
          } else if (plot.errors.method == "bootstrap"){
            temp.boot.raw <- compute.bootstrap.errors(
                      .ordinary.sd = .ordinary.sd,
                      xdat = xdat, ydat = ydat,
                      exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                      fit.mean.train = fit.mean.train,
                      gradients = gradients,
                      gradient.order = gradient.order,
                      slice.index = i,
                      plot.errors.boot.method = plot.errors.boot.method,
                      plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                      plot.errors.boot.wild = plot.errors.boot.wild,
                      plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                      plot.errors.boot.num = plot.errors.boot.num,
                      plot.errors.center = plot.errors.center,
                      plot.errors.type = plot.errors.type,
                      plot.errors.alpha = plot.errors.alpha,
                      progress.target = .np_plot_regression_bootstrap_target_label(
                        bws = bws,
                        slice.index = i,
                        gradients = gradients
                      ),
                      bws = bws)
            temp.err[seq_len(xi.neval),] = temp.boot.raw[["boot.err"]]
            temp.all.err <- temp.boot.raw[["boot.all.err"]]
            if (.ordinary.sd) bias.inference <- temp.boot.raw[["inference"]]
            temp.boot <- temp.boot.raw[["bxp"]]
            if (!plot.bxp.out){
              temp.boot$out <- numeric()
              temp.boot$group <- integer()
            }
          }
        }
        
        if (common.scale){
          allei[,i] = ei
          data.eval[,i] = temp.mean
          if (plot.errors){
            all.bxp[i] = NA
            all.bxp[[i]] = temp.boot

            data.err[,c(3*i-2,3*i-1,3*i)] = temp.err
            data.err.all[i] = list(temp.all.err)
          }
        } else if (plot.behavior != "data") {
          plot.layout <- .np_plot_layout_activate(plot.layout)
          .np_plot_variability_panel_begin(engine.ctx$annotation)
          ## plot evaluation
          plot.fun <- if (xi.factor) {
            .np_plot_panel_fun(plot.bootstrap = plot.bootstrap, plot.bxp = plot.bxp)
          } else {
            plot
          }
          plot.args <- .np_plot_apply_limits(list(), xlim = xlim)
          if (xi.factor) {
            if (plot.bootstrap && plot.bxp) plot.args$z <- temp.boot else plot.args$f <- ei
          } else {
            plot.args$x <- ei
          }
          if (!(xi.factor && plot.bootstrap && plot.bxp))
            plot.args$y <- .np_plot_geometry_values(temp.mean)
          panel.ylim <- NULL
          if (plot.errors)
            panel.ylim <- .np_plot_panel_error_range(
              estimate = temp.mean,
              err = temp.err,
              all.err = temp.all.err,
              plot.errors.type = plot.errors.type,
              plotOnEstimate = plotOnEstimate
            )
          else
            panel.ylim <- range(temp.mean, finite = TRUE)
          if (!all(is.finite(panel.ylim)))
            panel.ylim <- c(-1, 1)
          if (overlay.ok)
            panel.ylim <- .np_plot_overlay_range(panel.ylim, observed.y)
          if (!is.null(shape.display$estimate))
            panel.ylim <- .np_plot_overlay_range(panel.ylim, shape.display$estimate)
          panel.ylim <- .np_plot_resolve_requested_ylim(panel.ylim, ylim)
          if (!is.null(panel.ylim))
            plot.args$ylim <- panel.ylim
          plot.args$xlab <- scalar_default(xlab, gen.label(bws$xnames[i], paste("X", i, sep = "")))
          default.ylab <- .np_plot_regression_section_ylab(
            gen.label(bws$ynames, "Conditional Mean"),
            gen.label(bws$xnames[i], paste("X", i, sep = "")),
            gradients, xi.factor, plot.gradient.order.label[i])
          plot.args$ylab <- scalar_default(ylab, default.ylab)
          if (!xi.factor) {
            plot.args$type <- scalar_default(type, "l")
            plot.args$lty <- scalar_default(lty, par()$lty)
            plot.args$col <- scalar_default(col, par()$col)
            plot.args$lwd <- scalar_default(lwd, par()$lwd)
            plot.args$cex.axis <- scalar_default(cex.axis, par()$cex.axis)
            plot.args$cex.lab <- scalar_default(cex.lab, par()$cex.lab)
            plot.args$cex.main <- scalar_default(cex.main, par()$cex.main)
            plot.args$cex.sub <- scalar_default(cex.sub, par()$cex.sub)
          } else {
            if (!is.null(col)) plot.args$col <- col
            if (!is.null(lty)) plot.args$lty <- lty
            if (!is.null(lwd)) plot.args$lwd <- lwd
          }
          plot.args$main <- scalar_default(main, "")
          plot.args$sub <- scalar_default(sub, "")
          plot.args <- .np_plot_merge_user_args(
            plot.args,
            if (xi.factor && plot.bootstrap && plot.bxp) bxp.args else plot.user.args
          )
          ordered.shade <- xi.factor && new.bias && is.ordered(xdat[,i]) &&
            is.null(.np.shape) && !(plot.bootstrap && plot.bxp)
          if (plot.errors && (ordered.shade || (!xi.factor && identical(plot.errors.style, "band"))) &&
              component.available &&
              !ribbon.diagnostic[i] && !identical(bias.control[["construction"]], "legacy") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, interval.construction)) {
            ribbon.err <- temp.err
            plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
              temp.err[, 3L], ribbon.err, temp.all.err, plot.errors.type, discrete = ordered.shade)
          }
          if (overlay.ok && !xi.factor) {
            type.val <- plot.args$type
            plot.args$type <- "n"
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
            do.call(.np_plot_overlay_points_1d,
                    c(list(x = xdat[,i], y = observed.y),
                      overlay.points.args))
            if (!identical(type.val, "n")) {
              ok.line <- is.finite(ei) & is.finite(temp.mean)
              line.args <- list(x = ei[ok.line],
                                y = temp.mean[ok.line],
                                type = type.val,
                                lty = plot.args$lty,
                                lwd = plot.args$lwd,
                                col = plot.args$col)
              do.call(lines, line.args)
            }
          } else if (overlay.ok && xi.factor) {
            axis.labels <- levels(ei)
            axis.at <- seq_along(axis.labels)
            add.axis <- is.null(plot.user.args$xaxt)
            base.args <- list(x = as.numeric(ei),
                              y = .np_plot_geometry_values(temp.mean),
                              type = "n",
                              xlab = plot.args$xlab,
                              ylab = plot.args$ylab,
                              main = plot.args$main,
                              sub = plot.args$sub)
            if (!is.null(plot.args$ylim))
              base.args$ylim <- plot.args$ylim
            if (!is.null(xlim)) {
              base.args$xlim <- xlim
            } else {
              base.args$xlim <- c(0.5, length(axis.labels) + 0.5)
            }
            if (add.axis)
              base.args$xaxt <- "n"
            base.args <- .np_plot_merge_user_args(base.args, plot.user.args)
            if (!is.null(plot.args$.np.background)) base.args$panel.first <- plot.args$.np.background[[1L]]
            .np_plot_first_render_begin(first.render)
            do.call(graphics::plot.default, .np_plot_literal_labels(base.args))
            .np_plot_first_render_end(first.render)
            if (add.axis)
              axis(1, at = axis.at, labels = axis.labels)
            do.call(.np_plot_overlay_points_factor,
                    c(list(x = xdat[,i], y = observed.y),
                      overlay.points.args))
            if (plot.bootstrap && plot.bxp) {
              do.call(bxp, c(list(z = temp.boot, add = TRUE), bxp.args))
            } else {
              l.f <- rep(ei, each = 3)
              l.f[3 * seq_along(ei)] <- NA
              plot.mean <- .np_plot_geometry_values(temp.mean)
              l.y <- unlist(lapply(plot.mean, function(p) c(0, p, NA)))
              lines(x = l.f, y = l.y, lty = .np_plot_lty("interval"))
              point.args <- list(x = ei, y = plot.mean)
              if (!is.null(col)) point.args$col <- col
              if (!is.null(points.user.args$pch))
                point.args$pch <- points.user.args$pch
              else
                point.args$pch <- .np_plot_pch("factor_estimate")
              if (!is.null(points.user.args$cex)) point.args$cex <- points.user.args$cex
              if (!is.null(points.user.args$bg)) point.args$bg <- points.user.args$bg
              do.call(points, point.args)
            }
          } else {
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
          }
          if (plot.rug && !xi.factor)
            .np_plot_draw_rug_1d(xdat[,i])

          ## error plotting evaluation
          if (plot.errors && component.available &&
              !(xi.factor && plot.bootstrap && plot.bxp)){
            panel.annotation <- .np_plot_variability_annotation_spec(
                construction = interval.construction,
              plot.errors.method = plot.errors.method,
              plot.errors.type = plot.errors.type,
              plot.errors.alpha = plot.errors.alpha,
              plot.errors.center = plot.errors.center,
              sub.supplied = sub.supplied,
              plot.args = plot.args,
              context = engine.ctx$annotation,
              continuous = !xi.factor
            )
            drew.bias.center <- .np_plot_draw_bias_center_1d(
              x = ei,
              center = temp.err[,3],
              xi.factor = xi.factor,
              plotOnEstimate = plotOnEstimate,
              legend = plot.legend,
              estimate.col = plot.args$col,
              estimate.lty = plot.args$lty,
              estimate.lwd = plot.args$lwd,
              draw.legend = FALSE
            )

            if (plot.errors.type == "all") {
              draw.all.error.types(
                ribbon = .np_plot_ribbon_fill(plot.args),
                construction = interval.construction,
                ex = as.numeric(ei),
                center = as.numeric(if (plotOnEstimate) temp.mean else temp.err[,3]),
                all.err = temp.all.err,
                plot.errors.method = plot.errors.method,
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = .np_plot_lty("interval"),
                add.legend = TRUE,
                legend = plot.legend,
                xi.factor = xi.factor,
                annotation = panel.annotation)
            } else {
              draw.args <- list(
                ex = as.numeric(ei),
                ely = if (plotOnEstimate) temp.mean - temp.err[,1] else temp.err[,3] - temp.err[,1],
                ehy = if (plotOnEstimate) temp.mean + temp.err[,2] else temp.err[,3] + temp.err[,2],
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = if (xi.factor) 1 else 2,
                annotation = panel.annotation
              )
              do.call(draw.errors, draw.args)
            }
            if (isTRUE(drew.bias.center) && is.null(shape.display$estimate))
              .np_plot_draw_bias_center_legend(
                ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                legend = plot.legend,
                estimate.col = plot.args$col,
                estimate.lty = plot.args$lty,
                estimate.lwd = plot.args$lwd,
                factor.panel = xi.factor
              )
          }
                            
        }
        
        if (plot.behavior != "plot") {
          plot.out[i] = NA
          if (gradients){
            plot.out[[i]] =
              npregression(bws = bws,
                           eval = setNames(subcol(exdat,ei,i)[seq_len(xi.neval), , drop = FALSE], bws$xnames),
                           mean = tr$mean,
                           merr = tr$merr,
                           grad = if (component.available) {
                             na.omit(temp.mean)
                           } else {
                             temp.mean[seq_len(xi.neval)]
                           },
                           gerr = if (component.available) {
                             .np_plot_joint_interval_rows(
                               cbind(-temp.err[,1], temp.err[,2]), temp.mean,
                               joint.request, plot.errors.type)
                           } else {
                             cbind(-temp.err[seq_len(xi.neval),1],
                               temp.err[seq_len(xi.neval),2])
                           },
                           gradient.order = gradient.order,
                           ntrain = dim(xdat)[1])
            plot.out[[i]] <- .np_plot_add_gradient_bias_fields(
              plot.out[[i]],
              temp.mean,
              temp.err[,3]
            )
          } else {
            plot.out[[i]] =
              npregression(bws = bws,
                           eval = setNames(subcol(exdat,ei,i)[seq_len(xi.neval), , drop = FALSE], bws$xnames),
                           mean = na.omit(temp.mean),
                           merr = .np_plot_joint_interval_rows(
                             cbind(-temp.err[,1], temp.err[,2]), temp.mean,
                             joint.request, plot.errors.type),
                           ntrain = dim(xdat)[1])
            plot.out[[i]]$bias = NA
            plot.out[[i]]$bias.corrected = NA
            if (.np_plot_center_is_bias_corrected(plot.errors.center))
              plot.out[[i]] <- .np_plot_add_bias_fields(
                plot.out[[i]],
                temp.mean,
                temp.err[,3]
              )
          }
          plot.out[[i]]$bxp = temp.boot
          plot.out[[i]][[".plot_rows"]] <- list(estimate = temp.mean[seq_len(xi.neval)],
            corrected = temp.err[seq_len(xi.neval), 3L],
            widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
          if (identical(plot.errors.method, "asymptotic"))
            plot.out[[i]][[".plot_std_error"]] <- if (gradients) tr$gerr[, i] else tr$merr
          if (plot.errors && !component.available && identical(plot.errors.type, "all"))
            temp.all.err <- setNames(rep(list(matrix(NA_real_, xi.neval, 2L)), 3L),
              c("pointwise", "simultaneous", "bonferroni"))
          if (identical(plot.errors.type, "all"))
            plot.out[[i]][[".plot_band_widths"]] <- temp.all.err
          if (!is.null(bias.inference)) {
            plot.out[[i]]$inference <- bias.inference
            plot.out[[i]]$band.errors <- temp.all.err
          }
          if (!is.null(joint.calibration)) {
            plot.out[[i]]$band.calibration <- joint.calibration
            if (identical(plot.errors.type, "all"))
              plot.out[[i]]$band.errors <- temp.all.err
          }
        }
      }
      
      if (common.scale){
        if (plot.errors) {
          y.min <- Inf
          y.max <- -Inf
          for (k in seq_len(bws$ndim)) {
            err.k <- data.err[, c(3*k - 2L, 3*k - 1L, 3*k), drop = FALSE]
            range.k <- .np_plot_panel_error_range(
              estimate = data.eval[, k],
              err = err.k,
              all.err = data.err.all[[k]],
              plot.errors.type = plot.errors.type,
              plotOnEstimate = plotOnEstimate
            )
            y.min <- min(y.min, range.k[1], na.rm = TRUE)
            y.max <- max(y.max, range.k[2], na.rm = TRUE)
          }
          if (!is.finite(y.min) || !is.finite(y.max)) {
            y.range <- .np_plot_finite_range(data.eval)
            y.min <- y.range[1L]
            y.max <- y.range[2L]
          }
        } else {
          y.range <- .np_plot_finite_range(data.eval)
          y.min <- y.range[1L]
          y.max <- y.range[2L]
        }

        # Data-only output saves the same common scale as the drawn overlay.
        if (include.overlay.range) {
          y.range <- .np_plot_overlay_range(c(y.min, y.max), observed.y)
          y.min <- y.range[1L]
          y.max <- y.range[2L]
        }

        if (!is.null(shape.display$estimate)) {
          y.range <- .np_plot_overlay_range(c(y.min, y.max), shape.display$estimate)
          y.min <- y.range[1L]
          y.max <- y.range[2L]
        }
        if (plot.behavior != "plot" && is.finite(y.min) && is.finite(y.max))
          saved.common.ylim <- c(y.min, y.max)
        if(!is.null(ylim)){
          y.range <- .np_plot_resolve_requested_ylim(c(y.min, y.max), ylim)
          y.min = y.range[1]
          y.max = y.range[2]
        }
        
        if (plot.behavior != "data") for (i in seq_len(bws$ndim)){
          xi.factor = is.factor(xdat[,i])
          plot.layout <- .np_plot_layout_activate(plot.layout)
          .np_plot_variability_panel_begin(engine.ctx$annotation)

          ## plot evaluation
          plot.fun <- if (xi.factor) {
            .np_plot_panel_fun(plot.bootstrap = plot.bootstrap, plot.bxp = plot.bxp)
          } else {
            plot
          }
          plot.args <- .np_plot_apply_limits(list(), xlim = xlim)
          if (xi.factor) {
            if (plot.bootstrap && plot.bxp) plot.args$z <- all.bxp[[i]] else plot.args$f <- allei[,i]
          } else {
            plot.args$x <- allei[,i]
          }
          if (!(xi.factor && plot.bootstrap && plot.bxp))
            plot.args$y <- .np_plot_geometry_values(data.eval[,i])
          plot.args$ylim <- c(y.min, y.max)
          plot.args$xlab <- scalar_default(xlab, gen.label(bws$xnames[i], paste("X", i, sep = "")))
          default.ylab <- .np_plot_regression_section_ylab(
            gen.label(bws$ynames, "Conditional Mean"),
            gen.label(bws$xnames[i], paste("X", i, sep = "")),
            gradients, xi.factor, plot.gradient.order.label[i])
          plot.args$ylab <- scalar_default(ylab, default.ylab)
          if (!xi.factor) {
            plot.args$type <- scalar_default(type, "l")
            plot.args$lty <- scalar_default(lty, par()$lty)
            plot.args$col <- scalar_default(col, par()$col)
            plot.args$lwd <- scalar_default(lwd, par()$lwd)
            plot.args$cex.axis <- scalar_default(cex.axis, par()$cex.axis)
            plot.args$cex.lab <- scalar_default(cex.lab, par()$cex.lab)
            plot.args$cex.main <- scalar_default(cex.main, par()$cex.main)
            plot.args$cex.sub <- scalar_default(cex.sub, par()$cex.sub)
          } else {
            if (!is.null(col)) plot.args$col <- col
            if (!is.null(lty)) plot.args$lty <- lty
            if (!is.null(lwd)) plot.args$lwd <- lwd
          }
          plot.args$main <- scalar_default(main, "")
          plot.args$sub <- scalar_default(sub, "")
          plot.args <- .np_plot_merge_user_args(
            plot.args,
            if (xi.factor && plot.bootstrap && plot.bxp) bxp.args else plot.user.args
          )
          ordered.shade <- xi.factor && new.bias && is.ordered(xdat[,i]) &&
            is.null(.np.shape) && !(plot.bootstrap && plot.bxp)
          if (plot.errors && (ordered.shade || (!xi.factor && identical(plot.errors.style, "band"))) &&
              !ribbon.diagnostic[i] && !identical(bias.control[["construction"]], "legacy") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, interval.construction)) {
            ribbon.err <- data.err[, seq(3*i - 2L, length.out = 3L), drop = FALSE]
            plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
              data.err[, 3*i], ribbon.err, data.err.all[[i]], plot.errors.type, discrete = ordered.shade)
          }
          if (overlay.ok && !xi.factor) {
            type.val <- plot.args$type
            plot.args$type <- "n"
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
            do.call(.np_plot_overlay_points_1d,
                    c(list(x = xdat[,i], y = observed.y),
                      overlay.points.args))
            if (!identical(type.val, "n")) {
              ok.line <- is.finite(allei[,i]) & is.finite(data.eval[,i])
              line.args <- list(x = allei[ok.line, i],
                                y = data.eval[ok.line, i],
                                type = type.val,
                                lty = plot.args$lty,
                                lwd = plot.args$lwd,
                                col = plot.args$col)
              do.call(lines, line.args)
            }
          } else if (overlay.ok && xi.factor) {
            axis.labels <- levels(allei[,i])
            axis.at <- seq_along(axis.labels)
            add.axis <- is.null(plot.user.args$xaxt)
            base.args <- list(x = as.numeric(allei[,i]),
                              y = .np_plot_geometry_values(data.eval[,i]),
                              type = "n",
                              xlab = plot.args$xlab,
                              ylab = plot.args$ylab,
                              main = plot.args$main,
                              sub = plot.args$sub,
                              ylim = plot.args$ylim)
            if (add.axis)
              base.args$xaxt <- "n"
            if (!is.null(xlim)) {
              base.args$xlim <- xlim
            } else {
              base.args$xlim <- c(0.5, length(axis.labels) + 0.5)
            }
            base.args <- .np_plot_merge_user_args(base.args, plot.user.args)
            if (!is.null(plot.args$.np.background)) base.args$panel.first <- plot.args$.np.background[[1L]]
            .np_plot_first_render_begin(first.render)
            do.call(graphics::plot.default, .np_plot_literal_labels(base.args))
            .np_plot_first_render_end(first.render)
            if (add.axis)
              axis(1, at = axis.at, labels = axis.labels)
            do.call(.np_plot_overlay_points_factor,
                    c(list(x = xdat[,i], y = observed.y),
                      overlay.points.args))
            if (plot.bootstrap && plot.bxp) {
              do.call(bxp, c(list(z = all.bxp[[i]], add = TRUE), bxp.args))
            } else {
              l.f <- rep(allei[,i], each = 3)
              l.f[3 * seq_along(allei[,i])] <- NA
              plot.mean <- .np_plot_geometry_values(data.eval[,i])
              l.y <- unlist(lapply(plot.mean, function(p) c(0, p, NA)))
              lines(x = l.f, y = l.y, lty = .np_plot_lty("interval"))
              point.args <- list(x = allei[,i], y = plot.mean)
              if (!is.null(col)) point.args$col <- col
              if (!is.null(points.user.args$pch))
                point.args$pch <- points.user.args$pch
              else
                point.args$pch <- .np_plot_pch("factor_estimate")
              if (!is.null(points.user.args$cex)) point.args$cex <- points.user.args$cex
              if (!is.null(points.user.args$bg)) point.args$bg <- points.user.args$bg
              do.call(points, point.args)
            }
          } else {
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
          }
          if (plot.rug && !xi.factor)
            .np_plot_draw_rug_1d(xdat[,i])

          ## error plotting evaluation
          if (plot.errors && !(xi.factor && plot.bootstrap && plot.bxp)){
            panel.annotation <- .np_plot_variability_annotation_spec(
                construction = interval.construction,
              plot.errors.method = plot.errors.method,
              plot.errors.type = plot.errors.type,
              plot.errors.alpha = plot.errors.alpha,
              plot.errors.center = plot.errors.center,
              sub.supplied = sub.supplied,
              plot.args = plot.args,
              context = engine.ctx$annotation,
              continuous = !xi.factor
            )
            drew.bias.center <- .np_plot_draw_bias_center_1d(
              x = allei[,i],
              center = data.err[,3*i],
              xi.factor = xi.factor,
              plotOnEstimate = plotOnEstimate,
              legend = plot.legend,
              estimate.col = plot.args$col,
              estimate.lty = plot.args$lty,
              estimate.lwd = plot.args$lwd,
              draw.legend = FALSE
            )
            
            if (plot.errors.type == "all") {
              draw.all.error.types(
                ribbon = .np_plot_ribbon_fill(plot.args),
                construction = interval.construction,
                ex = as.numeric(allei[,i]),
                center = as.numeric(if (plotOnEstimate) data.eval[,i] else data.err[,3*i]),
                all.err = data.err.all[[i]],
                plot.errors.method = plot.errors.method,
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = .np_plot_lty("interval"),
                add.legend = TRUE,
                legend = plot.legend,
                xi.factor = xi.factor,
                annotation = panel.annotation)
            } else {
              draw.args <- list(
                ex = as.numeric(allei[,i]),
                ely = if (plotOnEstimate) data.eval[,i] - data.err[,3*i-2] else data.err[,3*i] - data.err[,3*i-2],
                ehy = if (plotOnEstimate) data.eval[,i] + data.err[,3*i-1] else data.err[,3*i] + data.err[,3*i-1],
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = if (xi.factor) 1 else 2,
                annotation = panel.annotation
              )
              do.call(draw.errors, draw.args)
            }
            if (isTRUE(drew.bias.center) && is.null(shape.display$estimate))
              .np_plot_draw_bias_center_legend(
                ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                legend = plot.legend,
                estimate.col = plot.args$col,
                estimate.lty = plot.args$lty,
                estimate.lwd = plot.args$lwd,
                factor.panel = xi.factor
              )
          }
        }
      }

      if (plot.behavior != "data" && !is.null(shape.display$estimate))
        .np_shape_draw_overlay(shape.grid, shape.display$estimate, plot.args, plot.legend,
          corrected = !plotOnEstimate, bands = plot.errors, gradients = gradients)
      if (plot.behavior != "data" && plot.par.mfrow)
        par(mfrow=c(1,1),cex=par()$cex)
      
      if (plot.behavior != "plot"){
        names(plot.out) =
          if (gradients)
            paste("rg",seq_len(bws$ndim),sep="")
          else
            paste("r",seq_len(bws$ndim),sep="")
        
        if(new.bias) resolution.context$success <- TRUE

        return(publish.plot(plot.out))
      }

    }
    if(new.bias) resolution.context$success <- TRUE
    invisible(NULL)
  }
