.np_plot_conditional_bootstrap_se <- function(result, empty) {
  se <- result[["bootstrap.se", exact=TRUE]]
  if (!is.null(se) && any(empty)) se[which(empty)] <- NA_real_
  se
}

.np_plot_conbandwidth_engine <-
  function(bws,
           xdat,
           ydat,
           data = NULL,
           xq = 0.5,
           yq = 0.5,
           xtrim = 0.0,
           ytrim = 0.0,
           neval = 50,
           gradients = FALSE,
           gradient.order = 1L,
           common.scale = TRUE,
           perspective = TRUE,
           renderer = c("base", "rgl"),
           main = NULL,
           type = NULL,
           border = NULL,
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
           tau = 0.5,
           view = c("rotate","fixed"),
           plot.behavior = c("plot","plot-data","data"),
           plot.errors.method = c("none","bootstrap","asymptotic"),
           plot.errors.boot.method = c("inid", "fixed", "geom"),
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.blocklen = NULL,
           plot.errors.boot.num = 9999,
           bias.control = NULL,
           plot.errors.boot.calibration = "default",
           plot.errors.center = c("estimate", "bias-corrected"),
           plot.errors.type = c("pmzsd","pointwise","bonferroni","simultaneous","all"),
           plot.errors.alpha = 0.05,
           plot.errors.style = c("band","bar"),
           plot.errors.bar = c("|","I"),
           plot.errors.bar.num = min(neval,25),
           plot.bxp = FALSE,
           plot.bxp.out = TRUE,
           plot.par.mfrow = TRUE,
           proper = FALSE,
           proper.method = c("project"),
           proper.control = list(),
           plot.rug = FALSE,
           ...,
           .ordinary.sd = FALSE, random.seed, .np.empty.report = NULL, gaussian.draws = 9999L, .np.response.pilot = FALSE,
           .np.move = FALSE){

    if (.np_data_formal_supplied(sys.call(), sys.function()))
      .np_plot_data_error()

    saved.plot.style <- list(xlab = xlab, ylab = ylab,
        main = main, sub = sub, xlim = xlim, ylim = ylim, col = col,
        lty = lty, lwd = lwd, type = type,
        theta = theta, phi = phi, zlab = zlab, zlim = zlim)
    saved.common.ylim <- NULL
    publish.plot <- function(value) .np_plot_data_publish_display(value,
      coordinates = cbind(xdat, ydat), roles = c(rep("X", ncol(xdat)), rep("Y", ncol(ydat))), response = NULL,
      overlay = FALSE, rug = plot.rug,
      resampling = if (plot.errors.method == "bootstrap")
        list(law = plot.errors.boot.method,
             block_length = if (plot.errors.boot.method %in% c("fixed", "geom")) plot.errors.boot.blocklen),
      common_ylim = saved.common.ylim, surface_zlim = zlim, legend = plot.legend,
      axes = list(X = bws$xnames, Y = bws$ynames), value_label = if (cdf) "Conditional Distribution" else "Conditional Density",
      caption = .np_plot_saved_band_caption(plot.errors.method, plot.errors.type, draw.label, sub.supplied),
      style = utils::modifyList(plot.user.args, saved.plot.style),
      points_args = list(), boxplot = plot.bxp,
      interval_style = list(style = plot.errors.style, bar = plot.errors.bar,
        bar_num = plot.errors.bar.num, boxplot_outliers = plot.bxp.out))

    sub.supplied <- !missing(sub)

    plot.gradient.available <- rep.int(TRUE, bws$xndim)
    if (isTRUE(gradients)) {
      reg.spec <- npConditionalRegEngineSpec(bws, where = "plot.conbandwidth()")
      if (identical(reg.spec$reg.engine, "lp") && bws$xncon > 0L) {
        gradient.order <- npConditionalGradientOrder(
          bws = bws,
          reg.engine = reg.spec$reg.engine,
          gradient.order = gradient.order,
          where = "plot.conbandwidth()"
        )
        available <- npGlpGradientAvailability(
          regtype.engine = reg.spec$reg.engine,
          degree.engine = reg.spec$degree.engine,
          gradient.order = gradient.order,
          ncon = bws$xncon
        )
        plot.gradient.available[which(bws$ixcon)] <- available
        if (!any(plot.gradient.available)) {
          npStopGlpGradientNoneAvailable(
            where = "plot.conbandwidth()",
            action = "plot",
            degree.engine = reg.spec$degree.engine,
            gradient.order = gradient.order,
            available = available,
            con.names = bws$xnames[bws$ixcon]
          )
        }
        if (any(!available)) {
          npWarnGlpGradientPartialAvailability(
            where = "plot.conbandwidth()",
            degree.engine = reg.spec$degree.engine,
            gradient.order = gradient.order,
            available = available,
            con.names = bws$xnames[bws$ixcon]
          )
        }
      }
    }

    engine.ctx <- .np_plot_engine_begin(plot.par.mfrow = plot.par.mfrow)
    plot.par.mfrow <- engine.ctx$plot.par.mfrow
    scalar_default <- .np_plot_scalar_default

    dots <- list(...)
    plot.legend <- if (!is.null(dots$legend)) dots$legend else TRUE
    plot.user.args <- .np_plot_user_args(dots, "plot")
    bxp.user.args <- .np_plot_user_args(dots, "bxp")
    rgl.controls <- .np_plot_rgl_controls(dots, legend = plot.legend)
    bxp.args <- bxp.user.args
    if (!is.null(col)) bxp.args$col <- col
    if (!is.null(lty)) bxp.args$lty <- lty
    if (!is.null(lwd)) bxp.args$lwd <- lwd
    if (!is.null(border)) bxp.args$border <- border

    cdf <- FALSE
    quantreg <- FALSE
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

      ydat <- tmf[, bws$variableNames[["response"]], drop = FALSE]
      xdat <- tmf[, bws$variableNames[["terms"]], drop = FALSE]
      .np_conditional_training_types(bws, xdat, ydat)
    } else {
      if(all(miss.xy) && !is.null(bws$call)){
        xdat <- data.frame(.np_eval_bws_call_arg(bws, "xdat"))
        ydat <- data.frame(.np_eval_bws_call_arg(bws, "ydat"))
      }

      ## catch and destroy NA's
      xdat = toFrame(xdat)
      ydat = toFrame(ydat)
      .np_conditional_training_types(bws, xdat, ydat)
      
      keep.rows <- rep_len(TRUE, nrow(xdat))
      rows.omit <- attr(na.omit(data.frame(xdat, ydat)), "na.action")
      if (length(rows.omit) > 0L)
        keep.rows[as.integer(rows.omit)] <- FALSE

      if (!any(keep.rows))
        stop("Data has no rows without NAs")

      xdat <- .np_data_rows(xdat, keep.rows)
      ydat <- .np_data_rows(ydat, keep.rows)

    }

    if (quantreg && dim(ydat)[2] != 1)
      stop("'ydat' must have one column for quantile regression")
    
    xq = double(bws$xndim)+xq
    yq = double(bws$yndim)+yq
    
    xtrim = .np_plot_recycle_xtrim(xtrim, bws$xndim)
    ytrim = double(bws$yndim)+ytrim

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
    if (.np.response.pilot) {
      bias.control <- .np_conditional_response_control(bws, xdat, ydat, perspective, neval)
      if (!is.null(bias.control)) {
        plot.errors.boot.method <- "conditional-pilot"
        if (identical(bias.control$construction, "lp-response") &&
            !plot.errors.boot.calibration %in% c("response-sd","response-percentile"))
          plot.errors.boot.calibration <- "symmetric-sd"
      }
    }
    new.conditional <- .np_conditional_control(bias.control, bws, cdf,
      error.request$method, as.character(plot.errors.center)[1L],
      plot.errors.boot.calibration, as.character(plot.errors.boot.method)[1L],
      gradients, quantreg, proper, band = error.request$type)
    conditional.label <- if (new.conditional)
      .np_conditional_display_construction(bias.control, plot.errors.boot.calibration, bws)
    draw.label <- if (.ordinary.sd) "ordinary-bootstrap-sd" else conditional.label
    mark.ordinary <- function(cnd) draw.label <<- "ordinary-spread"
    ordered.pilot <- new.conditional && identical(bias.control$construction, "pairs-score")
    if (new.conditional) {
      if (identical(bias.control$construction, "smoothed-density")) {
        if (identical(error.request$method, "bootstrap") &&
            (!identical(error.request$type, "simultaneous") || !missing(gaussian.draws)))
          stop("smoothed-density pairs bootstrap requires a simultaneous percentile band and bootstrap draws", call.=FALSE)
        if (!missing(gaussian.draws) && !error.request$type %in% c("simultaneous","all"))
          stop("smoothed-density uses Gaussian draws only for simultaneous or all bands", call.=FALSE)
      } else if (!identical(bias.control$construction, "lp-response") &&
                 !(identical(error.request$type, "pmzsd") &&
                   identical(bias.control$construction,
                     if (error.request$method == "bootstrap") "analytic" else "jackknife")) &&
                 !error.request$type %in% c("pointwise","simultaneous","bonferroni","all"))
        stop('conditional inference requires an explicit pointwise, simultaneous, bonferroni or all band',call.=FALSE)
      time.blocks <- identical(bias.control$construction,"block-reference") ||
        (identical(bias.control$construction,"smoothed-density") && identical(error.request$method,"bootstrap") &&
         as.character(plot.errors.boot.method)[1L] %in% c("fixed","geom"))
      if (isTRUE(plot.bxp) || (!is.null(plot.errors.boot.blocklen) && !time.blocks) ||
          !identical(as.character(plot.errors.boot.nonfixed)[1L],"exact"))
        stop("conditional inference does not admit boxplots, block lengths or frozen-nonfixed controls",call.=FALSE)
      .np_plot_gaussian_integer(if(error.request$method=="bootstrap") plot.errors.boot.num else gaussian.draws,
        "conditional inference draws", maximum=.Machine$integer.max)
    }
    joint.request <- identical(error.request$method, "asymptotic") &&
      error.request$type %in% c("simultaneous", "all")
    if (!missing(gaussian.draws) && !joint.request && !new.conditional)
      stop("gaussian.draws requires asymptotic simultaneous or all bands", call. = FALSE)
    joint.eligible <- joint.request && !quantreg && !isTRUE(proper) && !new.conditional
    quantile.joint <- joint.request && isTRUE(quantreg)
    if (joint.request)
      gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
    conditional.block.automatic <- is.null(plot.errors.boot.blocklen)
    normalized.opts <- .np_plot_normalize_common_options(
      plot.behavior = plot.behavior,
      plot.errors.method = plot.errors.method,
      plot.errors.boot.method = plot.errors.boot.method,
      plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
      plot.errors.boot.blocklen = plot.errors.boot.blocklen,
      plot.errors.center = plot.errors.center,
      plot.errors.type = plot.errors.type,
      plot.errors.alpha = plot.errors.alpha,
      plot.errors.style = plot.errors.style,
      plot.errors.bar = plot.errors.bar,
      xdat = xdat,
      common.scale = common.scale,
      ylim = ylim,
      allow_asymptotic_simultaneous = joint.eligible || quantile.joint || new.conditional,
      allow_asymptotic_bias = new.conditional,
      allow_conditional_pilot = new.conditional,
      error.request = error.request
    )

    plot.behavior <- .npRmpi_plot_behavior_for_rank(normalized.opts$plot.behavior)
    # Data-only evaluation does not own the caller's graphics state.
    if (plot.behavior != "data")
      on.exit(.np_plot_restore_par(engine.ctx$oldpar), add = TRUE)
    plot.errors.method <- normalized.opts$plot.errors.method
    plot.errors.boot.method <- normalized.opts$plot.errors.boot.method
    plot.errors.boot.nonfixed <- normalized.opts$plot.errors.boot.nonfixed
    plot.errors.boot.blocklen <- normalized.opts$plot.errors.boot.blocklen
    plot.errors.center <- normalized.opts$plot.errors.center
    plot.errors.type <- normalized.opts$plot.errors.type
    plot.errors.alpha <- normalized.opts$plot.errors.alpha
    plot.errors.style <- normalized.opts$plot.errors.style
    plot.errors.bar <- normalized.opts$plot.errors.bar
    common.scale <- normalized.opts$common.scale

    bootstrap.errors <- compute.bootstrap.errors
    move <- .np.move && !new.conditional && !quantreg && !proper && !plot.bxp &&
      identical(plot.errors.boot.method, "inid") &&
      identical(plot.errors.boot.calibration, "default") &&
      (!gradients || all(gradient.order == 1L))
    plot.errors = (plot.errors.method != "none")
    proper.args <- .np_condens_validate_proper_args(
      proper = proper,
      proper.method = proper.method,
      proper.control = proper.control
    )
    surface.supported <- isTRUE((bws$xncon + bws$xnord + bws$yncon + bws$ynord - quantreg == 2) &&
                                (bws$xnuno + bws$ynuno == 0) &&
                                !any(xor(bws$xdati$iord, bws$xdati$inumord)))
    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "plot.conbandwidth()",
      perspective = perspective,
      supported.route = surface.supported,
      view = as.character(view)[1L],
      gradients = gradients,
      plot.errors.method = plot.errors.method,
      plot.behavior = plot.behavior,
      allow.plot.errors = TRUE
    )
    plot.rug <- .np_plot_validate_rug_request(
      plot.rug = plot.rug,
      route = "plot.conbandwidth()",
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

    if (surface.supported &
        (bws$xnuno + bws$ynuno == 0) & perspective & !gradients &
        !any(xor(bws$xdati$iord, bws$xdati$inumord))){
      if (!.np.response.pilot && new.conditional && identical(bias.control$construction, "lp-response"))
        .np_conditional_lp_surface_size(neval)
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

      ## if we are doing quantile regression then we are dealing
      ## with 2 x variables ...

      if (quantreg){
        tx2 <- xdat[,2]
        txi <- 2
        txdati <- bws$xdati
        txtrim <- xtrim
      }
      else{
        tx2 <- ydat[,1]
        txi <- 1
        txdati <- bws$ydati
        txtrim <- ytrim
      }
      
      if (txdati$iord[txi]){
        x2.eval = txdati$all.ulev[[txi]]
        x2.neval = length(x2.eval)
      } else {
        x2.neval = neval
        qi = trim.quantiles(tx2, txtrim[txi])
        x2.eval = seq(qi[1], qi[2], length.out = x2.neval)
      }

      x.eval <- expand.grid(x1.eval, x2.eval)

      if (bws$xdati$iord[1])
        x1.eval <- (bws$xdati$all.dlev[[1]])[as.integer(x1.eval)]
      
      if (txdati$iord[txi])
        x2.eval <- (txdati$all.dlev[[txi]])[as.integer(x2.eval)]


      tboo =
        if(quantreg) "quant"
        else if (cdf) "dist"
        else "dens"

      if (quantreg) {
        tobj <- .np_plot_quantile_eval(
          allow.external = TRUE,
          need.errors = plot.behavior != "plot" || plot.errors.method == "asymptotic",
          txdat = xdat,
          tydat = ydat,
          exdat = x.eval,
          tau = tau,
          bws = bws
        )
      } else {
        tobj <- .np_plot_conditional_eval(
          allow.external = TRUE, .np.empty.report = .np.empty.report,
          se = plot.behavior != "plot" || plot.errors.method == "asymptotic",
          bws = bws,
          xdat = xdat,
          ydat = ydat,
          exdat = x.eval[,1, drop = FALSE],
          eydat = x.eval[,2, drop = FALSE],
          cdf = FALSE,
          gradients = FALSE,
          proper = isTRUE(proper.args$proper.requested),
          proper.method = proper.args$proper.method,
          proper.control = proper.args$proper.control
        )
      }
      tcomp <- switch(tboo,
                      "quant" = tobj$quantile,
                      "dist" = tobj$condist,
                      "dens" = tobj$condens)
      tcerr <- if (quantreg) tobj$quanterr else tobj$conderr
      if (is.null(tcerr)) tcerr <- rep.int(NA_real_, length(tcomp))
      empty.uncertainty <- .np_plot_conditional_empty_mask(bws, tcomp,
        x.eval[,2L,drop=FALSE], plot.errors.center, gradients,
        proper.args$proper.requested, plot.errors.method)
      if (identical(plot.errors.method, "asymptotic")) tcerr[empty.uncertainty] <- NA_real_
      tex <- if (quantreg) x.eval else x.eval[,1]
      tey <- if (quantreg) NA else x.eval[,2]

      if (move) {
        surface <- .np_plot_move_attempt(.np_plot_move_boot(
          xdat, ydat, tex, tey, FALSE, 0L, cdf, bws, plot.errors.boot.num,
          plot.errors.type, plot.errors.alpha))
        move <- !is.null(surface)
        if (move) {
          bootstrap.errors <- function(...) surface
          draw.label <- "conditional-transport-score"
          if (plot.errors.type == "pmzsd") plot.errors.type <- "pointwise"
        }
      }

      tdens = matrix(data = tcomp,
        nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

      terr = matrix(data = tcerr, nrow = length(tcomp), ncol = 3)
      terr[,3] = NA
      lerr.all <- NULL
      herr.all <- NULL
      
      surface.boot.se <- NULL
      if (new.conditional) {
        conditional.interval <- .np_conditional_plot_interval(bws,xdat,ydat,
          x.eval[,1L,drop=FALSE],x.eval[,2L,drop=FALSE],cdf,plot.errors.method,
          plot.errors.boot.calibration,
          if(plot.errors.method=="bootstrap") plot.errors.boot.num else gaussian.draws,
          plot.errors.alpha,plot.errors.type,construction=bias.control$construction,
            simultaneous=bias.control[["simultaneous", exact = TRUE]],
            pilot.bandwidth=bias.control[["pilot.bandwidth", exact = TRUE]],
            block.check=bias.control[["block.check", exact = TRUE]],
            law=plot.errors.boot.method,blocklen=plot.errors.boot.blocklen,block.automatic=conditional.block.automatic)
        terr <- conditional.interval$err; terr.all <- conditional.interval$all.err
        center.val <- conditional.interval$inference$center
        lerr <- matrix(center.val-terr[,1L],x1.neval,x2.neval)
        herr <- matrix(center.val+terr[,2L],x1.neval,x2.neval)
        if(plot.errors.type=="all") {
          lerr.all <- lapply(terr.all,function(te)matrix(center.val-te[,1L],x1.neval,x2.neval))
          herr.all <- lapply(terr.all,function(te)matrix(center.val+te[,2L],x1.neval,x2.neval))
        }
      } else if (plot.errors.method == "bootstrap"){

        terr.obj <- withCallingHandlers(bootstrap.errors(xdat = xdat, .ordinary.sd = .ordinary.sd, ydat = ydat,
          exdat = tex, eydat = tey,
          cdf = cdf,
          quantreg = quantreg,
          tau = tau,
          gradients = FALSE,
          gradient.index = 0,
          slice.index = 0,
          plot.errors.boot.method = plot.errors.boot.method,
          plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
          plot.errors.boot.num = plot.errors.boot.num,
          plot.errors.center = plot.errors.center,
          plot.errors.type = plot.errors.type,
          plot.errors.alpha = plot.errors.alpha,
          progress.target = NULL,
          proper = isTRUE(proper.args$proper.requested),
          proper.method = proper.args$proper.method,
          proper.control = proper.args$proper.control,
          bws = bws), np_ordinary_spread = mark.ordinary)
        terr <- terr.obj[["boot.err"]]
        surface.boot.se <- .np_plot_conditional_bootstrap_se(terr.obj, empty.uncertainty)
        terr.all <- terr.obj[["boot.all.err"]]
        disclosed <- .np_plot_conditional_empty_bands(terr, terr.all,
          empty.uncertainty, plot.errors.type)
        terr <- disclosed$err; terr.all <- disclosed$all.err

        pc = (.np_plot_center_is_bias_corrected(plot.errors.center))
        center.val <- if(pc) terr[,3] else tcomp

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

      } else if (plot.errors.method == "asymptotic") {
        terr.obj <- .np_plot_asymptotic_error_from_se(
          se = tcerr,
          alpha = plot.errors.alpha,
          band.type = plot.errors.type,
          m = length(tcomp)
        )
        if (quantile.joint)
          terr.obj <- .np_plot_quantile_interval(terr.obj,
            bws, xdat, ydat, x.eval, tau, tcomp, tcerr,
            alpha = plot.errors.alpha, band.type = plot.errors.type,
            gaussian.draws = gaussian.draws)
        if (joint.eligible)
          terr.obj <- .np_plot_density_interval(terr.obj,
            bws, xdat, x.eval[, 1L, drop = FALSE], tcerr, tcomp,
            y = ydat, ey = x.eval[, 2L, drop = FALSE], cdf = cdf,
            alpha = plot.errors.alpha, band.type = plot.errors.type,
            gaussian.draws = gaussian.draws)
        terr[,1:2] <- terr.obj$err
        terr.all <- terr.obj$all.err
        center.val <- tcomp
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
                    .np_plot_all_surface_range(tcomp, lerr, herr,
                                               lerr.all, herr.all)
                  else if ((joint.eligible || quantile.joint) && identical(plot.errors.type, "simultaneous"))
                    .np_plot_joint_panel_range(tcomp, terr)
                  else
                    .np_plot_finite_range(c(tcomp, lerr, herr))
              } else
                .np_plot_finite_range(tcomp)
          zlim <- .np_plot_expand_surface_range(zlim)
      }

      if (plot.behavior != "plot"){
        ret.fun <- switch(tboo,
                          "quant" = qregression,
                          "dist" = condistribution,
                          "dens" = condensity)
        # Preserve frame dimensions and trained names in the returned object.
        # The evaluation and bootstrap inputs above are unchanged.
        result.x <- if (quantreg) x.eval else x.eval[, 1L, drop = FALSE]
        names(result.x) <- bws$xnames
        ret.args <- list(bws = bws, xeval = result.x, ntrain = dim(xdat)[1])
        if (quantreg) {
          ret.args$tau <- tau
          ret.args$quantile <- tcomp
          ret.args$quanterr <- terr[,1:2]
        } else {
          result.y <- x.eval[, 2L, drop = FALSE]
          names(result.y) <- bws$ynames
          ret.args$yeval <- result.y
          if (cdf) ret.args$condist <- tcomp else ret.args$condens <- tcomp
          ret.args$conderr <- terr[,1:2]
          ret.args$proper.requested <- tobj$proper.requested
          ret.args$proper.applied <- tobj$proper.applied
          ret.args$proper.method <- tobj$proper.method
          ret.args$condens.raw <- tobj$condens.raw
          ret.args$proper.info <- tobj$proper.info
        }
        cd1 <- do.call(ret.fun, ret.args)
        if (!is.null(surface.boot.se)) cd1[[".plot_std_error"]] <- surface.boot.se
        if (.ordinary.sd || move) cd1$inference <- terr.obj$inference
        if (joint.eligible || quantile.joint)
          cd1 <- .np_plot_density_band_fields(cd1, terr.obj)
        if (plot.errors && identical(plot.errors.type, "all"))
          cd1[[".plot_band_widths"]] <- terr.all
        cd1[[".plot_rows"]] <- list(estimate = tcomp,
          corrected = terr[, 3L], widths = terr[, 1:2, drop = FALSE])
        cd1$bias = NA
        cd1$bias.corrected = NA

        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          cd1 <- .np_plot_add_bias_fields(cd1, tcomp, terr[,3])
        
        if(new.conditional)
          cd1 <- .np_conditional_plot_fields(cd1,conditional.interval,plot.errors.type)
        if (plot.behavior == "data")
          return(publish.plot(list(cd1 = cd1)))
      }


      # rows = constant x2
      # cols = constant x1

      xlab.val <- scalar_default(xlab, gen.label(names(xdat)[1], "X"))
      ylab.val <- scalar_default(ylab, gen.label(names(ydat)[1], "Y"))
      zlab.val <- scalar_default(zlab, paste("Conditional", if (cdf) "Distribution" else "Density"))

      if (identical(renderer, "rgl")) {
        rgl.first.render <- .np_plot_first_render_state()
        on.exit(.np_plot_activity_end(rgl.first.render$activity), add = TRUE)
        rgl.view <- .np_plot_rgl_view_angles(theta = theta, phi = phi)
        main.val <- if (!is.null(main)) main else NULL
        .np_plot_first_render_begin(rgl.first.render)
        rgl.out <- .np_plot_render_surface_rgl(
          automatic.limits = .np_plot_rgl_automatic_limits(saved.plot.style),
          xlim = xlim, ylim = ylim,
          x = x1.eval,
          y = x2.eval,
          z = tdens,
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
                x1 = xdat[,1],
                x2 = if (quantreg) xdat[,2] else ydat[,1],
                zlim = zlim
              )
            }
            if (plot.errors) {
              .np_plot_error_surfaces_rgl(
                  construction = draw.label,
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
          }
        )
        .np_plot_first_render_end(rgl.first.render)
        return(.np_plot_rgl_finalize(
          rgl.out = rgl.out,
          plot.behavior = plot.behavior,
          plot.data = publish.plot(list(cd1 = cd1))
        ))
      }

      rotate.defaults <- .np_plot_rotate_defaults()
      dtheta = rotate.defaults$dtheta
      persp.col = grDevices::adjustcolor(
        .np_plot_persp_surface_colors(z = tdens, col = col),
        alpha.f = .np_plot_surface_alpha("base")
      )
      first.render.activity <- NULL
      first.render.pending <- TRUE
      on.exit(.np_plot_activity_end(first.render.activity), add = TRUE)
      frame.theta <- (0:((360 %/% dtheta - 1L) * rotate)) * dtheta + theta
      rotation.progress <- .np_plot_rotation_progress_begin(length(frame.theta))
      on.exit(.np_plot_rotation_progress_end(rotation.progress), add = TRUE)
      
      for (frame.idx in seq_along(frame.theta)){
          i <- frame.theta[[frame.idx]]
          if (isTRUE(first.render.pending))
            first.render.activity <- .np_plot_activity_begin("Rendering plot surface")
          persp.args <- list(
            x = x1.eval,
            y = x2.eval,
            z = tdens,
            zlim = zlim,
            col = persp.col,
            border = scalar_default(border, .np_plot_color("surface_border")),
            ticktype = "detailed",
            cex.axis = scalar_default(cex.axis, par()$cex.axis),
            cex.lab = scalar_default(cex.lab, par()$cex.lab),
            cex.main = scalar_default(cex.main, par()$cex.main),
            cex.sub = scalar_default(cex.sub, par()$cex.sub),
            lwd = .np_plot_lwd("surface_border", scalar_default(lwd, par()$lwd)),
            xlab = xlab.val,
            ylab = ylab.val,
            zlab = zlab.val,
            theta = i,
            phi = phi,
            main = scalar_default(main, "")
          )
          persp.args <- .np_plot_apply_limits(persp.args, xlim, ylim)
          persp.mat <- .np_plot_render_surface_base_frame(
            persp.args = persp.args,
            xlim = range(x1.eval, finite = TRUE),
            ylim = range(x2.eval, finite = TRUE),
            zlim = zlim
          )
          if (plot.rug) {
            .np_plot_draw_floor_rug_persp(
              x1 = xdat[,1],
              x2 = if (quantreg) xdat[,2] else ydat[,1],
              zlim = zlim,
              persp.mat = persp.mat
            )
          }

          if (isTRUE(first.render.pending)) {
            .np_plot_activity_end(first.render.activity)
            first.render.activity <- NULL
            first.render.pending <- FALSE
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
                construction = draw.label,
                plot.errors.method = plot.errors.method,
                plot.errors.type = plot.errors.type,
                plot.errors.alpha = plot.errors.alpha,
                plot.errors.center = plot.errors.center,
                sub.supplied = sub.supplied,
                plot.args = persp.args,
                context = engine.ctx$annotation,
                continuous = if (quantreg) {
                  isTRUE(bws$xncon == 2L)
                } else {
                  isTRUE(bws$xncon + bws$yncon == 2L)
                },
                fixed = !isTRUE(rotate)
              )
            )
            if (plot.errors.type == "all" && !is.null(lerr.all) && !is.null(herr.all)) {
              .np_plot_draw_all_band_legend(
                construction = .np_plot_surface_legend_method(draw.label, rotate),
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

          rotation.progress <- .np_plot_rotation_progress_tick(rotation.progress, done = frame.idx)
          Sys.sleep(if (isTRUE(rotate)) rotate.defaults$sleep else 0.5)
      }

      if (plot.behavior == "plot-data")
        return(publish.plot(list(cd1 = cd1)))
    } else {

      dsf = if (gradients) bws$xndim else 1
      tot.dim = bws$xndim + bws$yndim - quantreg
      .np_plot_progress_plan(tot.dim * if (gradients) sum(plot.gradient.available) else 1L)

      plot.layout <- .np_plot_layout_begin(
        plot.behavior = plot.behavior,
        plot.par.mfrow = plot.par.mfrow,
        mfrow = n2mfrow(dsf * tot.dim)
      )

      x.ev = xdat[1,,drop = FALSE]
      y.ev = ydat[1,,drop = FALSE]

      for (i in seq_len(bws$xndim))
        x.ev[1,i] = uocquantile(xdat[,i], prob=xq[i])

      for (i in seq_len(bws$yndim))
        y.ev[1,i] = uocquantile(ydat[,i], prob=yq[i])


      maxneval = max(c(sapply(xdat,nlevels), sapply(ydat,nlevels), neval))

      exdat = xdat[rep(1, maxneval), , drop = FALSE]
      eydat = as.data.frame(matrix(data = 0, nrow = maxneval, ncol = bws$yndim))

      for (i in seq_len(bws$xndim))
        exdat[,i] = x.ev[1,i]

      for (i in seq_len(bws$yndim))
        eydat[,i] = y.ev[1,i]

      if (common.scale){
        data.eval = matrix(data = NA, nrow = maxneval,
          ncol = tot.dim*dsf)
        
        data.err = matrix(data = NA, nrow = maxneval,
          ncol = 3*tot.dim*dsf)
        data.err.all = vector("list", tot.dim*dsf)

        allei = as.data.frame(matrix(data = NA, nrow = maxneval,
          ncol = tot.dim))

        all.bxp = list()
      }

      all.isFactor = c(vapply(xdat, is.factor, logical(1)), vapply(ydat, is.factor, logical(1)))

      plot.out = list()

      temp.err = matrix(data = NA, nrow = maxneval, ncol = 3)
      temp.dens = replicate(maxneval, NA)
      ## plotting controls
      plot.bootstrap <- plot.errors.method == "bootstrap"
      tylabE <- if (quantreg) paste(tau, "quantile") else paste("Conditional", if (cdf) "Distribution" else "Density")
      plotOnEstimate <- (plot.errors.center == "estimate")

      conditional_gradient_axis_label <- function(component) {
        .np_plot_conditional_gradient_axis_label(
          target = tylabE,
          predictor = bws$xnames[component],
          component = component,
          continuous = bws$ixcon,
          gradient.order = gradient.order
        )
      }

      if (move) {
        moved <- .np_plot_move_attempt(.np_plot_move_slices(
          bws, xdat, ydat, exdat, eydat, xtrim, ytrim, neval, cdf,
          gradients, plot.gradient.available, plot.errors.boot.num,
          plot.errors.type, plot.errors.alpha))
        move <- !is.null(moved)
        if (move) {
          bootstrap.errors <- function(slice.index, gradient.index, ...)
            moved[[slice.index]][[gradient.index]]
          draw.label <- "conditional-transport-score"
          if (plot.errors.type == "pmzsd") plot.errors.type <- "pointwise"
        }
      }
      plot.index = 0
      xOrY = "x"

      for (i in seq_len(bws$xndim)){
        plot.index = plot.index + 1
        temp.err[,] = NA
        temp.dens[] =  NA
        temp.boot = list()

        xi.factor = all.isFactor[plot.index]
        
        if (xi.factor){
          ei = levels(xdat[,i])
          ei = .np_factor_with_levels(ei, levels = ei)
          xi.neval = length(ei)
        } else {
          xi.neval = neval
          qi = trim.quantiles(xdat[,i], xtrim[i])
          ei = seq(qi[1], qi[2], length.out = neval)
        }

        if (xi.neval < maxneval){
          ei[(xi.neval+1):maxneval] = NA
        }

        if (quantreg) {
          tobj <- .np_plot_quantile_eval(
            allow.external = TRUE,
            need.errors = plot.behavior != "plot" || plot.errors.method == "asymptotic",
            txdat = xdat,
            tydat = ydat,
            exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
            gradients = gradients,
            lp.first.se.demand = if (plot.behavior != "plot") NULL else FALSE,
            cat.se.demand = if (plot.behavior != "plot") NULL else FALSE,
            tau = tau,
            bws = bws
          )
        } else {
          tobj <- .np_plot_conditional_eval(
          allow.external = TRUE, .np.empty.report = .np.empty.report,
            se = plot.behavior != "plot" || plot.errors.method == "asymptotic",
            bws = bws,
            xdat = xdat,
            ydat = ydat,
            exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
            eydat = eydat[seq_len(xi.neval),, drop = FALSE],
            cdf = cdf,
            gradients = gradients,
            lp.first.se.demand = if (plot.behavior != "plot" || plot.errors.method == "asymptotic") NULL else FALSE,
            cat.se.demand = if (plot.behavior != "plot" || plot.errors.method == "asymptotic") NULL else FALSE,
            gradient.order = gradient.order
          )
        }
        if (!quantreg && isTRUE(proper.args$proper.requested)) {
          tobj$proper.requested <- TRUE
          tobj$proper.applied <- FALSE
          tobj$proper.method <- proper.args$proper.method
          tobj$proper.info <- .np_condens_make_reason_info(
            reason = "x_slices_not_repeated",
            supported = FALSE
          )
        }

        
        empty.uncertainty <- .np_plot_conditional_empty_mask(bws, tobj$condens,
          eydat[seq_len(xi.neval),,drop=FALSE], plot.errors.center, gradients,
          proper.args$proper.requested, plot.errors.method)
        if (identical(plot.errors.method, "asymptotic"))
          tobj$conderr[empty.uncertainty] <- NA_real_

        ## Repeat each gradient component when requested

        eval.extract <- function(obj, jj){
          if (gradients) {
            if (quantreg) obj$quantgrad[,jj] else obj$congrad[,jj]
          } else if (quantreg) {
            obj$quantile
          } else if (cdf) {
            obj$condist
          } else {
            obj$condens
          }
        }
        err.extract <- function(obj, jj){
          if (!quantreg && is.null(obj[["conderr", exact = TRUE]]))
            return(rep.int(NA_real_, length(eval.extract(obj, jj))))
          if (gradients) {
            if (quantreg) rep(NA_real_, length(eval.extract(obj, jj))) else obj$congerr[,jj]
          } else if (quantreg) {
            obj$quanterr
          } else {
            obj$conderr
          }
        }

        if (plot.behavior != "plot"){
          plot.out[plot.index] = NA
          plot.out[[plot.index]] = tobj
        }

        for (j in seq_len(dsf)){
          component.available <- !isTRUE(gradients) || plot.gradient.available[j]
          temp.err[,] <- NA_real_
          temp.boot = list()
          component.boot.se <- NULL
          component.inference <- NULL
          temp.all.err <- NULL
          temp.dens[seq_len(xi.neval)] <- eval.extract(tobj, j)
          
          if (plot.errors && component.available){
            if (new.conditional) {
              conditional.interval <- .np_conditional_plot_interval(bws,xdat,ydat,
                subcol(exdat,ei,i)[seq_len(xi.neval),,drop=FALSE],eydat[seq_len(xi.neval),,drop=FALSE],cdf,plot.errors.method,
                plot.errors.boot.calibration,
                if(plot.errors.method=="bootstrap") plot.errors.boot.num else gaussian.draws,
                plot.errors.alpha,plot.errors.type,construction=bias.control$construction,
            simultaneous=bias.control[["simultaneous", exact = TRUE]],
            pilot.bandwidth=bias.control[["pilot.bandwidth", exact = TRUE]],
            block.check=bias.control[["block.check", exact = TRUE]],
            law=plot.errors.boot.method,blocklen=plot.errors.boot.blocklen,block.automatic=conditional.block.automatic)
              temp.err[seq_len(xi.neval),] <- conditional.interval$err
              temp.all.err <- conditional.interval$all.err
              if(plot.behavior!="plot") plot.out[[plot.index]] <-
                .np_conditional_plot_fields(plot.out[[plot.index]],conditional.interval,plot.errors.type)
            } else if (plot.errors.method == "asymptotic") {
              terr.j <- err.extract(tobj, j)
              asym.obj <- .np_plot_asymptotic_error_from_se(
                  se = terr.j,
                  alpha = plot.errors.alpha,
                  band.type = plot.errors.type,
                  m = xi.neval
                )
              if (quantile.joint) {
                asym.obj <- .np_plot_quantile_interval(asym.obj,
                  bws, xdat, ydat, subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                  tau, temp.dens[seq_len(xi.neval)], terr.j,
                  gradient = if (gradients) j else NULL,
                  gradient.order = gradient.order, alpha = plot.errors.alpha,
                  band.type = plot.errors.type, gaussian.draws = gaussian.draws)
                if (plot.behavior != "plot")
                  plot.out[[plot.index]] <- .np_plot_quantile_band_fields(
                    plot.out[[plot.index]], asym.obj, if (gradients) j else NULL)
              }
              if (joint.eligible) {
                asym.obj <- .np_plot_density_interval(asym.obj,
                  bws, xdat, subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                  terr.j, temp.dens[seq_len(xi.neval)],
                  y = ydat, ey = eydat[seq_len(xi.neval),, drop = FALSE],
                  cdf = cdf, gradient = if (gradients) j else NULL,
                  gradient.order = gradient.order, alpha = plot.errors.alpha,
                  band.type = plot.errors.type, gaussian.draws = gaussian.draws)
                if (plot.behavior != "plot")
                  plot.out[[plot.index]] <- .np_plot_density_band_fields(
                    plot.out[[plot.index]], asym.obj, gradients, j)
              }
                temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
                temp.all.err <- asym.obj$all.err
            }
            else if (plot.errors.method == "bootstrap"){
              temp.boot <- withCallingHandlers(bootstrap.errors(
                        xdat = xdat, .ordinary.sd = .ordinary.sd,
                        ydat = ydat,
                        exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                        eydat = eydat[seq_len(xi.neval),, drop = FALSE],
                        cdf = cdf,
                        quantreg = quantreg,
                        tau = tau,
                        gradients = gradients,
                        gradient.order = gradient.order,
                        gradient.index = j,
                        slice.index = plot.index,
                        plot.errors.boot.method = plot.errors.boot.method,
                        plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                        plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                        plot.errors.boot.num = plot.errors.boot.num,
                        plot.errors.center = plot.errors.center,
                        plot.errors.type = plot.errors.type,
                        plot.errors.alpha = plot.errors.alpha,
                        progress.target = .np_plot_conditional_bootstrap_target_label(
                          bws = bws,
                          slice.index = plot.index,
                          gradients = gradients,
                          gradient.index = if (gradients) i else 0L
                        ),
                        bws = bws), np_ordinary_spread = mark.ordinary)
              temp.err[seq_len(xi.neval),] <- temp.boot[["boot.err"]]
              temp.all.err <- temp.boot[["boot.all.err"]]
              disclosed <- .np_plot_conditional_empty_bands(temp.err, temp.all.err,
                empty.uncertainty, plot.errors.type)
              temp.err <- disclosed$err; temp.all.err <- disclosed$all.err
              component.boot.se <- .np_plot_conditional_bootstrap_se(temp.boot, empty.uncertainty)
              if (.ordinary.sd || move) component.inference <- temp.boot$inference
              temp.boot <- temp.boot[["bxp"]]
              if (!plot.bxp.out){
                temp.boot$out <- numeric()
                temp.boot$group <- integer()
              }
            }
          }
          
          if (common.scale){
            allei[,plot.index] = ei
            data.eval[,(plot.index-1)*dsf+j] = temp.dens
            if (plot.errors){
              all.bxp[plot.index] = NA
              all.bxp[[plot.index]] = temp.boot

              data.err[,seq(3*((plot.index-1)*dsf+j)-2,length=3)] = temp.err
              data.err.all[(plot.index-1)*dsf+j] = list(temp.all.err)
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
              plot.args$y <- .np_plot_geometry_values(temp.dens)
            panel.ylim <- if (plot.errors) {
              .np_plot_panel_error_range(
                estimate = temp.dens,
                err = temp.err,
                all.err = temp.all.err,
                plot.errors.type = plot.errors.type,
                plotOnEstimate = plotOnEstimate
              )
            } else {
              range(temp.dens, finite = TRUE)
            }
            if (!all(is.finite(panel.ylim)))
              panel.ylim <- c(-1, 1)
            panel.ylim <- .np_plot_resolve_requested_ylim(panel.ylim, ylim)
            plot.args$ylim <- panel.ylim
            plot.args$xlab <- scalar_default(xlab, gen.label(if (xOrY == "x") bws$xnames[i] else bws$ynames[i], paste(toupper(xOrY), i, sep = "")))
            plot.args$ylab <- scalar_default(ylab, if (gradients) conditional_gradient_axis_label(j) else tylabE)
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
            ordered.shade <- xi.factor && ordered.pilot && xOrY == "x" &&
              is.ordered(xdat[[i]]) && !(plot.bootstrap && plot.bxp)
            if (plot.errors && (ordered.shade || (!xi.factor && identical(plot.errors.style, "band"))) &&
                component.available &&
                .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, draw.label)) {
              ribbon.err <- temp.err
              plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
                .np_plot_error_center(plot.args$y, ribbon.err, FALSE), ribbon.err, temp.all.err, plot.errors.type, discrete = ordered.shade)
            }
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            if (plot.rug && !xi.factor)
              .np_plot_draw_rug_1d(if (xOrY == "x") xdat[,i] else ydat[,i])

            ## error plotting evaluation
            if (plot.errors && component.available &&
                !(xi.factor && plot.bootstrap && plot.bxp)){
              panel.annotation <- .np_plot_variability_annotation_spec(
                construction = draw.label,
                plot.errors.method = plot.errors.method,
                plot.errors.type = plot.errors.type,
                plot.errors.alpha = plot.errors.alpha,
                plot.errors.center = plot.errors.center,
                sub.supplied = sub.supplied,
                plot.args = plot.args,
                context = engine.ctx$annotation,
                continuous = !xi.factor
              )
              if (plot.errors.type == "all") {
                .np_plot_draw_all_errors_with_gaps(
                  ribbon = .np_plot_ribbon_fill(plot.args),
                  construction = draw.label,
                  ex = as.numeric(ei),
                  center = .np_plot_error_center(temp.dens, temp.err, plotOnEstimate),
                  all.err = temp.all.err,
                  plot.errors.method = plot.errors.method,
                  xi.factor = xi.factor,
                  legend = plot.legend,
                  annotation = panel.annotation)
                .np_plot_draw_bias_center_1d(
                  x = ei,
                  center = .np_plot_error_center(temp.dens, temp.err, plotOnEstimate),
                  xi.factor = xi.factor,
                  plotOnEstimate = plotOnEstimate,
                  legend = plot.legend,
                  estimate.col = plot.args$col,
                  estimate.lty = plot.args$lty,
                  estimate.lwd = plot.args$lwd,
                  draw.legend = FALSE)
              } else {
                .np_plot_draw_bias_center_1d(
                  ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                  x = ei,
                  center = .np_plot_error_center(temp.dens, temp.err, plotOnEstimate),
                  xi.factor = xi.factor,
                  plotOnEstimate = plotOnEstimate,
                  legend = plot.legend,
                  estimate.col = plot.args$col,
                  estimate.lty = plot.args$lty,
                  estimate.lwd = plot.args$lwd)
                draw.vec <- .np_plot_error_vectors_with_gaps(ei, temp.dens, temp.err, plotOnEstimate)
                draw.args <- list(
                  ex = draw.vec$x,
                  ely = draw.vec$lower,
                  ehy = draw.vec$upper,
                  plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                  plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                  plot.errors.bar.num = plot.errors.bar.num,
                  lty = if (xi.factor) 1 else 2,
                  annotation = panel.annotation
                )
                do.call(.np_plot_draw_errors_with_gaps, draw.args)
              }
            }
          }
        
          if (plot.behavior != "plot" && plot.errors) {
            err.name <- if (gradients) paste("gc", j, "err", sep = "") else if (quantreg) "quanterr" else "conderr"
            bias.name <- if (gradients) paste("gc", j, "bias", sep = "") else "bias"
            corrected.name <- if (gradients) paste("gc", j, "bias.corrected", sep = "") else "bias.corrected"
            plot.out[[plot.index]][[err.name]] <- if (component.available && quantreg) {
              .np_plot_joint_interval_rows(
                cbind(-temp.err[, 1], temp.err[, 2]), temp.dens,
                joint.eligible || quantile.joint, plot.errors.type)
            } else {
              cbind(-temp.err[seq_len(xi.neval), 1],
                    temp.err[seq_len(xi.neval), 2])
            }
            plot.out[[plot.index]] <- .np_plot_add_named_bias_fields(
              plot.out[[plot.index]],
              estimate = temp.dens,
              bias.corrected = temp.err[,3],
              bias.name = bias.name,
              corrected.name = corrected.name)
            plot.out[[plot.index]]$bxp <- temp.boot
            plot.out[[plot.index]] <- .np_plot_data_publish_target(
              plot.out[[plot.index]], if (gradients) paste0("gradient", j) else "value",
              corrected = temp.err[seq_len(xi.neval), 3L],
              std_error = if (identical(plot.errors.method, "asymptotic")) err.extract(tobj, j) else component.boot.se,
              bands = if (identical(plot.errors.type, "all")) temp.all.err else NULL,
              boxplot = temp.boot, inference = component.inference)
          }
        }
      }

      if (!quantreg){
        xOrY = "y"
        for (i in seq_len(bws$yndim)){
          plot.index = plot.index + 1
          temp.err[,] = NA
          temp.dens[] =  NA
          temp.boot = list()

          xi.factor = all.isFactor[plot.index]
          
          if (xi.factor){
            ei = bws$ydati$all.ulev[[i]]
            xi.neval = length(ei)
          } else {
            xi.neval = neval
            qi = trim.quantiles(ydat[,i], ytrim[i])
            ei = seq(qi[1], qi[2], length.out = neval)
          }

          if (xi.neval < maxneval){
            ei[(xi.neval+1):maxneval] = NA
          }

          if (quantreg) {
            tobj <- .np_plot_quantile_eval(
              allow.external = TRUE,
              need.errors = plot.behavior != "plot" || plot.errors.method == "asymptotic",
              txdat = xdat,
              tydat = ydat,
              eydat = subcol(eydat,ei,i)[seq_len(xi.neval),, drop = FALSE],
              gradients = gradients,
              lp.first.se.demand = if (plot.behavior != "plot") NULL else FALSE,
              tau = tau,
              cat.se.demand = if (plot.behavior != "plot") NULL else FALSE,
              bws = bws
            )
          } else {
            tobj <- .np_plot_conditional_eval(
          allow.external = TRUE, .np.empty.report = .np.empty.report,
              se = plot.behavior != "plot" || plot.errors.method == "asymptotic",
              bws = bws,
              xdat = xdat,
              ydat = ydat,
              exdat = exdat[seq_len(xi.neval),, drop = FALSE],
              eydat = subcol(eydat,ei,i)[seq_len(xi.neval),, drop = FALSE],
              cdf = cdf,
              gradients = gradients,
              lp.first.se.demand = if (plot.behavior != "plot" || plot.errors.method == "asymptotic") NULL else FALSE,
              gradient.order = gradient.order,
              cat.se.demand = if (plot.behavior != "plot" || plot.errors.method == "asymptotic") NULL else FALSE,
              proper = isTRUE(proper.args$proper.requested),
              proper.method = proper.args$proper.method,
              proper.control = proper.args$proper.control
            )
          }

          
            empty.uncertainty <- .np_plot_conditional_empty_mask(bws, tobj$condens,
            subcol(eydat,ei,i)[seq_len(xi.neval),,drop=FALSE], plot.errors.center, gradients,
            proper.args$proper.requested, plot.errors.method)
          if (identical(plot.errors.method, "asymptotic"))
            tobj$conderr[empty.uncertainty] <- NA_real_

          ## Repeat each gradient component when requested

          eval.extract <- function(obj, jj){
            if (gradients) {
              if (quantreg) obj$quantgrad[,jj] else obj$congrad[,jj]
            } else if (quantreg) {
              obj$quantile
            } else if (cdf) {
              obj$condist
            } else {
              obj$condens
            }
          }
          err.extract <- function(obj, jj){
            if (!quantreg && is.null(obj[["conderr", exact = TRUE]]))
              return(rep.int(NA_real_, length(eval.extract(obj, jj))))
            if (gradients) {
              if (quantreg) rep(NA_real_, length(eval.extract(obj, jj))) else obj$congerr[,jj]
            } else if (quantreg) {
              obj$quanterr
            } else {
              obj$conderr
            }
          }

          if (plot.behavior != "plot"){
            plot.out[plot.index] = NA
            plot.out[[plot.index]] = tobj
          }

          for (j in seq_len(dsf)){
            component.available <- !isTRUE(gradients) || plot.gradient.available[j]
            temp.err[,] <- NA_real_
            temp.boot = list()
            component.boot.se <- NULL
            component.inference <- NULL
            temp.all.err <- NULL
            temp.dens[seq_len(xi.neval)] <- eval.extract(tobj, j)
            
            if (plot.errors && component.available){
              if (new.conditional) {
              conditional.interval <- .np_conditional_plot_interval(bws,xdat,ydat,
                exdat[seq_len(xi.neval),,drop=FALSE],subcol(eydat,ei,i)[seq_len(xi.neval),,drop=FALSE],cdf,plot.errors.method,
                plot.errors.boot.calibration,
                if(plot.errors.method=="bootstrap") plot.errors.boot.num else gaussian.draws,
                plot.errors.alpha,plot.errors.type,construction=bias.control$construction,
            simultaneous=bias.control[["simultaneous", exact = TRUE]],
            pilot.bandwidth=bias.control[["pilot.bandwidth", exact = TRUE]],
            block.check=bias.control[["block.check", exact = TRUE]],
            law=plot.errors.boot.method,blocklen=plot.errors.boot.blocklen,block.automatic=conditional.block.automatic)
              temp.err[seq_len(xi.neval),] <- conditional.interval$err
              temp.all.err <- conditional.interval$all.err
              if(plot.behavior!="plot") plot.out[[plot.index]] <-
                .np_conditional_plot_fields(plot.out[[plot.index]],conditional.interval,plot.errors.type)
            } else if (plot.errors.method == "asymptotic") {
                terr.j <- err.extract(tobj, j)
                asym.obj <- .np_plot_asymptotic_error_from_se(
                  se = terr.j,
                  alpha = plot.errors.alpha,
                  band.type = plot.errors.type,
                  m = xi.neval
                )
                if (joint.eligible) {
                  asym.obj <- .np_plot_density_interval(asym.obj,
                    bws, xdat, exdat[seq_len(xi.neval),, drop = FALSE],
                    terr.j, temp.dens[seq_len(xi.neval)],
                    y = ydat, ey = subcol(eydat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                    cdf = cdf, gradient = if (gradients) j else NULL,
                    gradient.order = gradient.order, alpha = plot.errors.alpha,
                    band.type = plot.errors.type, gaussian.draws = gaussian.draws)
                  if (plot.behavior != "plot")
                    plot.out[[plot.index]] <- .np_plot_density_band_fields(
                      plot.out[[plot.index]], asym.obj, gradients, j)
                }
                temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
                temp.all.err <- asym.obj$all.err
              }
              else if (plot.errors.method == "bootstrap"){
                temp.boot <- withCallingHandlers(bootstrap.errors(
                          xdat = xdat, .ordinary.sd = .ordinary.sd,
                          ydat = ydat,
                          exdat = exdat[seq_len(xi.neval),, drop = FALSE],
                          eydat = subcol(eydat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                          cdf = cdf,
                          quantreg = quantreg,
                          tau = tau,
                          gradients = gradients,
                          gradient.order = gradient.order,
                          gradient.index = j,
                          slice.index = plot.index,
                          plot.errors.boot.method = plot.errors.boot.method,
                          plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                          plot.errors.boot.num = plot.errors.boot.num,
                          plot.errors.center = plot.errors.center,
                          plot.errors.type = plot.errors.type,
                          plot.errors.alpha = plot.errors.alpha,
                          progress.target = .np_plot_conditional_bootstrap_target_label(
                            bws = bws,
                            slice.index = plot.index,
                            gradients = gradients,
                            gradient.index = if (gradients) i else 0L
                          ),
                          proper = isTRUE(proper.args$proper.requested),
                          proper.method = proper.args$proper.method,
                          proper.control = proper.args$proper.control,
                          bws = bws), np_ordinary_spread = mark.ordinary)
                temp.err[seq_len(xi.neval),] <- temp.boot[["boot.err"]]
                temp.all.err <- temp.boot[["boot.all.err"]]
              disclosed <- .np_plot_conditional_empty_bands(temp.err, temp.all.err,
                empty.uncertainty, plot.errors.type)
              temp.err <- disclosed$err; temp.all.err <- disclosed$all.err
                component.boot.se <- .np_plot_conditional_bootstrap_se(temp.boot, empty.uncertainty)
                if (.ordinary.sd || move) component.inference <- temp.boot$inference
                temp.boot <- temp.boot[["bxp"]]
                if (!plot.bxp.out){
                  temp.boot$out <- numeric()
                  temp.boot$group <- integer()
                }
              }
            }
            
            if (common.scale){
              allei[,plot.index] = ei
              data.eval[,(plot.index-1)*dsf+j] = temp.dens
              if (plot.errors){
                all.bxp[plot.index] = NA
                all.bxp[[plot.index]] = temp.boot

                data.err[,seq(3*((plot.index-1)*dsf+j)-2,length=3)] = temp.err
                data.err.all[(plot.index-1)*dsf+j] = list(temp.all.err)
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
                plot.args$y <- temp.dens
              panel.ylim <- if (plot.errors) {
                .np_plot_panel_error_range(
                  estimate = temp.dens,
                  err = temp.err,
                  all.err = temp.all.err,
                  plot.errors.type = plot.errors.type,
                  plotOnEstimate = plotOnEstimate
                )
              } else {
                range(temp.dens, finite = TRUE)
              }
              if (!all(is.finite(panel.ylim)))
                panel.ylim <- c(-1, 1)
              panel.ylim <- .np_plot_resolve_requested_ylim(panel.ylim, ylim)
              plot.args$ylim <- panel.ylim
              plot.args$xlab <- scalar_default(xlab, gen.label(if (xOrY == "x") bws$xnames[i] else bws$ynames[i], paste(toupper(xOrY), i, sep = "")))
              plot.args$ylab <- scalar_default(ylab, if (gradients) conditional_gradient_axis_label(j) else tylabE)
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
              ordered.shade <- xi.factor && ordered.pilot && xOrY == "x" &&
                is.ordered(xdat[[i]]) && !(plot.bootstrap && plot.bxp)
              if (plot.errors && (ordered.shade || (!xi.factor && identical(plot.errors.style, "band"))) &&
                  component.available &&
                  .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, draw.label)) {
                ribbon.err <- temp.err
                plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
                  .np_plot_error_center(plot.args$y, ribbon.err, FALSE), ribbon.err, temp.all.err, plot.errors.type, discrete = ordered.shade)
              }
              do.call(plot.fun, .np_plot_literal_labels(plot.args))
              if (plot.rug && !xi.factor)
                .np_plot_draw_rug_1d(if (xOrY == "x") xdat[,i] else ydat[,i])

              ## error plotting evaluation
              if (plot.errors && component.available &&
                  !(xi.factor && plot.bootstrap && plot.bxp)){
                panel.annotation <- .np_plot_variability_annotation_spec(
                construction = draw.label,
                  plot.errors.method = plot.errors.method,
                  plot.errors.type = plot.errors.type,
                  plot.errors.alpha = plot.errors.alpha,
                  plot.errors.center = plot.errors.center,
                  sub.supplied = sub.supplied,
                  plot.args = plot.args,
                  context = engine.ctx$annotation,
                  continuous = !xi.factor
                )
                if (plot.errors.type == "all") {
                  .np_plot_draw_all_errors_with_gaps(
                  ribbon = .np_plot_ribbon_fill(plot.args),
                  construction = draw.label,
                    ex = as.numeric(ei),
                    center = .np_plot_error_center(temp.dens, temp.err, plotOnEstimate),
                    all.err = temp.all.err,
                    plot.errors.method = plot.errors.method,
                    xi.factor = xi.factor,
                  legend = plot.legend,
                    annotation = panel.annotation)
                  .np_plot_draw_bias_center_1d(
                    x = ei,
                    center = .np_plot_error_center(temp.dens, temp.err, plotOnEstimate),
                    xi.factor = xi.factor,
                    plotOnEstimate = plotOnEstimate,
                    legend = plot.legend,
                    estimate.col = plot.args$col,
                    estimate.lty = plot.args$lty,
                    estimate.lwd = plot.args$lwd,
                    draw.legend = FALSE)
                } else {
                  .np_plot_draw_bias_center_1d(
                    ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                    x = ei,
                    center = .np_plot_error_center(temp.dens, temp.err, plotOnEstimate),
                    xi.factor = xi.factor,
                    plotOnEstimate = plotOnEstimate,
                    legend = plot.legend,
                    estimate.col = plot.args$col,
                    estimate.lty = plot.args$lty,
                    estimate.lwd = plot.args$lwd)
                  draw.vec <- .np_plot_error_vectors_with_gaps(ei, temp.dens, temp.err, plotOnEstimate)
                  draw.args <- list(
                    ex = draw.vec$x,
                    ely = draw.vec$lower,
                    ehy = draw.vec$upper,
                    plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                    plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                    plot.errors.bar.num = plot.errors.bar.num,
                    lty = if (xi.factor) 1 else 2,
                    annotation = panel.annotation
                  )
                  do.call(.np_plot_draw_errors_with_gaps, draw.args)
                }
              }
            }
              
            if (plot.behavior != "plot" && plot.errors) {
              err.name <- if (gradients) paste("gc", j, "err", sep = "") else if (quantreg) "quanterr" else "conderr"
              bias.name <- if (gradients) paste("gc", j, "bias", sep = "") else "bias"
              corrected.name <- if (gradients) paste("gc", j, "bias.corrected", sep = "") else "bias.corrected"
              plot.out[[plot.index]][[err.name]] <- if (component.available && quantreg) {
                .np_plot_joint_interval_rows(
                cbind(-temp.err[, 1], temp.err[, 2]), temp.dens,
                joint.eligible || quantile.joint, plot.errors.type)
              } else {
                cbind(-temp.err[seq_len(xi.neval), 1],
                      temp.err[seq_len(xi.neval), 2])
              }
              plot.out[[plot.index]] <- .np_plot_add_named_bias_fields(
                plot.out[[plot.index]],
                estimate = temp.dens,
                bias.corrected = temp.err[,3],
                bias.name = bias.name,
                corrected.name = corrected.name)
              plot.out[[plot.index]]$bxp <- temp.boot
              plot.out[[plot.index]] <- .np_plot_data_publish_target(
                plot.out[[plot.index]], if (gradients) paste0("gradient", j) else "value",
                corrected = temp.err[seq_len(xi.neval), 3L],
                std_error = if (identical(plot.errors.method, "asymptotic")) err.extract(tobj, j) else component.boot.se,
                bands = if (identical(plot.errors.type, "all")) temp.all.err else NULL,
                boxplot = temp.boot, inference = component.inference)
            }
          }
        }
      }
      
      if (common.scale){
        panel.range <- .np_plot_common_panel_range(
          data.eval, if (plot.errors) data.err, data.err.all, plot.errors.type, plotOnEstimate)
        y.min <- panel.range[1L]
        y.max <- panel.range[2L]

        if (plot.behavior != "plot" && is.finite(y.min) && is.finite(y.max))
          saved.common.ylim <- c(y.min, y.max)
        if(!is.null(ylim)){
          y.min = ylim[1]
          y.max = ylim[2]
        }
        
        xOrY = "x"
        
        if (plot.behavior != "data") for (plot.index in seq_len(tot.dim)){
          i = if (plot.index <= bws$xndim) plot.index else plot.index - bws$xndim

          if (plot.index > bws$xndim)
            xOrY <- "y"
            
          xi.factor = all.isFactor[plot.index]

          for (j in seq_len(dsf)){
            plot.layout <- .np_plot_layout_activate(plot.layout)
            .np_plot_variability_panel_begin(engine.ctx$annotation)
            ## plot evaluation
            idx <- (plot.index-1)*dsf+j
            plot.fun <- if (xi.factor) {
              .np_plot_panel_fun(plot.bootstrap = plot.bootstrap, plot.bxp = plot.bxp)
            } else {
              plot
            }
            plot.args <- .np_plot_apply_limits(list(), xlim = xlim)
            if (xi.factor) {
              if (plot.bootstrap && plot.bxp) plot.args$z <- all.bxp[[plot.index]] else plot.args$f <- allei[,plot.index]
            } else {
              plot.args$x <- allei[,plot.index]
            }
            if (!(xi.factor && plot.bootstrap && plot.bxp))
              plot.args$y <- .np_plot_geometry_values(data.eval[,idx])
            plot.args$ylim <- c(y.min, y.max)
            plot.args$xlab <- scalar_default(xlab, gen.label(if (xOrY == "x") bws$xnames[i] else bws$ynames[i], paste(toupper(xOrY), i, sep = "")))
            plot.args$ylab <- scalar_default(ylab, if (gradients) conditional_gradient_axis_label(j) else tylabE)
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
            ordered.shade <- xi.factor && ordered.pilot && xOrY == "x" &&
              is.ordered(xdat[[i]]) && !(plot.bootstrap && plot.bxp)
            if (plot.errors && (ordered.shade || (!xi.factor && identical(plot.errors.style, "band"))) &&
                .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, draw.label)) {
              ribbon.err <- data.err[, seq(3*idx - 2L, length.out = 3L), drop = FALSE]
              plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
                .np_plot_error_center(plot.args$y, ribbon.err, FALSE), ribbon.err, data.err.all[[idx]], plot.errors.type, discrete = ordered.shade)
            }
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            if (plot.rug && !xi.factor)
              .np_plot_draw_rug_1d(if (xOrY == "x") xdat[,i] else ydat[,i])

            ## error plotting evaluation
            if (plot.errors && !(xi.factor && plot.bootstrap && plot.bxp)){
              err.block <- data.err[, seq(3*idx - 2L, length.out = 3L), drop = FALSE]
              panel.annotation <- .np_plot_variability_annotation_spec(
                construction = draw.label,
                plot.errors.method = plot.errors.method,
                plot.errors.type = plot.errors.type,
                plot.errors.alpha = plot.errors.alpha,
                plot.errors.center = plot.errors.center,
                sub.supplied = sub.supplied,
                plot.args = plot.args,
                context = engine.ctx$annotation,
                continuous = !xi.factor
              )
              if (plot.errors.type == "all") {
                .np_plot_draw_all_errors_with_gaps(
                  ribbon = .np_plot_ribbon_fill(plot.args),
                  construction = draw.label,
                  ex = as.numeric(allei[,plot.index]),
                  center = .np_plot_error_center(data.eval[,idx], err.block, plotOnEstimate),
                  all.err = data.err.all[[idx]],
                  plot.errors.method = plot.errors.method,
                  xi.factor = xi.factor,
                  legend = plot.legend,
                  annotation = panel.annotation)
                .np_plot_draw_bias_center_1d(
                  x = allei[,plot.index],
                  center = .np_plot_error_center(data.eval[,idx], err.block, plotOnEstimate),
                  xi.factor = xi.factor,
                  plotOnEstimate = plotOnEstimate,
                  legend = plot.legend,
                  estimate.col = plot.args$col,
                  estimate.lty = plot.args$lty,
                  estimate.lwd = plot.args$lwd,
                  draw.legend = FALSE)
              } else {
                .np_plot_draw_bias_center_1d(
                  ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                  x = allei[,plot.index],
                  center = .np_plot_error_center(data.eval[,idx], err.block, plotOnEstimate),
                  xi.factor = xi.factor,
                  plotOnEstimate = plotOnEstimate,
                  legend = plot.legend,
                  estimate.col = plot.args$col,
                  estimate.lty = plot.args$lty,
                  estimate.lwd = plot.args$lwd)
                draw.vec <- .np_plot_error_vectors_with_gaps(allei[,plot.index], data.eval[,idx], err.block, plotOnEstimate)
                draw.args <- list(
                  ex = draw.vec$x,
                  ely = draw.vec$lower,
                  ehy = draw.vec$upper,
                  plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                  plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                  plot.errors.bar.num = plot.errors.bar.num,
                  lty = if (xi.factor) 1 else 2,
                  annotation = panel.annotation
                )
                do.call(.np_plot_draw_errors_with_gaps, draw.args)
              }
            }
          }
        }
      }

      if (plot.behavior != "data" && plot.par.mfrow)
        par(mfrow=c(1,1),cex=par()$cex)

      if (plot.behavior != "plot"){
        names(plot.out) = paste("cd", seq_len(tot.dim), sep="")
        return(publish.plot(plot.out))
      }
    }
  }
