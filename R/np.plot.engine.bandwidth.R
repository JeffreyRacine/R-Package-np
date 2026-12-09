.np_plot_bandwidth_engine <-
  function(bws,
           xdat,
           data = NULL,
           xq = 0.5,
           xtrim = 0.0,
           neval = 50,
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
           view = c("rotate","fixed"),
           plot.behavior = c("plot","plot-data","data"),
           plot.errors.method = c("none","bootstrap","asymptotic"),
           plot.errors.boot.method = c("inid", "fixed", "geom"),
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.blocklen = NULL,
           plot.errors.boot.num = 9999,
           plot.errors.center = c("estimate", "bias-corrected"),
           plot.errors.type = c("pmzsd","pointwise","bonferroni","simultaneous","all"),
           plot.errors.alpha = 0.05,
           plot.errors.style = c("band","bar"),
           plot.errors.bar = c("|","I"),
           plot.errors.bar.num = min(neval,25),
           plot.bxp = FALSE,
           plot.bxp.out = TRUE,
           plot.par.mfrow = TRUE,
           plot.rug = FALSE,
           ...,
           random.seed, gaussian.draws = 9999L, bias.control = NULL,
           plot.errors.boot.calibration = NULL, .ordinary.sd = FALSE){

    if (.np_data_formal_supplied(sys.call(), sys.function()))
      .np_plot_data_error()

    saved.plot.style <- list(xlab = xlab, ylab = ylab,
        main = main, sub = sub, xlim = xlim, ylim = ylim, col = col,
        lty = lty, lwd = lwd, type = type,
        theta = theta, phi = phi, zlab = zlab, zlim = zlim)
    saved.common.ylim <- NULL
    publish.plot <- function(value) .np_plot_data_publish_display(value,
      coordinates = xdat, roles = rep("X", ncol(xdat)), response = NULL,
      overlay = FALSE, rug = plot.rug,
      resampling = if (plot.errors.method == "bootstrap")
        list(law = plot.errors.boot.method,
             block_length = if (plot.errors.boot.method %in% c("fixed", "geom")) plot.errors.boot.blocklen),
      common_ylim = saved.common.ylim, surface_zlim = zlim, legend = plot.legend,
      axes = list(X = bws$xnames), value_label = "Density",
      surface_label = "Joint Density",
      caption = if (!sub.supplied && plot.errors.method != "none")
        list(band = plot.errors.type, construction = annotation.construction),
      style = utils::modifyList(plot.user.args, saved.plot.style),
      points_args = list(), boxplot = plot.bxp,
      interval_style = list(style = plot.errors.style, bar = plot.errors.bar,
        bar_num = plot.errors.bar.num, boxplot_outliers = plot.bxp.out))

    sub.supplied <- !missing(sub)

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

    miss.x <- missing(xdat)

    if(miss.x && !is.null(bws$formula)){
      tt <- terms(bws)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(bws$call), nomatch = 0)
    tmf <- bws$call[c(1,m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    mf.args <- as.list(tmf)[-1L]
    umf <- tmf <- .np_bws_formula_model_frame(bws, mf.args)

      xdat <- tmf[, .np_formula_term_names(attr(attr(tmf, "terms"),"term.labels")), drop = FALSE]
    } else {
      if(miss.x && !is.null(bws$call)){
        xdat <- data.frame(.np_eval_bws_call_arg(bws, "dat"))
      }
      xdat.was.vector <- is.atomic(xdat) && is.null(dim(xdat))
      xdat = .np_native_vector_frame_names(toFrame(xdat), xdat.was.vector, bws)
      xdat = na.omit(xdat)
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
    joint.request <- identical(error.request$method, "asymptotic") &&
      error.request$type %in% c("simultaneous", "all")
    if (!missing(gaussian.draws) && !joint.request)
      stop("gaussian.draws requires asymptotic simultaneous or all bands", call. = FALSE)
    joint.eligible <- joint.request
    if (joint.request)
      gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
    compact.sd.explicit <- !missing(plot.errors.boot.method) && !missing(plot.errors.type) &&
      identical(as.character(plot.errors.boot.method)[1L], "inid") &&
      error.request$type %in% c("pointwise", "simultaneous", "bonferroni", "all")
    bb.state <- if (identical(plot.errors.boot.method,"smoothed-beta-binomial")) {
      .np_udens_bb_options(list(bootstrap=plot.errors.boot.method,errors=error.request$method,
        center=plot.errors.center,band=error.request$type,
        plot.errors.boot.calibration=plot.errors.boot.calibration,bias.control=bias.control,
        plot.errors.boot.nonfixed=match.arg(plot.errors.boot.nonfixed),
        plot.errors.boot.blocklen=plot.errors.boot.blocklen),TRUE)
      .np_udens_bb_prepare(bws,xdat,if (missing(random.seed)) 42L else random.seed)
    } else NULL
    q6.state <- if (identical(plot.errors.boot.method, "smoothed-q6")) {
      if (identical(plot.errors.boot.calibration, "asymmetric-sd") && isTRUE(bws$ndim == 2L))
        .np_udens_q6_q2_asymmetric_prepare(bws,xdat,if (missing(random.seed)) 42L else random.seed) else
      if (identical(plot.errors.boot.calibration, "asymmetric-sd"))
        .np_udens_q6_asymmetric_prepare(bws,xdat,if (missing(random.seed)) 42L else random.seed,
          list(vary=1L,xtrim=xtrim,xq=xq)) else
        .np_udens_q6_prepare(bws,xdat,if (missing(random.seed)) 42L else random.seed)
    } else NULL
    compact.state <- NULL
    if (is.null(q6.state) && .np_udens_compact_normal_q2_request(bws, bias.control, plot.errors.center,
        error.request$method, error.request$type, plot.errors.boot.calibration))
      compact.state <- .np_udens_compact_normal_q2_public_prepare(bws, xdat,
        plot.errors.alpha, if (missing(random.seed)) 42L else random.seed)
    if (is.null(q6.state) && .np_udens_compact_request(bws, bias.control, plot.errors.center,
        error.request$method, plot.errors.boot.calibration, compact.sd.explicit))
      compact.state <- .np_udens_compact_public_prepare(bws, xdat,
        error.request$method, as.character(plot.errors.boot.method)[1L],
        error.request$type, plot.errors.boot.calibration, plot.errors.alpha,
        if (missing(random.seed)) 42L else random.seed)
    if (is.null(q6.state) && .np_udens_compact_q2_request(bws, bias.control, plot.errors.center,
        error.request$method, error.request$type, plot.errors.boot.calibration, compact.sd.explicit))
      compact.state <- .np_udens_compact_q2_public_prepare(bws, xdat,
        error.request$method, as.character(plot.errors.boot.method)[1L],
        error.request$type, plot.errors.boot.calibration, plot.errors.alpha,
        if (missing(random.seed)) 42L else random.seed)
    fgd.state <- NULL
    if (is.null(q6.state) && .np_udens_fgd_request(bws, bias.control, plot.errors.center,
        error.request$method, plot.errors.boot.calibration))
      fgd.state <- .np_udens_fgd_public_prepare(bws, xdat,
        error.request$method, as.character(plot.errors.boot.method)[1L],
        error.request$type, plot.errors.boot.calibration, plot.errors.alpha,
        if (missing(random.seed)) 42L else random.seed)
    beta.state <- NULL
    if (is.null(q6.state) && .np_udens_beta_request(bws, bias.control, plot.errors.center,
        error.request$method))
      beta.state <- .np_udens_beta_public_prepare(bws, xdat,
        error.request$method, as.character(plot.errors.boot.method)[1L],
        error.request$type, plot.errors.boot.calibration, plot.errors.alpha,
        if (missing(random.seed)) 42L else random.seed)
    density.block.automatic <- is.null(plot.errors.boot.blocklen)
    if (density.block.automatic && identical(plot.errors.center, "bias-corrected") &&
        identical(error.request$method, "bootstrap") &&
        length(plot.errors.boot.method) == 1L && plot.errors.boot.method %in% c("fixed", "geom") &&
        any(vapply(xdat, is.factor, logical(1L))) &&
        (is.null(bias.control) || (is.list(bias.control) &&
          identical(bias.control[["construction", exact = TRUE]], "joint-scale"))))
      stop("corrected mixed density block bootstrap requires an explicit np_boot_control(blocklen=...); automatic mixed block selection is not qualified", call. = FALSE)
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
      allow_asymptotic_simultaneous = joint.eligible,
      # Preserve the request for the density-specific admission check below.
      allow_asymptotic_bias = TRUE,
      allow_smoothed_q6 = !is.null(q6.state),
      allow_smoothed_beta_binomial = !is.null(bb.state),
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
    plot.errors <- normalized.opts$plot.errors
    bias.state <- if (!is.null(bb.state)) bb.state else if (!is.null(q6.state)) q6.state else if (!is.null(compact.state)) compact.state else if (!is.null(fgd.state)) fgd.state else if (!is.null(beta.state)) beta.state else .np_udens_plot_prepare(bias.control, bws, xdat,
      plot.errors.center, plot.errors.method, plot.errors.boot.method, plot.errors.type,
      plot.errors.boot.calibration, blocklen = plot.errors.boot.blocklen,
      block.automatic = density.block.automatic, alpha = plot.errors.alpha,
      random.seed = if (missing(random.seed)) 42L else random.seed,
      compact.sd.explicit = compact.sd.explicit)
    if ((isTRUE(bias.state[["nn.density", exact = TRUE]]) || isTRUE(bias.state[["block.point",exact=TRUE]])) &&
        !identical(as.character(plot.errors.boot.nonfixed)[1L], "exact"))
      stop("nearest-pairs density requires exact resampled radii", call. = FALSE)
    new.bias <- !is.null(bias.state)
    # Presentation only: percentile endpoints are not a maximum-root band.
    annotation.construction <- if (.ordinary.sd) "ordinary-bootstrap-sd" else if (new.bias) {
      if (identical(bias.state[["plot.construction"]], "corrected-donor")) plot.errors.boot.calibration
      else if (.np_udens_bb_active(bias.state)) "smoothed-beta-binomial"
      else if (.np_udens_q6_active(bias.state) || .np_udens_q6_asymmetric_active(bias.state) ||
          .np_udens_q6_q2_active(bias.state)) "smoothed-q6"
      else if (identical(bias.state[["normal.pmzsd", exact = TRUE]], TRUE)) NULL
      else if (.np_udens_compact_active(bias.state) || .np_udens_beta_active(bias.state) || .np_udens_fgd_active(bias.state)) "guide-region"
      else if (identical(bias.state[["plot.calibration", exact = TRUE]],
                    "smoothed-percentile")) "smoothed-percentile" else "positive-covariance"
    } else NULL
    joint.eligible <- joint.eligible && !new.bias
    if (new.bias && isTRUE(plot.bxp))
      stop("positive-covariance density bounds require factor.boxplot=FALSE", call. = FALSE)
    first.render <- .np_plot_first_render_state()
    on.exit(.np_plot_activity_end(first.render$activity), add = TRUE)
    surface.supported <- isTRUE((bws$ncon + bws$nord == 2) &&
                                (bws$nuno == 0) &&
                                !any(xor(bws$xdati$iord, bws$xdati$inumord)))
    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "plot.bandwidth()",
      perspective = perspective,
      supported.route = surface.supported,
      view = as.character(view)[1L],
      plot.errors.method = plot.errors.method,
      plot.behavior = plot.behavior,
      allow.plot.errors = TRUE
    )
    plot.rug <- .np_plot_validate_rug_request(
      plot.rug = plot.rug,
      route = "plot.bandwidth()",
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

    if (surface.supported && perspective &&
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

      ##x.eval = as.data.frame(matrix(data = NA, ncol = 2, nrow = x1.neval*x2.neval))
      ##x.eval[,1] = rep(x1.eval, times = x2.neval)
      ##x.eval[,2] = rep(x2.eval, each = x1.neval)

      if (is.ordered(xdat[,1]))
        x1.eval <- (bws$xdati$all.dlev[[1]])[as.integer(x1.eval)]

      if (is.ordered(xdat[,2]))
        x2.eval <- (bws$xdati$all.dlev[[2]])[as.integer(x2.eval)]

      tobj <- .np_plot_unconditional_eval(
        xdat = xdat,
        exdat = x.eval,
        bws = bws,
        cdf = FALSE,
        interval.owns.se = isTRUE(bias.state[["nn.density", exact = TRUE]]),
        need.asymptotic = identical(plot.errors.method, "asymptotic") && is.null(compact.state) && is.null(beta.state) && is.null(fgd.state) && !.np_udens_m4_active(bias.state) && !.np_udens_uniform_normal_active(bias.state)
      )

      plot.se <- tobj$derr
      if (!new.bias && identical(plot.errors.method, "asymptotic"))
        plot.se <- .np_plot_density_marginal_se(bws, x.eval, tobj$dens, plot.se)

      terr = matrix(data = plot.se, nrow = nrow(x.eval), ncol = 3)
      terr[,3] = NA
      
      lerr.all <- NULL
      herr.all <- NULL

      if (new.bias || plot.errors.method == "bootstrap"){
        terr.obj <- if (new.bias) .np_udens_plot_errors(bias.state, x.eval,
          plot.errors.alpha, if (identical(plot.errors.method, "asymptotic"))
            gaussian.draws else plot.errors.boot.num, plot.errors.type, design = list(vary = seq_len(ncol(xdat)), xtrim = xtrim, xq = xq)) else compute.bootstrap.errors(xdat = xdat, .ordinary.sd = .ordinary.sd,
          exdat = x.eval,
          cdf = FALSE,
          slice.index = 0,
          plot.errors.boot.method = plot.errors.boot.method,
          plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
          plot.errors.boot.num = plot.errors.boot.num,
          plot.errors.center = plot.errors.center,
          plot.errors.type = plot.errors.type,
          plot.errors.alpha = plot.errors.alpha,
          bws = bws)
        if (isTRUE(bias.state[["near.pool", exact=TRUE]]))
          tobj$dens <- terr.obj$inference$original.center
        terr <- terr.obj[["boot.err"]]
        terr.all <- terr.obj[["boot.all.err"]]

        pc = (.np_plot_center_is_bias_corrected(plot.errors.center))
        center.val <- if (pc) terr[,3] else tobj$dens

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
          se = plot.se,
          alpha = plot.errors.alpha,
          band.type = plot.errors.type,
          m = nrow(x.eval)
        )
        if (joint.eligible)
          terr.obj <- .np_plot_density_interval(terr.obj,
            bws, xdat, x.eval, plot.se, tobj$dens, cdf = FALSE,
            alpha = plot.errors.alpha, band.type = plot.errors.type,
            gaussian.draws = gaussian.draws)
        terr[,1:2] <- terr.obj$err
        terr.all <- terr.obj$all.err
        center.val <- tobj$dens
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

      tdens = matrix(data = tobj$dens,
        nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

      if(is.null(zlim)) {
          zlim =
              if (plot.errors){
                  if (plot.errors.type == "all" && !is.null(lerr.all))
                  .np_plot_all_surface_range(tobj$dens, lerr, herr,
                                             lerr.all, herr.all)
                  else if (joint.eligible && identical(plot.errors.type, "simultaneous"))
                      .np_plot_joint_panel_range(tobj$dens, terr)
                  else if (identical(plot.errors.method, "asymptotic"))
                      .np_plot_panel_error_range(tobj$dens, terr,
                        plot.errors.type = plot.errors.type,
                        plotOnEstimate = !.np_plot_center_is_bias_corrected(plot.errors.center))
                  else
                      .np_plot_finite_range(c(tobj$dens, lerr, herr))
              } else
                  c(min(tobj$dens),max(tobj$dens))
      }

      if (plot.behavior != "plot"){
        d1 <- npdensity(bws = bws, eval = x.eval, dens = tobj$dens,
                        derr = if (new.bias && (isTRUE(bias.state[["nn.density", exact = TRUE]]) || .np_udens_bb_active(bias.state) || .np_udens_q6_q2_active(bias.state) || .np_udens_compact_active(bias.state) || .np_udens_fgd_active(bias.state) || .np_udens_beta_active(bias.state) || .np_udens_d8_active(bias.state) || identical(bias.state[["plot.construction"]], "corrected-donor") || bias.state$plot.control.version %in% c(2L, 3L)))
                          cbind(-terr[,1L], terr[,2L]) else terr[,1:2],
                        ntrain = nrow(xdat), se = plot.errors)
        if (joint.eligible)
          d1 <- .np_plot_density_band_fields(d1, terr.obj)
        if (new.bias || .ordinary.sd) d1$inference <- terr.obj$inference
        if (identical(plot.errors.method, "asymptotic"))
          d1[[".plot_std_error"]] <- plot.se
        if (plot.errors && identical(plot.errors.type, "all"))
          d1[[".plot_band_widths"]] <- terr.all
        d1[[".plot_rows"]] <- list(estimate = tobj$dens,
          corrected = terr[, 3L], widths = terr[, 1:2, drop = FALSE])
        d1$bias = NA
        d1$bias.corrected = NA

        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          d1 <- .np_plot_add_bias_fields(d1, tobj$dens, terr[,3])
        
        if (plot.behavior == "data")
          return(publish.plot(list(d1 = d1)))
      }

      xlab.val <- scalar_default(xlab, gen.label(names(xdat)[1], "X1"))
      ylab.val <- scalar_default(ylab, gen.label(names(xdat)[2], "X2"))
      zlab.val <- scalar_default(zlab, "Joint Density")

      if (identical(renderer, "rgl")) {
        rgl.view <- .np_plot_rgl_view_angles(theta = theta, phi = phi)
        main.val <- if (!is.null(main)) main else NULL
        .np_plot_first_render_begin(first.render)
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
                x2 = xdat[,2],
                zlim = zlim
              )
            }
            if (plot.errors) {
              .np_plot_error_surfaces_rgl(
                construction = annotation.construction,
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
        .np_plot_first_render_end(first.render)
        return(.np_plot_rgl_finalize(
          rgl.out = rgl.out,
          plot.behavior = plot.behavior,
          plot.data = publish.plot(list(d1 = d1))
        ))
      }
      
      # rows = constant x2
      # cols = constant x1

      rotate.defaults <- .np_plot_rotate_defaults()
      dtheta = rotate.defaults$dtheta
      persp.col = grDevices::adjustcolor(
        .np_plot_persp_surface_colors(z = tdens, col = col),
        alpha.f = .np_plot_surface_alpha("base")
      )
      frame.theta <- (0:((360 %/% dtheta - 1L) * rotate)) * dtheta + theta
      rotation.progress <- .np_plot_rotation_progress_begin(length(frame.theta))
      on.exit(.np_plot_rotation_progress_end(rotation.progress), add = TRUE)
      
      for (frame.idx in seq_along(frame.theta)){
          i <- frame.theta[[frame.idx]]
          .np_plot_first_render_begin(first.render)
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
          .np_plot_first_render_end(first.render)
          if (plot.rug) {
            .np_plot_draw_floor_rug_persp(
              x1 = xdat[,1],
              x2 = xdat[,2],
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
                construction = annotation.construction,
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
                construction = annotation.construction,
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
        return(publish.plot(list(d1 = d1)))

    } else {

      plot.layout <- .np_plot_layout_begin(
        plot.behavior = plot.behavior,
        plot.par.mfrow = plot.par.mfrow,
        mfrow = n2mfrow(bws$ndim)
      )
      .np_plot_progress_plan(bws$ndim)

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
      ordered.shade <- FALSE

      temp.err = matrix(data = NA, nrow = maxneval, ncol = 3)
      temp.dens = replicate(maxneval, NA)
      ## plotting controls
      plot.bootstrap <- plot.errors.method == "bootstrap"
      plotOnEstimate <- (plot.errors.center == "estimate")
      ribbon.diagnostic <- logical(bws$ndim)

      q6.q2.slices <- NULL
      if (new.bias && .np_udens_q6_q2_active(bias.state)) {
        grids <- lapply(seq_len(bws$ndim), function(j) {
          limits <- trim.quantiles(xdat[,j], xtrim[j])
          subcol(exdat, seq(limits[1L], limits[2L], length.out = neval), j)[
            seq_len(neval), , drop = FALSE]
        })
        q6.q2.slices <- .np_udens_plot_errors(bias.state, do.call(rbind, grids),
          plot.errors.alpha, plot.errors.boot.num, plot.errors.type)
      }
      beta.slices <- NULL
      if (new.bias && (.np_udens_compact_active(bias.state) || .np_udens_beta_active(bias.state) || .np_udens_fgd_active(bias.state))) {
        grids <- lapply(seq_len(bws$ndim), function(j) {
          limits <- trim.quantiles(xdat[,j], xtrim[j])
          subcol(exdat, seq(limits[1L], limits[2L], length.out = neval), j)[
            seq_len(neval), , drop = FALSE]
        })
        beta.slices <- .np_udens_plot_errors(bias.state, do.call(rbind, grids),
          plot.errors.alpha, if (identical(plot.errors.method, "asymptotic"))
            gaussian.draws else plot.errors.boot.num, plot.errors.type)
      }
      d8.slices <- NULL
      if (new.bias && .np_udens_d8_active(bias.state)) {
        grids <- lapply(seq_len(bws$ndim), function(j) {
          limits <- trim.quantiles(xdat[,j], xtrim[j])
          subcol(exdat, seq(limits[1L], limits[2L], length.out = neval), j)[
            seq_len(neval), , drop = FALSE]
        })
        d8.slices <- .np_udens_plot_errors(bias.state, do.call(rbind, grids),
          plot.errors.alpha, gaussian.draws, plot.errors.type)
      }

      ## density / distribution expressions
      for (i in seq_len(bws$ndim)){
        temp.err[,] = NA
        temp.dens[] =  NA
        temp.boot = list()
        temp.all.err <- NULL

        xi.factor = is.factor(xdat[,i])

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

        eval.slice <- subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE]
        tobj <- .np_plot_unconditional_eval(
          xdat = xdat,
          exdat = eval.slice,
          bws = bws,
          cdf = FALSE,
          interval.owns.se = isTRUE(bias.state[["nn.density", exact = TRUE]]),
          need.asymptotic = identical(plot.errors.method, "asymptotic") && is.null(compact.state) && is.null(beta.state) && is.null(fgd.state) && !.np_udens_m4_active(bias.state) && !.np_udens_uniform_normal_active(bias.state)
        )
        plot.se <- tobj$derr
        if (!new.bias && identical(plot.errors.method, "asymptotic"))
          plot.se <- .np_plot_density_marginal_se(bws, eval.slice, tobj$dens, plot.se)
        temp.dens[seq_len(xi.neval)] <- tobj$dens

        if (plot.errors){
          if (new.bias) {
            temp.boot.raw <- if (!is.null(q6.q2.slices)) .np_udens_q6_q2_subset(q6.q2.slices,
              seq.int((i-1L)*neval+1L, i*neval)) else if (!is.null(beta.slices)) .np_udens_beta_plot_subset(beta.slices,
              seq.int((i-1L)*neval+1L, i*neval)) else if (!is.null(d8.slices)) .np_udens_d8_plot_subset(d8.slices,
              seq.int((i-1L)*neval+1L, i*neval)) else .np_udens_plot_errors(bias.state, eval.slice,
              plot.errors.alpha, if (identical(plot.errors.method, "asymptotic"))
                gaussian.draws else plot.errors.boot.num, plot.errors.type, design = list(vary = i, xtrim = xtrim, xq = xq))
            cal <- .np_plot_calibration_record(temp.boot.raw[["inference"]])
            if (bws$ndim == 1L && is.ordered(xdat[,i]) && !isTRUE(plot.bxp))
              ordered.shade <- .np_plot_ordered_owner("npudens", temp.boot.raw[["inference"]][["settings"]][["construction"]])
            ribbon.diagnostic[i] <- isTRUE(cal$diagnostic.only) || identical(cal$attainable, FALSE)
            if (isTRUE(bias.state[["near.pool", exact=TRUE]])) {
              tobj$dens <- temp.boot.raw$inference$original.center
              temp.dens[seq_len(xi.neval)] <- tobj$dens
            }
            temp.err[seq_len(xi.neval),] <- temp.boot.raw$boot.err
            temp.all.err <- temp.boot.raw$boot.all.err
            temp.boot <- temp.boot.raw$bxp
          } else if (plot.errors.method == "asymptotic") {
            asym.obj <- .np_plot_asymptotic_error_from_se(
              se = plot.se,
              alpha = plot.errors.alpha,
              band.type = plot.errors.type,
              m = xi.neval
            )
            if (joint.eligible)
              asym.obj <- .np_plot_density_interval(asym.obj,
                bws, xdat, eval.slice, plot.se, tobj$dens, cdf = FALSE,
                alpha = plot.errors.alpha, band.type = plot.errors.type,
                gaussian.draws = gaussian.draws)
            temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
            temp.all.err <- asym.obj$all.err
          } else if (plot.errors.method == "bootstrap"){
            temp.boot.raw <- if (new.bias) .np_udens_plot_errors(bias.state, eval.slice,
              plot.errors.alpha, if (identical(plot.errors.method, "asymptotic"))
            gaussian.draws else plot.errors.boot.num, plot.errors.type, design = list(vary = i, xtrim = xtrim, xq = xq)) else compute.bootstrap.errors(
                      xdat = xdat, .ordinary.sd = .ordinary.sd,
                      exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                      cdf = FALSE,
                      slice.index = i,
                      plot.errors.boot.method = plot.errors.boot.method,
                      plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                      plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                      plot.errors.boot.num = plot.errors.boot.num,
                      plot.errors.center = plot.errors.center,
                      plot.errors.type = plot.errors.type,
                      plot.errors.alpha = plot.errors.alpha,
                      bws = bws)
            temp.err[seq_len(xi.neval),] = temp.boot.raw[["boot.err"]]
            temp.all.err <- temp.boot.raw[["boot.all.err"]]
            temp.boot <- temp.boot.raw[["bxp"]]
            if (!plot.bxp.out){
              temp.boot$out <- numeric()
              temp.boot$group <- integer()
            }
          }
        }
        
        if (common.scale){
          allei[,i] = ei
          data.eval[,i] = temp.dens
          if (plot.errors){
            all.bxp[i] = NA
            all.bxp[[i]] = temp.boot

            data.err[,c(3*i-2,3*i-1,3*i)] = temp.err
            data.err.all[[i]] = temp.all.err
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
          if (plot.errors)
            plot.args$ylim <- .np_plot_panel_error_range(
              estimate = temp.dens,
              err = temp.err,
              all.err = temp.all.err,
              plotOnEstimate = plotOnEstimate,
              plot.errors.type = plot.errors.type)
          plot.args$xlab <- scalar_default(xlab, gen.label(bws$xnames[i], paste("X", i, sep = "")))
          plot.args$ylab <- scalar_default(ylab, "Density")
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
          if (plot.errors && (ordered.shade || (!xi.factor && identical(plot.errors.style, "band"))) &&
              !ribbon.diagnostic[i] && !identical(bias.control[["construction"]], "legacy") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, annotation.construction)) {
            ribbon.err <- temp.err
            plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
              .np_plot_error_center(plot.args$y, ribbon.err, FALSE), ribbon.err, temp.all.err, plot.errors.type, discrete = ordered.shade)
          }
          .np_plot_first_render_begin(first.render)
          do.call(plot.fun, .np_plot_literal_labels(plot.args))
          .np_plot_first_render_end(first.render)
          if (plot.rug && !xi.factor)
            .np_plot_draw_rug_1d(xdat[,i])

          ## error plotting evaluation
          if (plot.errors && !(xi.factor && plot.bootstrap && plot.bxp)){
            panel.annotation <- .np_plot_variability_annotation_spec(
                construction = annotation.construction,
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
                construction = annotation.construction,
                ex = as.numeric(ei),
                center = .np_plot_error_center(temp.dens, temp.err, plotOnEstimate),
                all.err = temp.all.err,
                plot.errors.method = plot.errors.method,
                xi.factor = xi.factor,
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = .np_plot_lty("interval"),
                add.legend = TRUE,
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
                lty = scalar_default(lty, if (xi.factor) 1 else 2),
                annotation = panel.annotation
              )
              do.call(.np_plot_draw_errors_with_gaps, draw.args)
            }
          }
        }

        if (plot.behavior != "plot") {
          plot.out[i] = NA
          plot.out[[i]] <- npdensity(
            bws = bws,
            eval = eval.slice,
            dens = na.omit(temp.dens),
            derr = if (identical(plot.errors.method, "asymptotic"))
              cbind(-temp.err[,1], temp.err[,2])[!is.na(temp.dens), , drop = FALSE]
              else .np_plot_joint_interval_rows(
                cbind(-temp.err[,1], temp.err[,2]), temp.dens,
                joint.eligible, plot.errors.type),
            ntrain = bws$nobs, se = plot.errors
          )
          if (new.bias || .ordinary.sd) plot.out[[i]]$inference <- temp.boot.raw$inference
          plot.out[[i]]$bias = NA
          plot.out[[i]]$bias.corrected = NA
          if (.np_plot_center_is_bias_corrected(plot.errors.center))
            plot.out[[i]] <- .np_plot_add_bias_fields(
              plot.out[[i]],
              temp.dens,
              temp.err[,3]
            )
          plot.out[[i]]$bxp = temp.boot
          plot.out[[i]][[".plot_rows"]] <- list(estimate = temp.dens[seq_len(xi.neval)],
            corrected = temp.err[seq_len(xi.neval), 3L],
            widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
          if (identical(plot.errors.method, "asymptotic"))
            plot.out[[i]][[".plot_std_error"]] <- plot.se
          if (identical(plot.errors.type, "all"))
            plot.out[[i]][[".plot_band_widths"]] <- temp.all.err
          if (joint.eligible)
            plot.out[[i]] <- .np_plot_density_band_fields(plot.out[[i]], asym.obj)
        }
      }
      
      if (common.scale){
        y.min <- Inf
        y.max <- -Inf
        for (k in seq_len(bws$ndim)) {
          range.k <- if (plot.errors) {
            err.block <- data.err[, seq(3*k - 2L, length.out = 3L), drop = FALSE]
            .np_plot_panel_error_range(
              estimate = data.eval[,k],
              err = err.block,
              all.err = data.err.all[[k]],
              plotOnEstimate = plotOnEstimate,
              plot.errors.type = plot.errors.type)
          } else {
            range(data.eval[,k], finite = TRUE)
          }
          y.min <- min(y.min, range.k[1], na.rm = TRUE)
          y.max <- max(y.max, range.k[2], na.rm = TRUE)
        }

        if (plot.behavior != "plot" && is.finite(y.min) && is.finite(y.max))
          saved.common.ylim <- c(y.min, y.max)
        if(!is.null(ylim)){
          y.min = ylim[1]
          y.max = ylim[2]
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
            plot.args$y <- data.eval[,i]
          plot.args$ylim <- c(y.min, y.max)
          plot.args$xlab <- scalar_default(xlab, gen.label(bws$xnames[i], paste("X", i, sep = "")))
          plot.args$ylab <- scalar_default(ylab, "Density")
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
          if (plot.errors && (ordered.shade || (!xi.factor && identical(plot.errors.style, "band"))) &&
              !ribbon.diagnostic[i] && !identical(bias.control[["construction"]], "legacy") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, annotation.construction)) {
            ribbon.err <- data.err[, seq(3*i - 2L, length.out = 3L), drop = FALSE]
            plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
              .np_plot_error_center(plot.args$y, ribbon.err, FALSE), ribbon.err, data.err.all[[i]], plot.errors.type, discrete = ordered.shade)
          }
          .np_plot_first_render_begin(first.render)
          do.call(plot.fun, .np_plot_literal_labels(plot.args))
          .np_plot_first_render_end(first.render)
          if (plot.rug && !xi.factor)
            .np_plot_draw_rug_1d(xdat[,i])

          ## error plotting evaluation
          if (plot.errors && !(xi.factor && plot.bootstrap && plot.bxp)){
            err.block <- data.err[, seq(3*i - 2L, length.out = 3L), drop = FALSE]
            panel.annotation <- .np_plot_variability_annotation_spec(
                construction = annotation.construction,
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
                construction = annotation.construction,
                ex = as.numeric(allei[,i]),
                center = .np_plot_error_center(data.eval[,i], err.block, plotOnEstimate),
                all.err = data.err.all[[i]],
                plot.errors.method = plot.errors.method,
                xi.factor = xi.factor,
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = .np_plot_lty("interval"),
                add.legend = TRUE,
                legend = plot.legend,
                annotation = panel.annotation)
              .np_plot_draw_bias_center_1d(
                x = allei[,i],
                center = .np_plot_error_center(data.eval[,i], err.block, plotOnEstimate),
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
                x = allei[,i],
                center = .np_plot_error_center(data.eval[,i], err.block, plotOnEstimate),
                xi.factor = xi.factor,
                plotOnEstimate = plotOnEstimate,
                legend = plot.legend,
                estimate.col = plot.args$col,
                estimate.lty = plot.args$lty,
                estimate.lwd = plot.args$lwd)
              draw.vec <- .np_plot_error_vectors_with_gaps(allei[,i], data.eval[,i], err.block, plotOnEstimate)
              draw.args <- list(
                ex = draw.vec$x,
                ely = draw.vec$lower,
                ehy = draw.vec$upper,
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = scalar_default(lty, if (xi.factor) 1 else 2),
                annotation = panel.annotation
              )
              do.call(.np_plot_draw_errors_with_gaps, draw.args)
            }
          }
        }
      }

      if (plot.behavior != "data" && plot.par.mfrow)
        par(mfrow=c(1,1),cex=par()$cex)

      if (plot.behavior != "plot"){
        names(plot.out) = paste("d",seq_len(bws$ndim),sep="")
        return(publish.plot(plot.out))
      }
    }
  }
