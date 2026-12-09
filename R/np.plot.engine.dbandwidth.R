.np_plot_dbandwidth_engine <-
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
      axes = list(X = bws$xnames), value_label = "Distribution",
      surface_label = "Joint Distribution",
      caption = if ((!sub.supplied || identical(caption.method, "cdf-score-protected")) && plot.errors.method != "none")
        if (sub.supplied)
          list(band = plot.errors.type, construction = caption.method, suppressed = TRUE)
        else list(band = plot.errors.type, construction = caption.method),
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
        xdat <- .np_eval_bws_call_arg(bws, "dat")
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
    joint.eligible <- joint.request
    block.automatic <- is.null(plot.errors.boot.blocklen)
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
      allow_asymptotic_bias = TRUE,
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
    bias.state <- .np_udist_plot_prepare(bias.control, bws, xdat,
      plot.errors.center, plot.errors.method, plot.errors.boot.method, plot.errors.type,
      plot.errors.boot.blocklen, block.automatic, plot.errors.boot.calibration)
    # The corrected joint process protects Bonferroni limits with
    # the simulated simultaneous width even on a standalone request.
    simulated.bonferroni <- identical(plot.errors.method, "asymptotic") &&
      identical(plot.errors.type, "bonferroni") &&
      identical(bias.state[["plot.construction"]], "joint-process")
    if (joint.request || simulated.bonferroni)
      gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
    else if (!missing(gaussian.draws))
      stop("gaussian.draws requires asymptotic simultaneous or all bands, or corrected joint-process Bonferroni bounds", call. = FALSE)
    if (isTRUE(bias.state[["nn.percentile", exact = TRUE]]) &&
        !identical(as.character(plot.errors.boot.nonfixed)[1L], "exact"))
      stop("nearest-neighbour CDF percentiles require exact resampled radii", call. = FALSE)
    new.bias <- !is.null(bias.state)
    caption.method <- if (isTRUE(plot.errors.boot.calibration %in% c("smoothed-percentile","donor-sd","donor-percentile")))
      plot.errors.boot.calibration
    if (.ordinary.sd) caption.method <- "ordinary-bootstrap-sd"
    # Normal-SE uses only the reported scale, even if an envelope was computed.
    score.caption <- function(payload)
      new.bias && !identical(plot.errors.type, "pmzsd") &&
        .np_plot_cdf_has_score(payload[["inference"]][["settings"]])
    joint.eligible <- joint.eligible && !new.bias
    if (new.bias && isTRUE(plot.bxp))
      stop("new distribution bounds require factor.boxplot=FALSE", call. = FALSE)
    first.render <- .np_plot_first_render_state()
    on.exit(.np_plot_activity_end(first.render$activity), add = TRUE)
    surface.supported <- isTRUE((bws$ncon + bws$nord == 2) &&
                                (bws$nuno == 0) &&
                                !any(xor(bws$xdati$iord, bws$xdati$inumord)))
    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "plot.dbandwidth()",
      perspective = perspective,
      supported.route = surface.supported,
      view = as.character(view)[1L],
      plot.errors.method = plot.errors.method,
      plot.behavior = plot.behavior,
      allow.plot.errors = TRUE
    )
    plot.rug <- .np_plot_validate_rug_request(
      plot.rug = plot.rug,
      route = "plot.dbandwidth()",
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
      if (isTRUE(bias.state[["gaussian.joint.nn",exact=TRUE]])) {
        bias.state$extrema.surface <- is.numeric(xtrim) && all(xtrim==0)
        bias.state$extrema.pointwise <- (is.numeric(xtrim) && all(xtrim %in% c(0, 1))) ||
          (is.list(xtrim) && all(vapply(xtrim, function(p) identical(as.numeric(p), c(0, 1)), logical(1))))
      }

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
        cdf = TRUE,
        interval.owns.se = isTRUE(bias.state[["nn.percentile", exact = TRUE]]),
        need.asymptotic = identical(plot.errors.method, "asymptotic")
      )

      tdens = matrix(data = tobj$dist,
        nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

      terr = matrix(data = tobj$derr, nrow = nrow(x.eval), ncol = 3)
      terr[,3] = NA
      
      lerr.all <- NULL
      herr.all <- NULL

      if (new.bias || plot.errors.method == "bootstrap"){
        terr.obj <- if (new.bias) .np_udist_plot_errors(bias.state, x.eval,
          plot.errors.alpha, if (plot.errors.method == "asymptotic") gaussian.draws else plot.errors.boot.num,
          plot.errors.type) else compute.bootstrap.errors(xdat = xdat, .ordinary.sd = .ordinary.sd,
          exdat = x.eval,
          slice.index = 0,
          target.dist = tobj$dist,
          plot.errors.boot.method = plot.errors.boot.method,
          plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
          plot.errors.boot.num = plot.errors.boot.num,
          plot.errors.center = plot.errors.center,
          plot.errors.type = plot.errors.type,
          plot.errors.alpha = plot.errors.alpha,
          bws = bws)
        if (score.caption(terr.obj)) caption.method <- "cdf-score-protected"
        terr <- if (new.bias) terr.obj$err else terr.obj[["boot.err"]]
        terr.all <- if (new.bias) terr.obj$all.err else terr.obj[["boot.all.err"]]

        pc = (.np_plot_center_is_bias_corrected(plot.errors.center))
        center.val <- if (pc) terr[,3] else tobj$dist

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
          se = tobj$derr,
          alpha = plot.errors.alpha,
          band.type = plot.errors.type,
          m = nrow(x.eval)
        )
        if (joint.eligible)
          terr.obj <- .np_plot_density_interval(terr.obj,
            bws, xdat, x.eval, tobj$derr, tobj$dist, cdf = TRUE,
            alpha = plot.errors.alpha, band.type = plot.errors.type,
            gaussian.draws = gaussian.draws)
        terr[,1:2] <- terr.obj$err
        terr.all <- terr.obj$all.err
        center.val <- tobj$dist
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
                  .np_plot_all_surface_range(tobj$dist, lerr, herr,
                                             lerr.all, herr.all)
                  else if (joint.eligible && identical(plot.errors.type, "simultaneous"))
                      .np_plot_joint_panel_range(tobj$dist, terr)
                  else
                      .np_plot_finite_range(c(tobj$dist, lerr, herr))
              } else
                  c(min(tobj$dist),max(tobj$dist))
      }

      if (plot.behavior != "plot"){
        d1 <- npdistribution(bws = bws, eval = x.eval,
                             dist = tobj$dist,
                             derr = if (new.bias) cbind(-terr[,1], terr[,2]) else terr[,1:2],
                             ntrain = nrow(xdat), se = plot.errors)
        if (joint.eligible)
          d1 <- .np_plot_density_band_fields(d1, terr.obj)
        if (new.bias || .ordinary.sd) d1$inference <- terr.obj$inference
        if (identical(plot.errors.method, "asymptotic"))
          d1[[".plot_std_error"]] <- tobj$derr
        if (plot.errors && identical(plot.errors.type, "all"))
          d1[[".plot_band_widths"]] <- terr.all
        d1[[".plot_rows"]] <- list(estimate = tobj$dist,
          corrected = terr[, 3L], widths = terr[, 1:2, drop = FALSE])
        d1$bias = NA
        d1$bias.corrected = NA

        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          d1 <- .np_plot_add_bias_fields(d1, tobj$dist, terr[,3])
        
        if (plot.behavior == "data")
          return(publish.plot(list(d1 = d1)))
      }

      xlab.val <- scalar_default(xlab, gen.label(names(xdat)[1], "X1"))
      ylab.val <- scalar_default(ylab, gen.label(names(xdat)[2], "X2"))
      zlab.val <- scalar_default(zlab, "Joint Distribution")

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
                construction = caption.method,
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
                construction = caption.method,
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

      ## plotting expressions
      
      plot.bootstrap = plot.errors.method == "bootstrap"

      plotOnEstimate = (plot.errors.center == "estimate")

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
          cdf = TRUE,
          interval.owns.se = isTRUE(bias.state[["nn.percentile", exact = TRUE]]),
          need.asymptotic = identical(plot.errors.method, "asymptotic")
        )
        temp.dens[seq_len(xi.neval)] <- tobj$dist

        if (plot.errors){
          if (new.bias) {
            temp.payload <- .np_udist_plot_errors(bias.state, eval.slice,
              plot.errors.alpha, if (plot.errors.method == "asymptotic") gaussian.draws else plot.errors.boot.num,
              plot.errors.type)
            if (score.caption(temp.payload)) caption.method <- "cdf-score-protected"
            if (bws$ndim == 1L && is.ordered(xdat[,i]) && !isTRUE(plot.bxp))
              ordered.shade <- .np_plot_ordered_owner("npudist", temp.payload[["inference"]][["settings"]][["construction"]])
            temp.err[seq_len(xi.neval),] <- temp.payload$err
            temp.all.err <- temp.payload$all.err
          } else if (plot.errors.method == "asymptotic") {
            asym.obj <- .np_plot_asymptotic_error_from_se(
              se = tobj$derr,
              alpha = plot.errors.alpha,
              band.type = plot.errors.type,
              m = xi.neval
            )
            if (joint.eligible)
              asym.obj <- .np_plot_density_interval(asym.obj,
                bws, xdat, eval.slice, tobj$derr, tobj$dist, cdf = TRUE,
                alpha = plot.errors.alpha, band.type = plot.errors.type,
                gaussian.draws = gaussian.draws)
            temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
            temp.all.err <- asym.obj$all.err
          } else if (plot.errors.method == "bootstrap"){
            temp.boot.raw <- compute.bootstrap.errors(
                      xdat = xdat, .ordinary.sd = .ordinary.sd,
                      exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                      slice.index = i,
                      target.dist = tobj$dist,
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
            plot.args$ylim <- .np_plot_panel_error_range(temp.dens, temp.err, temp.all.err,
                plot.errors.type, plotOnEstimate)
          plot.args$ylim <- .np_plot_resolve_requested_ylim(plot.args$ylim, ylim)
          plot.args$xlab <- scalar_default(xlab, gen.label(bws$xnames[i], paste("X", i, sep = "")))
          plot.args$ylab <- scalar_default(ylab, "Distribution")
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
              !identical(bias.control[["construction"]], "legacy") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, caption.method)) {
            ribbon.err <- temp.err
            plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
              temp.err[, 3L], ribbon.err, temp.all.err, plot.errors.type, discrete = ordered.shade)
          }
          .np_plot_first_render_begin(first.render)
          do.call(plot.fun, .np_plot_literal_labels(plot.args))
          .np_plot_first_render_end(first.render)
          if (plot.rug && !xi.factor)
            .np_plot_draw_rug_1d(xdat[,i])

          ## error plotting evaluation
          if (plot.errors && !(xi.factor && plot.bootstrap && plot.bxp)){
            panel.annotation <- .np_plot_variability_annotation_spec(
                construction = caption.method,
              plot.errors.method = plot.errors.method,
              plot.errors.type = plot.errors.type,
              plot.errors.alpha = plot.errors.alpha,
              plot.errors.center = plot.errors.center,
              sub.supplied = sub.supplied,
              plot.args = plot.args,
              context = engine.ctx$annotation,
              continuous = !xi.factor
            )
            if (!xi.factor && !plotOnEstimate)
              lines(na.omit(ei), na.omit(temp.err[,3]), lty = .np_plot_lty("center"))

            if (plot.errors.type == "all") {
              .np_plot_draw_all_errors_with_gaps(
                ribbon = .np_plot_ribbon_fill(plot.args),
                construction = caption.method,
                ex = as.numeric(ei),
                center = as.numeric(if (plotOnEstimate) temp.dens else temp.err[,3]),
                all.err = temp.all.err,
                plot.errors.method = plot.errors.method,
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = .np_plot_lty("interval"),
                add.legend = TRUE,
                legend = plot.legend,
                annotation = panel.annotation)
            } else {
              draw.args <- list(
                ex = as.numeric(ei),
                ely = if (plotOnEstimate) temp.dens - temp.err[,1] else temp.err[,3] - temp.err[,1],
                ehy = if (plotOnEstimate) temp.dens + temp.err[,2] else temp.err[,3] + temp.err[,2],
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = if (xi.factor) 1 else 2,
                annotation = panel.annotation
              )
              do.call(.np_plot_draw_errors_with_gaps, draw.args)
            }
            if (bws$ndim == 1L && !xi.factor && !plotOnEstimate && plot.errors.type != "all")
              .np_plot_draw_bias_center_legend(
                ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                legend = plot.legend,
                estimate.col = plot.args$col,
                estimate.lty = plot.args$lty,
                estimate.lwd = plot.args$lwd
              ) else if (plot.errors.type == "simultaneous")
                .np_plot_single_band_key(plot.legend, .np_plot_ribbon_fill(plot.args))
          }
        }

        if (plot.behavior != "plot") {
          plot.out[i] = NA
          plot.out[[i]] <- npdistribution(
            bws = bws,
            eval = eval.slice,
            dist = na.omit(temp.dens),
            derr = .np_plot_joint_interval_rows(
              cbind(-temp.err[,1], temp.err[,2]), temp.dens,
              joint.eligible, plot.errors.type),
            ntrain = bws$nobs, se = plot.errors
          )
          if (new.bias) plot.out[[i]]$inference <- temp.payload$inference
          if (.ordinary.sd) plot.out[[i]]$inference <- temp.boot.raw$inference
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
            plot.out[[i]][[".plot_std_error"]] <- tobj$derr
          if (identical(plot.errors.type, "all"))
            plot.out[[i]][[".plot_band_widths"]] <- temp.all.err
          if (joint.eligible)
            plot.out[[i]] <- .np_plot_density_band_fields(plot.out[[i]], asym.obj)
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
          plot.args$ylab <- scalar_default(ylab, "Distribution")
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
              !identical(bias.control[["construction"]], "legacy") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, caption.method)) {
            ribbon.err <- data.err[, seq(3*i - 2L, length.out = 3L), drop = FALSE]
            plot.args <- .np_plot_width_ribbon(plot.args, if (ordered.shade) plot.args$f else plot.args$x,
              data.err[, 3*i], ribbon.err, data.err.all[[i]], plot.errors.type, discrete = ordered.shade)
          }
          .np_plot_first_render_begin(first.render)
          do.call(plot.fun, .np_plot_literal_labels(plot.args))
          .np_plot_first_render_end(first.render)
          if (plot.rug && !xi.factor)
            .np_plot_draw_rug_1d(xdat[,i])

          ## error plotting evaluation
          if (plot.errors && !(xi.factor && plot.bootstrap && plot.bxp)){
            panel.annotation <- .np_plot_variability_annotation_spec(
                construction = caption.method,
              plot.errors.method = plot.errors.method,
              plot.errors.type = plot.errors.type,
              plot.errors.alpha = plot.errors.alpha,
              plot.errors.center = plot.errors.center,
              sub.supplied = sub.supplied,
              plot.args = plot.args,
              context = engine.ctx$annotation,
              continuous = !xi.factor
            )
            if (!xi.factor && !plotOnEstimate)
              lines(na.omit(allei[,i]), na.omit(data.err[,3*i]), lty = .np_plot_lty("center"))

            if (plot.errors.type == "all") {
              .np_plot_draw_all_errors_with_gaps(
                ribbon = .np_plot_ribbon_fill(plot.args),
                construction = caption.method,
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
              do.call(.np_plot_draw_errors_with_gaps, draw.args)
            }
            if (bws$ndim == 1L && !xi.factor && !plotOnEstimate && plot.errors.type != "all")
              .np_plot_draw_bias_center_legend(
                ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                legend = plot.legend,
                estimate.col = plot.args$col,
                estimate.lty = plot.args$lty,
                estimate.lwd = plot.args$lwd
              ) else if (plot.errors.type == "simultaneous")
                .np_plot_single_band_key(plot.legend, .np_plot_ribbon_fill(plot.args))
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
