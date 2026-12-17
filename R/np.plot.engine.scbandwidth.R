.np_plot_scbandwidth_engine <-
  function(bws,
           xdat,
           ydat,
           zdat = NULL,
           data = NULL,
           xq = 0.5,
           zq = 0.5,
           xtrim = 0.0,
           ztrim = 0.0,
           neval = 50,
           common.scale = TRUE,
           perspective = TRUE,
           renderer = c("base", "rgl"),
           gradients = FALSE,
           coef = FALSE,
           coef.index = 1L,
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
           random.seed, gaussian.draws = 9999L, .np.structural.training = NULL, .ordinary.sd = FALSE){

    if (.np_data_formal_supplied(sys.call(), sys.function()))
      .np_plot_data_error()

    saved.plot.style <- list(xlab = xlab, ylab = ylab,
        main = main, sub = sub, xlim = xlim, ylim = ylim, col = col,
        lty = lty, lwd = lwd, type = type,
        theta = theta, phi = phi, zlab = zlab, zlim = zlim)
    saved.common.ylim <- NULL
    publish.plot <- function(value) .np_plot_data_publish_display(value,
      coordinates = if (is.null(zdat)) xdat else cbind(xdat, zdat), roles = c(rep("X", ncol(xdat)), rep("Z", if (is.null(zdat)) 0L else ncol(zdat))), response = ydat,
      overlay = isTRUE(plot.data.overlay) && !gradients && !coef, rug = plot.rug,
      resampling = if (plot.errors.method == "bootstrap")
        list(law = plot.errors.boot.method,
             block_length = if (plot.errors.boot.method %in% c("fixed", "geom")) plot.errors.boot.blocklen,
             wild_multiplier = if (plot.errors.boot.method == "wild") plot.errors.boot.wild),
      common_ylim = saved.common.ylim, surface_zlim = zlim, legend = plot.legend,
      axes = list(X = bws$xnames, Z = bws$znames), value_label = default.value.ylab,
      surface_label = response.axis.label,
      caption = if (!sub.supplied && plot.errors.method != "none")
        list(band = plot.errors.type, construction = interval.construction),
      style = utils::modifyList(plot.user.args, saved.plot.style),
      points_args = points.user.args, boxplot = plot.bxp,
      interval_style = list(style = plot.errors.style, bar = plot.errors.bar,
        bar_num = plot.errors.bar.num, boxplot_outliers = plot.bxp.out))

    interval.construction <- if (.ordinary.sd) "ordinary-bootstrap-sd"
    # Record the calculation that actually supplied this panel's errors.
    bootstrap.errors <- function(...) {
      ordinary <- FALSE
      result <- withCallingHandlers(compute.bootstrap.errors(...),
        np_ordinary_spread = function(cnd) ordinary <<- TRUE)
      if (ordinary) {
        interval.construction <<- "ordinary-spread"
        result$inference <- list(construction = "ordinary-spread")
      } else if (identical(result[["inference"]][["construction"]], "joint-wild-pilot"))
        interval.construction <<- "joint-wild-pilot"
      result
    }
    sub.supplied <- !missing(sub)
    coef.index <- .np_plot_match_coef_index(coef.index)
    common.scale <- .np_plot_match_flag(common.scale, "common.scale")

    engine.ctx <- .np_plot_engine_begin(plot.par.mfrow = plot.par.mfrow)
    plot.par.mfrow <- engine.ctx$plot.par.mfrow
    scalar_default <- .np_plot_scalar_default

    dots <- list(...)
    plot.legend <- if (!is.null(dots$legend)) dots$legend else TRUE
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

    gradients <- isTRUE(gradients)
    coef <- isTRUE(coef)
    if (coef && gradients)
      stop("coef=TRUE and gradients=TRUE cannot be combined for smooth coefficient plots.", call. = FALSE)
    if (coef)
      coef.index <- .np_plot_match_coef_index(coef.index, length(bws$xnames) + 1L)
    gradient.index <- coef.index
    response.axis.label <- .np_plot_resolve_axis_label(
      bws$ynames,
      "Conditional Mean"
    )
    default.value.ylab <- if (coef) {
      paste("Coefficient", coef.index)
    } else if (gradients) {
      .np_plot_gradient_axis_label(
        target = response.axis.label,
        predictor = bws$xnames[gradient.index],
        predictor.fallback = paste0("X", gradient.index)
      )
    } else {
      response.axis.label
    }
    extract_scoef_value <- function(obj) {
      if (gradients)
        return(.np_scoef_bootstrap_target(
          obj,
          target = "grad",
          gradient.index = gradient.index
        ))
      if (!coef)
        return(as.double(obj$mean))
      beta.plot <- obj$beta
      if (is.null(beta.plot))
        stop("coef=TRUE requires npscoef(..., betas=TRUE) output.")
      if (is.matrix(beta.plot))
        return(as.double(beta.plot[, coef.index]))
      as.double(beta.plot)
    }
    extract_scoef_se <- function(obj) {
      if (gradients) {
        gerr <- obj$gerr
        if (is.null(gerr) || !is.matrix(gerr) || ncol(gerr) < gradient.index)
          return(rep_len(NA_real_, length(extract_scoef_value(obj))))
        return(as.double(gerr[, gradient.index]))
      }
      as.double(obj$merr)
    }

    miss.xy = c(missing(xdat),missing(ydat))
    miss.z = missing(zdat) & is.null(bws$zdati)
    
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
      .np_plot_require_response(ydat, bws, "plot.scbandwidth")
      xdat <- tmf[, .np_formula_term_names(bws$chromoly[[2]]), drop = FALSE]
      if (!miss.z)
        zdat <- tmf[, .np_formula_term_names(bws$chromoly[[3]]), drop = FALSE]
    } else {
      if(all(miss.xy) && !is.null(bws$call)){
        xdat <- data.frame(.np_eval_bws_call_arg(bws, "xdat"))
        ydat <- .np_eval_bws_call_arg(bws, "ydat")
        if (!miss.z)
          zdat <- data.frame(.np_eval_bws_call_arg(bws, "zdat"))
      }
          
      .np_plot_require_response(ydat, bws, "plot.scbandwidth")

      ## catch and destroy NA's
      xdat = toFrame(xdat)
      if(!miss.z)
        zdat <- toFrame(zdat)

      keep.rows <- rep_len(TRUE, nrow(xdat))
      train.df <- data.frame(xdat, ydat)
      if (!miss.z)
        train.df <- data.frame(train.df, zdat)
      rows.omit <- attr(na.omit(train.df), "na.action")
      if (length(rows.omit) > 0L)
        keep.rows[as.integer(rows.omit)] <- FALSE
      
      if (!any(keep.rows))
        stop("Data has no rows without NAs")

      xdat <- .np_data_rows(xdat, keep.rows)

      if(!miss.z)
        zdat <- .np_data_rows(zdat, keep.rows)
      
      ydat <- .np_data_rows(ydat, keep.rows, frame = FALSE)
    }

    if (!is.null(.np.structural.training)) {
      .np.structural.training$x <- xdat
      .np.structural.training$z <- if (miss.z) xdat else zdat
      .np.structural.training$y <- ydat
    }

    xq = double(ncol(xdat))+xq
    xtrim = .np_plot_recycle_xtrim(xtrim, ncol(xdat))

    if (!miss.z){
      zq = double(ncol(zdat))+zq
      ztrim = double(ncol(zdat))+ztrim
    }
    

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
    joint.eligible <- FALSE
    joint.residual <- NULL
    joint.calibration <- NULL
    if (joint.request) {
      if (isTRUE(.npRmpi_autodispatch_called_from_bcast()))
        stop("asymptotic joint bands require coordinator context in an active session or attach pool; they cannot run inside mpi.bcast.cmd(...)",
             call. = FALSE)
      gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
      joint.eligible <- !coef &&
        .np_plot_regression_joint_supported(bws)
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
      allow_asymptotic_simultaneous = joint.eligible,
      error.request = error.request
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
    first.render <- .np_plot_first_render_state()
    on.exit(.np_plot_activity_end(first.render$activity), add = TRUE)
    if (coef && plot.errors.method != "none") {
      .np_warning("coef=TRUE currently disables plot errors for smooth coefficient plots.")
      plot.errors.method <- "none"
      plot.errors <- FALSE
    }
    overlay.ok <- .np_plot_overlay_enabled(
      plot.data.overlay = plot.data.overlay,
      plot.behavior = plot.behavior,
      gradients = gradients,
      coef = coef,
      plot.data.overlay.missing = missing(plot.data.overlay)
    )
    include.overlay.range <- overlay.ok ||
      (plot.behavior == "data" && isTRUE(plot.data.overlay) && !gradients && !coef)

    surface.supported <- isTRUE(
      (sum(c(bws$xdati$icon, bws$xdati$iord, bws$zdati$icon, bws$zdati$iord)) == 2) &&
      (sum(c(bws$xdati$iuno, bws$zdati$iuno)) == 0) &&
      !any(xor(c(bws$xdati$iord, bws$zdati$iord),
               c(bws$xdati$inumord, bws$zdati$inumord)))
    )
    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "npscoef/npscoefbw",
      perspective = perspective,
      supported.route = surface.supported,
      view = if (missing(view)) "fixed" else view,
      gradients = gradients,
      coef = coef,
      plot.errors.method = plot.errors.method,
      plot.data.overlay = overlay.ok,
      plot.behavior = plot.behavior,
      allow.plot.errors = TRUE,
      allow.plot.data.overlay = TRUE
    )
    plot.rug <- .np_plot_validate_rug_request(
      plot.rug = plot.rug,
      route = "plot.scbandwidth()",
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
        !any(xor(c(bws$xdati$iord, bws$zdati$iord), c(bws$xdati$inumord, bws$zdati$inumord)))){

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

      if(!miss.z){
        tdat <- zdat[,1]
        ti <- 1
        tdati <-  bws$zdati
        ttrim <- ztrim
        x2.names <- bws$znames
      } else {
        tdat <- xdat[,2]
        ti <- 2
        tdati <- bws$xdati
        ttrim <- xtrim
        x2.names <- bws$xnames
      }
        
      if (is.ordered(tdat)){
        x2.eval = tdati$all.ulev[[ti]]
        x2.neval = length(x2.eval)
      } else {
        x2.neval = neval
        qi = trim.quantiles(tdat, ttrim[ti])
        x2.eval = seq(qi[1], qi[2], length.out = x2.neval)
      }

      x.eval <- expand.grid(x1.eval, x2.eval)
      colnames(x.eval) <- c(
        colnames(xdat)[1L],
        if (!miss.z) colnames(zdat)[1L] else colnames(xdat)[2L]
      )
      
      if (is.ordered(xdat[,1]))
        x1.eval <- (bws$xdati$all.dlev[[1]])[as.integer(x1.eval)]
      
      if (is.ordered(tdat))
        x2.eval <- (tdati$all.dlev[[ti]])[as.integer(x2.eval)]

      scoef.args <- list(
        txdat = xdat,
        tydat = ydat,
        bws = bws,
        iterate = FALSE,
        se = (plot.errors && identical(plot.errors.method, "asymptotic")),
        betas = coef
      )
      if (!miss.z)
        scoef.args$tzdat <- zdat
      if (joint.eligible) scoef.args$residuals <- TRUE
      if (miss.z) {
        scoef.args$exdat <- x.eval
      } else {
        scoef.args$exdat <- x.eval[,1, drop = FALSE]
        scoef.args$ezdat <- x.eval[,2, drop = FALSE]
      }
      tobj <- .np_plot_with_local_compiled_eval(do.call(.np_scoef_fit_internal, scoef.args))

      terr <- matrix(NA_real_, nrow = dim(x.eval)[1], ncol = 3)
      lerr.all <- NULL
      herr.all <- NULL
      
      treg = matrix(data = extract_scoef_value(tobj),
        nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

      if (plot.errors.method == "bootstrap"){
        boot.args <- list(
          .ordinary.sd = .ordinary.sd,
          xdat = xdat,
          ydat = ydat,
          gradients = FALSE,
          slice.index = 0,
          progress.target = NULL,
          plot.errors.boot.method = plot.errors.boot.method,
          t0.override = as.vector(tobj$mean),
          plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
          plot.errors.boot.wild = plot.errors.boot.wild,
          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
          plot.errors.boot.num = plot.errors.boot.num,
          plot.errors.center = plot.errors.center,
          plot.errors.type = plot.errors.type,
          plot.errors.alpha = plot.errors.alpha,
          bws = bws
        )
        if (!miss.z)
          boot.args$zdat <- zdat
        if (miss.z) {
          boot.args$exdat <- x.eval
        } else {
          boot.args$exdat <- x.eval[,1, drop = FALSE]
          boot.args$ezdat <- x.eval[,2, drop = FALSE]
        }
        terr.obj <- do.call(bootstrap.errors, boot.args)
        terr <- terr.obj[["boot.err"]]
        terr.all <- terr.obj[["boot.all.err"]]

        pc = (.np_plot_center_is_bias_corrected(plot.errors.center))
        center.val <- if (pc) terr[,3] else tobj$mean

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
          joint <- .np_plot_activity_run("Computing joint smooth-coefficient surface influence",
            .np_plot_scoef_joint_covariance(bws, xdat, ydat,
              if (miss.z) NULL else zdat, scoef.args$exdat, scoef.args$ezdat,
              residual = tobj[["resid", exact = TRUE]], factor = TRUE))
          if (any(abs(joint$mean - tobj$mean) > 1e-9 * pmax(1, abs(tobj$mean))))
            .np_plot_joint_unavailable("joint influence map does not reproduce the smooth-coefficient fitted mean",
                 call. = FALSE)
          joint.se <- vapply(seq_len(nrow(x.eval)), function(i)
            sqrt(sum(joint$influence[i, ]^2)), numeric(1L))
          if (any(abs(joint.se - tobj$merr) > 1e-9 * pmax(1, abs(tobj$merr))))
            .np_plot_joint_unavailable("joint covariance does not reproduce the smooth-coefficient standard errors",
                 call. = FALSE)
          joint.calibration <- .np_plot_activity_run("Calibrating Gaussian surface maximum",
            .np_plot_gaussian_factor_calibrate(joint$influence,
              alpha = plot.errors.alpha, draws = gaussian.draws))
          joint.calibration$conditioning <- "noniterated plotted mean and smoothing specification"
          simultaneous <- cbind(tobj$merr, tobj$merr) * joint.calibration$critical
          if (identical(plot.errors.type, "all"))
            terr.obj$all.err$simultaneous <- simultaneous
          else
            terr.obj$err <- simultaneous
          })
        }
        terr[,1:2] <- terr.obj$err
        terr.all <- terr.obj$all.err
        lerr = matrix(data = tobj$mean - terr[,1],
          nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

        herr = matrix(data = tobj$mean + terr[,2],
          nrow = x1.neval, ncol = x2.neval, byrow = FALSE)
        if (plot.errors.type == "all" && !is.null(terr.all)) {
          lerr.all <- lapply(terr.all, function(te)
            matrix(data = tobj$mean - te[,1], nrow = x1.neval, ncol = x2.neval, byrow = FALSE))
          herr.all <- lapply(terr.all, function(te)
            matrix(data = tobj$mean + te[,2], nrow = x1.neval, ncol = x2.neval, byrow = FALSE))
        }

      }

      if(is.null(zlim)) {
          zlim =
              if (plot.errors && plot.errors.type == "all" && !is.null(lerr.all))
                  .np_plot_all_surface_range(tobj$mean, lerr, herr,
                                             lerr.all, herr.all)
              else if (plot.errors)
                  .np_plot_finite_range(c(treg, lerr, herr))
              else
                  .np_plot_finite_range(treg)
        if (include.overlay.range)
          zlim <- .np_plot_overlay_range(zlim, ydat)
      }
        
      if (plot.behavior != "plot"){
        r1 <- do.call(smoothcoefficient, list(
          bws = bws,
          eval = if (miss.z) x.eval else list(exdat = x.eval[,1, drop = FALSE], ezdat = x.eval[,2, drop = FALSE]),
          mean = as.double(treg),
          merr = terr[,1:2],
          ntrain = dim(xdat)[1]
        ))
        if (identical(plot.errors.method, "asymptotic"))
          r1[[".plot_std_error"]] <- extract_scoef_se(tobj)
        if (plot.errors && identical(plot.errors.type, "all"))
          r1[[".plot_band_widths"]] <- terr.all
        if (identical(plot.errors.method, "bootstrap")) r1$inference <- terr.obj[["inference"]]
        r1[[".plot_rows"]] <- list(estimate = as.double(treg),
          corrected = terr[, 3L], widths = terr[, 1:2, drop = FALSE])
        r1$bias = NA
        r1$bias.corrected = NA
        if (!is.null(joint.calibration)) {
          r1$band.calibration <- joint.calibration
          if (identical(plot.errors.type, "all")) r1$band.errors <- terr.all
        }

        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          r1 <- .np_plot_add_bias_fields(r1, as.double(treg), terr[,3])

        if (plot.behavior == "data")
          return(publish.plot(list(r1 = r1)))

      }

      xlab.val <- scalar_default(xlab, gen.label(bws$xnames[1], "X1"))
      ylab.val <- scalar_default(ylab, gen.label(x2.names[1], "X2"))
      zlab.val <- scalar_default(zlab, response.axis.label)

      if (identical(renderer, "rgl")) {
        rgl.view <- .np_plot_rgl_view_angles(theta = theta, phi = phi)
        main.val <- if (!is.null(main)) main else NULL
        overlay.x1 <- xdat[,1]
        if (is.factor(overlay.x1) || is.ordered(overlay.x1))
          overlay.x1 <- (bws$xdati$all.dlev[[1]])[as.integer(overlay.x1)]
        if (miss.z) {
          overlay.x2 <- xdat[,2]
          if (is.factor(overlay.x2) || is.ordered(overlay.x2))
            overlay.x2 <- (bws$xdati$all.dlev[[2]])[as.integer(overlay.x2)]
        } else {
          overlay.x2 <- zdat[,1]
          if (is.factor(overlay.x2) || is.ordered(overlay.x2))
            overlay.x2 <- (bws$zdati$all.dlev[[1]])[as.integer(overlay.x2)]
        }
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
          main = main.val, sub = sub,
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
      overlay.x1 <- xdat[,1]
      if (is.factor(overlay.x1) || is.ordered(overlay.x1))
        overlay.x1 <- (bws$xdati$all.dlev[[1]])[as.integer(overlay.x1)]
      if (miss.z) {
        overlay.x2 <- xdat[,2]
        if (is.factor(overlay.x2) || is.ordered(overlay.x2))
          overlay.x2 <- (bws$xdati$all.dlev[[2]])[as.integer(overlay.x2)]
      } else {
        overlay.x2 <- zdat[,1]
        if (is.factor(overlay.x2) || is.ordered(overlay.x2))
          overlay.x2 <- (bws$zdati$all.dlev[[1]])[as.integer(overlay.x2)]
      }
      
      ##for (j in 0:((50 %/% dphi - 1)*rotate)*dphi+phi){
        frame.theta <- (0:((360 %/% dtheta - 1L) * rotate)) * dtheta + theta
        rotation.progress <- .np_plot_rotation_progress_begin(length(frame.theta))
        on.exit(.np_plot_rotation_progress_end(rotation.progress), add = TRUE)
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
                             ylab = scalar_default(ylab, gen.label(x2.names[1], "X2")),
                             zlab = scalar_default(zlab, response.axis.label),
                             theta = i,
                             phi = phi,
                             main = scalar_default(main, ""), sub = sub)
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
                continuous = isTRUE(sum(c(bws$xdati$icon,
                                          bws$zdati$icon)) == 2L),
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
      ##}

      if (plot.behavior == "plot-data")
        return(publish.plot(list(r1 = r1)))

    } else {

      tot.dim <- (bws$xndim <- length(bws$xdati$icon)) + (bws$zndim <- length(bws$zdati$icon))
      .np_plot_progress_plan(tot.dim)

      plot.layout <- .np_plot_layout_begin(
        plot.behavior = plot.behavior,
        plot.par.mfrow = plot.par.mfrow,
        mfrow = n2mfrow(tot.dim)
      )

      maxneval = max(c(sapply(xdat,nlevels), unlist(sapply(zdat,nlevels)), neval))
      all.isFactor = c(vapply(xdat, is.factor, logical(1)), vapply(zdat, is.factor, logical(1)))
      
      x.ev = xdat[1,,drop = FALSE]

      for (i in seq_len(bws$xndim))
        x.ev[1,i] = uocquantile(xdat[,i], prob=xq[i])

      exdat = xdat[rep(1, maxneval), , drop = FALSE]

      for (i in seq_len(bws$xndim))
        exdat[,i] = x.ev[1,i]

      if (!miss.z){
        z.ev = zdat[1,,drop = FALSE]
        
        for (i in seq_len(bws$zndim))
          z.ev[1,i] = uocquantile(zdat[,i], prob=zq[i])

        ezdat = zdat[rep(1, maxneval), , drop = FALSE]

        for (i in seq_len(bws$zndim))
          ezdat[,i] = z.ev[1,i]

      }

      if (common.scale){
        data.eval = matrix(data = NA, nrow = maxneval,
          ncol = tot.dim)
        
        data.err = matrix(data = NA, nrow = maxneval,
          ncol = 3*tot.dim)
        data.err.all = vector("list", tot.dim)

        allei = as.data.frame(matrix(data = NA, nrow = maxneval,
          ncol = tot.dim))

        all.bxp = list()
      }

      plot.out = list()

      temp.err = matrix(data = NA, nrow = maxneval, ncol = 3)
      temp.mean = replicate(maxneval, NA)

      ## plotting expressions
      
      plot.bootstrap = plot.errors.method == "bootstrap"

      plotOnEstimate = (plot.errors.center == "estimate")

      txobj_call <- function(ex.slice, ez.slice = NULL) {
        if (coef || gradients || identical(plot.errors.method, "asymptotic")) {
          tx.args <- list(
            txdat = xdat,
            tydat = ydat,
            exdat = ex.slice,
            bws = bws,
            se = (plot.errors && identical(plot.errors.method, "asymptotic")),
            betas = coef
          )
          if (!is.null(.np.structural.training)) tx.args$iterate <- FALSE
          if (joint.eligible)
            tx.args$residuals <- TRUE
          if (!miss.z) {
            tx.args$tzdat <- zdat
            tx.args$ezdat <- ez.slice
          }
          return(.np_plot_with_local_compiled_eval(do.call(.np_scoef_fit_internal, tx.args)))
        }

        hat.args <- list(
          bws = bws,
          txdat = xdat,
          exdat = ex.slice,
          y = ydat,
          output = "apply"
        )
        if (!miss.z) {
          hat.args$tzdat <- zdat
          hat.args$ezdat <- ez.slice
        }

        list(
          mean = as.vector(do.call(npscoefhat, hat.args)),
          merr = rep_len(NA_real_, nrow(ex.slice))
        )
      }

      if (joint.eligible) {
        joint_update <- function(asym.obj, tobj, ex.slice, ez.slice) {
          .np_plot_joint_try({
          joint.calibration <<- NULL
          target.se <- extract_scoef_se(tobj)
          target.value <- extract_scoef_value(tobj)
          if (any(!is.finite(target.se)) || any(!is.finite(target.value)))
            .np_plot_joint_unavailable("joint variability bands require identified finite uncertainty at every grid point",
                 call. = FALSE)
          if (is.null(joint.residual))
            joint.residual <<- tobj[["resid", exact = TRUE]]
          if (is.null(joint.residual))
            stop("joint covariance requires the fitted training residuals", call. = FALSE)
          joint <- .np_plot_activity_run("Computing joint smooth-coefficient plot covariance",
            .np_plot_scoef_joint_covariance(bws, xdat, ydat,
              if (miss.z) NULL else zdat, ex.slice, ez.slice,
              residual = joint.residual,
              gradient.index = if (gradients) gradient.index else NULL))
          joint.residual <<- joint$residual
          if (any(abs(joint$mean - target.value) > 1e-9 * pmax(1, abs(target.value))))
            .np_plot_joint_unavailable(if (gradients)
                   "joint influence map does not reproduce the smooth-coefficient gradient" else
                   "joint influence map does not reproduce the smooth-coefficient fitted mean",
                 call. = FALSE)
          if (any(abs(sqrt(diag(joint$covariance)) - target.se) >
                  1e-9 * pmax(1, abs(target.se))))
            .np_plot_joint_unavailable("joint covariance does not reproduce the smooth-coefficient standard errors",
                 call. = FALSE)
          joint.calibration <<- .np_plot_activity_run("Calibrating Gaussian plot maximum",
            .np_plot_gaussian_calibrate(joint$covariance,
              alpha = plot.errors.alpha, draws = gaussian.draws))
          joint.calibration$conditioning <<- if (gradients)
            "noniterated slope coefficient and smoothing specification" else
            "noniterated plotted mean and smoothing specification"
          simultaneous <- cbind(target.se, target.se, deparse.level = 0L) * joint.calibration$critical
          if (identical(plot.errors.type, "all"))
            asym.obj$all.err$simultaneous <- simultaneous
          else
            asym.obj$err <- simultaneous
          asym.obj
                  }, unavailable = asym.obj)
        }
      }

      plot.index = 0
      xOrZ = "x"

      for (i in seq_len(bws$xndim)){
        plot.index = plot.index + 1
        temp.err[,] = NA
        temp.mean[] =  NA
        temp.boot = list()
        temp.all.err <- NULL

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

        ex.slice <- subcol(exdat, ei, i)[seq_len(xi.neval), , drop = FALSE]
        ez.slice <- if (!miss.z) ezdat[seq_len(xi.neval), , drop = FALSE] else NULL
        tobj <- txobj_call(ex.slice = ex.slice, ez.slice = ez.slice)

        temp.mean[seq_len(xi.neval)] = extract_scoef_value(tobj)

        if (plot.errors){
          if (plot.errors.method == "asymptotic") {
            asym.obj <- .np_plot_asymptotic_error_from_se(
              se = extract_scoef_se(tobj),
              alpha = plot.errors.alpha,
              band.type = plot.errors.type,
              m = xi.neval
            )
            if (joint.eligible)
              asym.obj <- joint_update(asym.obj, tobj, ex.slice, ez.slice)
            temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
            temp.all.err <- asym.obj$all.err
          } else if (plot.errors.method == "bootstrap"){
            boot.args <- list(
              .ordinary.sd = .ordinary.sd,
              xdat = xdat,
              ydat = ydat,
              exdat = ex.slice,
              gradients = gradients,
              slice.index = plot.index,
              progress.target = .np_plot_scoef_bootstrap_target_label(
                bws = bws,
                slice.index = plot.index
              ),
              plot.errors.boot.method = plot.errors.boot.method,
              t0.override = as.vector(temp.mean[seq_len(xi.neval)]),
              gradient.index = gradient.index,
              plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
              plot.errors.boot.wild = plot.errors.boot.wild,
              plot.errors.boot.blocklen = plot.errors.boot.blocklen,
              plot.errors.boot.num = plot.errors.boot.num,
              plot.errors.center = plot.errors.center,
              plot.errors.type = plot.errors.type,
              plot.errors.alpha = plot.errors.alpha,
              bws = bws
            )
            if (!miss.z) {
              boot.args$zdat <- zdat
              boot.args$ezdat <- ez.slice
            }
            temp.boot.raw <- do.call(bootstrap.errors, boot.args)
            temp.err[seq_len(xi.neval),] <- temp.boot.raw[["boot.err"]]
            temp.all.err <- temp.boot.raw[["boot.all.err"]]
            temp.boot <- temp.boot.raw[["bxp"]]
            if (!plot.bxp.out){
              temp.boot$out <- numeric()
              temp.boot$group <- integer()
            }
          }
        }

        if (common.scale){
          allei[,plot.index] = ei
          data.eval[, plot.index] = temp.mean
          if (plot.errors){
            all.bxp[plot.index] = NA
            all.bxp[[plot.index]] = temp.boot

            data.err[, c(3*plot.index-2,3*plot.index-1,3*plot.index)] = temp.err
            data.err.all[[plot.index]] = temp.all.err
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
          plot.args <- .np_plot_apply_limits(list(), xlim = if (xOrZ == "x") xlim else zlim)
          if (xi.factor) {
            if (plot.bootstrap && plot.bxp) plot.args$z <- temp.boot else plot.args$f <- ei
          } else {
            plot.args$x <- ei
          }
          if (!(xi.factor && plot.bootstrap && plot.bxp))
            plot.args$y <- temp.mean
          panel.ylim <- NULL
          if (plot.errors)
            panel.ylim <- if (joint.request && identical(plot.errors.type, "simultaneous"))
              .np_plot_joint_panel_range(temp.mean, temp.err, plotOnEstimate)
            else .np_plot_panel_error_range(temp.mean, temp.err, temp.all.err,
                plot.errors.type, plotOnEstimate)
          if (overlay.ok)
            panel.ylim <- .np_plot_overlay_range(panel.ylim, ydat)
          plot.args$ylim <- .np_plot_resolve_requested_ylim(panel.ylim, ylim)
          plot.args$xlab <- scalar_default(if (xOrZ == "x") xlab else zlab,
                                      gen.label(if (xOrZ == "x") bws$xnames[i] else bws$znames[i],
                                      paste(toupper(xOrZ), i, sep = "")))
          plot.args$ylab <- scalar_default(ylab, default.value.ylab)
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
          if (plot.errors && !xi.factor && identical(plot.errors.style, "band") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, interval.construction)) {
            ribbon.err <- temp.err
            plot.args <- .np_plot_width_ribbon(plot.args, plot.args$x,
              temp.err[, 3L], ribbon.err, temp.all.err, plot.errors.type)
          }
          if (overlay.ok && !xi.factor) {
            type.val <- plot.args$type
            plot.args$type <- "n"
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
            overlay.x <- if (xOrZ == "x") xdat[,i] else zdat[,i]
            do.call(.np_plot_overlay_points_1d,
                    c(list(x = overlay.x, y = ydat),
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
            if (plot.rug)
              .np_plot_draw_rug_1d(overlay.x)
          } else if (overlay.ok && xi.factor) {
            axis.labels <- levels(ei)
            axis.at <- seq_along(axis.labels)
            add.axis <- is.null(plot.user.args$xaxt)
            base.args <- list(x = as.numeric(ei),
                              y = temp.mean,
                              type = "n",
                              xlab = plot.args$xlab,
                              ylab = plot.args$ylab,
                              main = plot.args$main,
                              sub = plot.args$sub)
            if (!is.null(plot.args$ylim))
              base.args$ylim <- plot.args$ylim
            axis.lim <- if (xOrZ == "x") xlim else zlim
            if (!is.null(axis.lim)) {
              base.args$xlim <- axis.lim
            } else {
              base.args$xlim <- c(0.5, length(axis.labels) + 0.5)
            }
            if (add.axis)
              base.args$xaxt <- "n"
            base.args <- .np_plot_merge_user_args(base.args, plot.user.args)
            .np_plot_first_render_begin(first.render)
            do.call(graphics::plot.default, .np_plot_literal_labels(base.args))
            .np_plot_first_render_end(first.render)
            if (add.axis)
              axis(1, at = axis.at, labels = axis.labels)
            overlay.x <- if (xOrZ == "x") xdat[,i] else zdat[,i]
            do.call(.np_plot_overlay_points_factor,
                    c(list(x = overlay.x, y = ydat),
                      overlay.points.args))
            if (plot.bootstrap && plot.bxp) {
              do.call(bxp, c(list(z = temp.boot, add = TRUE), bxp.args))
            } else {
              l.f <- rep(ei, each = 3)
              l.f[3 * seq_along(ei)] <- NA
              l.y <- unlist(lapply(temp.mean, function(p) c(0, p, NA)))
              lines(x = l.f, y = l.y, lty = .np_plot_lty("interval"))
              point.args <- list(x = ei, y = temp.mean)
              if (!is.null(col)) point.args$col <- col
              if (!is.null(points.user.args$pch)) point.args$pch <- points.user.args$pch
              if (!is.null(points.user.args$cex)) point.args$cex <- points.user.args$cex
              if (!is.null(points.user.args$bg)) point.args$bg <- points.user.args$bg
              do.call(points, point.args)
            }
          } else {
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
            if (plot.rug)
              .np_plot_draw_rug_1d(if (xOrZ == "x") xdat[,i] else zdat[,i])
          }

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
            .np_plot_draw_bias_center_1d(
              ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
              x = ei,
              center = temp.err[, 3],
              xi.factor = xi.factor,
              plotOnEstimate = plotOnEstimate,
              legend = plot.legend,
              draw.legend = isTRUE(plot.legend)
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
                annotation = panel.annotation)
            } else {
              draw.args <- list(
                ex = as.numeric(ei),
                ely = if (plotOnEstimate) temp.mean - temp.err[,1] else temp.err[,3] - temp.err[,1],
                ehy = if (plotOnEstimate) temp.mean + temp.err[,2] else temp.err[,3] + temp.err[,2],
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = .np_plot_lty("interval"),
                annotation = panel.annotation
              )
              do.call(draw.errors, draw.args)
            }

          }
        }

        if (plot.behavior != "plot") {
          plot.out[plot.index] = NA
          if (gradients){
            eval.obj <- if (miss.z) {
              subcol(exdat, ei, i)[seq_len(xi.neval),, drop = FALSE]
            } else {
              list(exdat = subcol(exdat, ei, i)[seq_len(xi.neval),, drop = FALSE],
                   ezdat = ezdat[seq_len(xi.neval),, drop = FALSE])
            }
            eval.rows <- seq_len(xi.neval)
            plot.out[[plot.index]] <-
              smoothcoefficient(bws = bws,
                                eval = eval.obj,
                                mean = na.omit(temp.mean),
                                grad = na.omit(temp.mean),
                                gerr = if (plot.errors) .np_plot_joint_interval_rows(
                                  cbind(-temp.err[eval.rows, 1], temp.err[eval.rows, 2]),
                                  temp.mean[eval.rows], joint.request, plot.errors.type) else NA,
                                ntrain = dim(xdat)[1],
                                trainiseval = FALSE,
                                xtra = rep(NA_real_, 6L))
            plot.out[[plot.index]]$gbias = NA
            plot.out[[plot.index]]$gradient.bias.corrected = NA
            if (.np_plot_center_is_bias_corrected(plot.errors.center))
              plot.out[[plot.index]] <- .np_plot_add_gradient_bias_fields(
                plot.out[[plot.index]],
                temp.mean[eval.rows],
                temp.err[eval.rows, 3]
              )
            plot.out[[plot.index]]$bxp = temp.boot
            if (identical(plot.errors.method, "bootstrap")) plot.out[[plot.index]]$inference <- temp.boot.raw[["inference"]]
            plot.out[[plot.index]][[".plot_rows"]] <- list(estimate = temp.mean[seq_len(xi.neval)],
              corrected = temp.err[seq_len(xi.neval), 3L],
              widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
            if (identical(plot.errors.method, "asymptotic"))
              plot.out[[plot.index]][[".plot_std_error"]] <- extract_scoef_se(tobj)
            if (identical(plot.errors.type, "all"))
              plot.out[[plot.index]][[".plot_band_widths"]] <- temp.all.err
            if (!is.null(joint.calibration)) {
              plot.out[[plot.index]]$band.calibration <- joint.calibration
              if (identical(plot.errors.type, "all"))
                plot.out[[plot.index]]$band.errors <- temp.all.err
            }
          } else {
            eval.obj <- if (miss.z) {
              subcol(exdat, ei, i)[seq_len(xi.neval),, drop = FALSE]
            } else {
              list(exdat = subcol(exdat, ei, i)[seq_len(xi.neval),, drop = FALSE],
                   ezdat = ezdat[seq_len(xi.neval),, drop = FALSE])
            }
            plot.out[[plot.index]] <-
              smoothcoefficient(bws = bws,
                                eval = eval.obj,
                                mean = na.omit(temp.mean),
                                ntrain = dim(xdat)[1],
                                trainiseval = FALSE,
                                xtra = rep(NA_real_, 6L))
            plot.out[[plot.index]]$merr = NA
            plot.out[[plot.index]]$bias = NA
            plot.out[[plot.index]]$bias.corrected = NA

            eval.rows <- seq_len(xi.neval)

            if (plot.errors)
              plot.out[[plot.index]]$merr = temp.err[eval.rows, 1:2, drop = FALSE]

            if (.np_plot_center_is_bias_corrected(plot.errors.center))
              plot.out[[plot.index]] <- .np_plot_add_bias_fields(
                plot.out[[plot.index]],
                temp.mean[eval.rows],
                temp.err[eval.rows, 3]
              )
            plot.out[[plot.index]]$bxp = temp.boot
            if (identical(plot.errors.method, "bootstrap")) plot.out[[plot.index]]$inference <- temp.boot.raw[["inference"]]
            plot.out[[plot.index]][[".plot_rows"]] <- list(estimate = temp.mean[seq_len(xi.neval)],
              corrected = temp.err[seq_len(xi.neval), 3L],
              widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
            if (identical(plot.errors.method, "asymptotic"))
              plot.out[[plot.index]][[".plot_std_error"]] <- extract_scoef_se(tobj)
            if (identical(plot.errors.type, "all"))
              plot.out[[plot.index]][[".plot_band_widths"]] <- temp.all.err
            if (!is.null(joint.calibration)) {
              plot.out[[plot.index]]$band.calibration <- joint.calibration
              if (identical(plot.errors.type, "all"))
                plot.out[[plot.index]]$band.errors <- temp.all.err
            }
          }
        }
      }

      if (!miss.z){
        xOrZ = "z"
        for (i in seq_len(bws$zndim)){
          plot.index = plot.index + 1
          temp.err[,] = NA
          temp.mean[] =  NA
          temp.boot = list()
          temp.all.err <- NULL

          xi.factor = all.isFactor[plot.index]
          
          if (xi.factor){
            ei = levels(zdat[,i])
          ei = .np_factor_with_levels(ei, levels = ei)
            xi.neval = length(ei)
          } else {
            xi.neval = neval
            qi = trim.quantiles(zdat[,i], ztrim[i])
            ei = seq(qi[1], qi[2], length.out = neval)
          }

          if (xi.neval < maxneval){
            ei[(xi.neval+1):maxneval] = NA
          }

          ex.slice <- exdat[seq_len(xi.neval),, drop = FALSE]
          ez.slice <- subcol(ezdat,ei,i)[seq_len(xi.neval),, drop = FALSE]
          tobj <- txobj_call(ex.slice = ex.slice, ez.slice = ez.slice)

          temp.mean[seq_len(xi.neval)] = extract_scoef_value(tobj)

          if (plot.errors){
            if (plot.errors.method == "asymptotic") {
              asym.obj <- .np_plot_asymptotic_error_from_se(
                se = extract_scoef_se(tobj),
                alpha = plot.errors.alpha,
                band.type = plot.errors.type,
                m = xi.neval
              )
              if (joint.eligible)
                asym.obj <- joint_update(asym.obj, tobj, ex.slice, ez.slice)
              temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
              temp.all.err <- asym.obj$all.err
            } else if (plot.errors.method == "bootstrap"){
              temp.boot.raw <- bootstrap.errors(
                                                    .ordinary.sd = .ordinary.sd,
                                                    xdat = xdat,
                                                    ydat = ydat,
                                                    zdat = zdat,
                                                    exdat = ex.slice,
                                                    ezdat = ez.slice,
                                                    gradients = gradients,
                                                    slice.index = plot.index,
                                                    progress.target = .np_plot_scoef_bootstrap_target_label(
                                                      bws = bws,
                                                      slice.index = plot.index
                                                    ),
                                                    plot.errors.boot.method = plot.errors.boot.method,
                                                    t0.override = as.vector(temp.mean[seq_len(xi.neval)]),
                                                    gradient.index = gradient.index,
                                                    plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                                                    plot.errors.boot.wild = plot.errors.boot.wild,
                                                    plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                                                    plot.errors.boot.num = plot.errors.boot.num,
                                                    plot.errors.center = plot.errors.center,
                                                    plot.errors.type = plot.errors.type,
                                                    plot.errors.alpha = plot.errors.alpha,
                                                    bws = bws)
              temp.err[seq_len(xi.neval),] <- temp.boot.raw[["boot.err"]]
              temp.all.err <- temp.boot.raw[["boot.all.err"]]
              temp.boot <- temp.boot.raw[["bxp"]]
              if (!plot.bxp.out){
                temp.boot$out <- numeric()
                temp.boot$group <- integer()
              }
            }
          }

          if (common.scale){
            allei[,plot.index] = ei
            data.eval[, plot.index] = temp.mean
            if (plot.errors){
              all.bxp[plot.index] = NA
              all.bxp[[plot.index]] = temp.boot

              data.err[, c(3*plot.index-2,3*plot.index-1,3*plot.index)] = temp.err
              data.err.all[[plot.index]] = temp.all.err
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
            plot.args <- .np_plot_apply_limits(list(), xlim = if (xOrZ == "x") xlim else zlim)
            if (xi.factor) {
              if (plot.bootstrap && plot.bxp) plot.args$z <- temp.boot else plot.args$f <- ei
            } else {
              plot.args$x <- ei
            }
            if (!(xi.factor && plot.bootstrap && plot.bxp))
              plot.args$y <- temp.mean
            panel.ylim <- NULL
            if (plot.errors)
              panel.ylim <- if (joint.request && identical(plot.errors.type, "simultaneous"))
              .np_plot_joint_panel_range(temp.mean, temp.err, plotOnEstimate)
            else .np_plot_panel_error_range(temp.mean, temp.err, temp.all.err,
                plot.errors.type, plotOnEstimate)
            if (overlay.ok)
              panel.ylim <- .np_plot_overlay_range(panel.ylim, ydat)
            plot.args$ylim <- .np_plot_resolve_requested_ylim(panel.ylim, ylim)
            plot.args$xlab <- scalar_default(if (xOrZ == "x") xlab else zlab,
                                      gen.label(if (xOrZ == "x") bws$xnames[i] else bws$znames[i],
                                        paste(toupper(xOrZ), i, sep = "")))
            plot.args$ylab <- scalar_default(ylab, default.value.ylab)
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
            if (plot.errors && !xi.factor && identical(plot.errors.style, "band") &&
                .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, interval.construction)) {
              ribbon.err <- temp.err
              plot.args <- .np_plot_width_ribbon(plot.args, plot.args$x,
                temp.err[, 3L], ribbon.err, temp.all.err, plot.errors.type)
            }
            if (overlay.ok && !xi.factor) {
              type.val <- plot.args$type
              plot.args$type <- "n"
              .np_plot_first_render_begin(first.render)
              do.call(plot.fun, .np_plot_literal_labels(plot.args))
              .np_plot_first_render_end(first.render)
              overlay.x <- if (xOrZ == "x") xdat[,i] else zdat[,i]
              do.call(.np_plot_overlay_points_1d,
                      c(list(x = overlay.x, y = ydat),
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
              if (plot.rug)
                .np_plot_draw_rug_1d(overlay.x)
            } else if (overlay.ok && xi.factor) {
              axis.labels <- levels(ei)
              axis.at <- seq_along(axis.labels)
              add.axis <- is.null(plot.user.args$xaxt)
              base.args <- list(x = as.numeric(ei),
                                y = temp.mean,
                                type = "n",
                                xlab = plot.args$xlab,
                                ylab = plot.args$ylab,
                                main = plot.args$main,
                                sub = plot.args$sub)
              if (!is.null(plot.args$ylim))
                base.args$ylim <- plot.args$ylim
              axis.lim <- if (xOrZ == "x") xlim else zlim
              if (!is.null(axis.lim)) {
                base.args$xlim <- axis.lim
              } else {
                base.args$xlim <- c(0.5, length(axis.labels) + 0.5)
              }
              if (add.axis)
                base.args$xaxt <- "n"
              base.args <- .np_plot_merge_user_args(base.args, plot.user.args)
              .np_plot_first_render_begin(first.render)
              do.call(graphics::plot.default, .np_plot_literal_labels(base.args))
              .np_plot_first_render_end(first.render)
              if (add.axis)
                axis(1, at = axis.at, labels = axis.labels)
              overlay.x <- if (xOrZ == "x") xdat[,i] else zdat[,i]
              do.call(.np_plot_overlay_points_factor,
                      c(list(x = overlay.x, y = ydat),
                        overlay.points.args))
              if (plot.bootstrap && plot.bxp) {
                do.call(bxp, c(list(z = temp.boot, add = TRUE), bxp.args))
              } else {
                l.f <- rep(ei, each = 3)
                l.f[3 * seq_along(ei)] <- NA
                l.y <- unlist(lapply(temp.mean, function(p) c(0, p, NA)))
                lines(x = l.f, y = l.y, lty = .np_plot_lty("interval"))
                point.args <- list(x = ei, y = temp.mean)
                if (!is.null(col)) point.args$col <- col
                if (!is.null(points.user.args$pch)) point.args$pch <- points.user.args$pch
                if (!is.null(points.user.args$cex)) point.args$cex <- points.user.args$cex
                if (!is.null(points.user.args$bg)) point.args$bg <- points.user.args$bg
                do.call(points, point.args)
              }
            } else {
              .np_plot_first_render_begin(first.render)
              do.call(plot.fun, .np_plot_literal_labels(plot.args))
              .np_plot_first_render_end(first.render)
              if (plot.rug && !xi.factor)
                .np_plot_draw_rug_1d(if (xOrZ == "x") xdat[,i] else zdat[,i])
            }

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
              .np_plot_draw_bias_center_1d(
                ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                x = ei,
                center = temp.err[, 3],
                xi.factor = xi.factor,
                plotOnEstimate = plotOnEstimate,
                legend = plot.legend,
                draw.legend = isTRUE(plot.legend)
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
                  annotation = panel.annotation)
              } else {
                draw.args <- list(
                  ex = as.numeric(ei),
                  ely = if (plotOnEstimate) temp.mean - temp.err[,1] else temp.err[,3] - temp.err[,1],
                  ehy = if (plotOnEstimate) temp.mean + temp.err[,2] else temp.err[,3] + temp.err[,2],
                  plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                  plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                  plot.errors.bar.num = plot.errors.bar.num,
                  lty = .np_plot_lty("interval"),
                  annotation = panel.annotation
                )
                do.call(draw.errors, draw.args)
              }

            }
          }

          
          if (plot.behavior != "plot") {
            plot.out[plot.index] = NA
            if (gradients){
              eval.rows <- seq_len(xi.neval)
              plot.out[[plot.index]] =
                smoothcoefficient(bws = bws,
                                  eval = list(exdat = exdat[eval.rows,, drop = FALSE],
                                    ezdat = subcol(ezdat,ei,i)[eval.rows,, drop = FALSE]),
                                  mean = na.omit(temp.mean),
                                  grad = na.omit(temp.mean),
                                  gerr = if (plot.errors) .np_plot_joint_interval_rows(
                                  cbind(-temp.err[eval.rows, 1], temp.err[eval.rows, 2]),
                                  temp.mean[eval.rows], joint.request, plot.errors.type) else NA,
                                  ntrain = dim(zdat)[1],
                                  trainiseval = FALSE)
              plot.out[[plot.index]]$gbias = NA
              plot.out[[plot.index]]$gradient.bias.corrected = NA
              if (.np_plot_center_is_bias_corrected(plot.errors.center))
                plot.out[[plot.index]] <- .np_plot_add_gradient_bias_fields(
                  plot.out[[plot.index]],
                  temp.mean[eval.rows],
                  temp.err[eval.rows, 3]
                )
              plot.out[[plot.index]]$bxp = temp.boot
              if (identical(plot.errors.method, "bootstrap")) plot.out[[plot.index]]$inference <- temp.boot.raw[["inference"]]
              plot.out[[plot.index]][[".plot_rows"]] <- list(estimate = temp.mean[seq_len(xi.neval)],
                corrected = temp.err[seq_len(xi.neval), 3L],
                widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
              if (identical(plot.errors.method, "asymptotic"))
                plot.out[[plot.index]][[".plot_std_error"]] <- extract_scoef_se(tobj)
              if (identical(plot.errors.type, "all"))
                plot.out[[plot.index]][[".plot_band_widths"]] <- temp.all.err
              if (!is.null(joint.calibration)) {
                plot.out[[plot.index]]$band.calibration <- joint.calibration
                if (identical(plot.errors.type, "all"))
                  plot.out[[plot.index]]$band.errors <- temp.all.err
              }
            } else {
              plot.out[[plot.index]] =
                smoothcoefficient(bws = bws, 
                                  eval = list(exdat = exdat[seq_len(xi.neval),, drop = FALSE],
                                    ezdat = subcol(ezdat,ei,i)[seq_len(xi.neval),, drop = FALSE]),
                                  mean = na.omit(temp.mean),
                                  ntrain = dim(zdat)[1],
                                  trainiseval = FALSE)

              plot.out[[plot.index]]$merr = NA
              plot.out[[plot.index]]$bias = NA
              plot.out[[plot.index]]$bias.corrected = NA

              eval.rows <- seq_len(xi.neval)

              if (plot.errors)
                plot.out[[plot.index]]$merr = temp.err[eval.rows, 1:2, drop = FALSE]

              if (.np_plot_center_is_bias_corrected(plot.errors.center))
                plot.out[[plot.index]] <- .np_plot_add_bias_fields(
                  plot.out[[plot.index]],
                  temp.mean[eval.rows],
                  temp.err[eval.rows, 3]
                )
              plot.out[[plot.index]]$bxp = temp.boot
              if (identical(plot.errors.method, "bootstrap")) plot.out[[plot.index]]$inference <- temp.boot.raw[["inference"]]
              plot.out[[plot.index]][[".plot_rows"]] <- list(estimate = temp.mean[seq_len(xi.neval)],
                corrected = temp.err[seq_len(xi.neval), 3L],
                widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
              if (identical(plot.errors.method, "asymptotic"))
                plot.out[[plot.index]][[".plot_std_error"]] <- extract_scoef_se(tobj)
              if (identical(plot.errors.type, "all"))
                plot.out[[plot.index]][[".plot_band_widths"]] <- temp.all.err
              if (!is.null(joint.calibration)) {
                plot.out[[plot.index]]$band.calibration <- joint.calibration
                if (identical(plot.errors.type, "all"))
                  plot.out[[plot.index]]$band.errors <- temp.all.err
              }
            }
          }
        }
      }
      
      if (common.scale){
        panel.range <- .np_plot_common_panel_range(
          data.eval, if (plot.errors) data.err, data.err.all, plot.errors.type, plotOnEstimate)
        y.min <- panel.range[1L]
        y.max <- panel.range[2L]

        # Data-only output saves the same common scale as the drawn overlay.
        if (include.overlay.range) {
          y.range <- .np_plot_overlay_range(c(y.min, y.max), ydat)
          y.min <- y.range[1L]
          y.max <- y.range[2L]
        }

        if (plot.behavior != "plot" && is.finite(y.min) && is.finite(y.max))
          saved.common.ylim <- c(y.min, y.max)
        if(!is.null(ylim)){
          y.min = ylim[1]
          y.max = ylim[2]
        }
        
        xOrZ = "x"
        
        if (plot.behavior != "data") for (plot.index in seq_len(bws$xndim + bws$zndim)){
          plot.layout <- .np_plot_layout_activate(plot.layout)
          .np_plot_variability_panel_begin(engine.ctx$annotation)
          i = if (plot.index <= bws$xndim) plot.index else plot.index - bws$xndim

          if (plot.index > bws$xndim)
            xOrZ <- "z"
            
          xi.factor = all.isFactor[plot.index]

          ## plot evaluation
          plot.fun <- if (xi.factor) {
            .np_plot_panel_fun(plot.bootstrap = plot.bootstrap, plot.bxp = plot.bxp)
          } else {
            plot
          }
          plot.args <- .np_plot_apply_limits(list(), xlim = if (xOrZ == "x") xlim else zlim)
          if (xi.factor) {
            if (plot.bootstrap && plot.bxp) plot.args$z <- all.bxp[[plot.index]] else plot.args$f <- allei[,plot.index]
          } else {
            plot.args$x <- allei[,plot.index]
          }
          if (!(xi.factor && plot.bootstrap && plot.bxp))
            plot.args$y <- data.eval[,plot.index]
          plot.args$ylim <- c(y.min, y.max)
          plot.args$xlab <- scalar_default(if (xOrZ == "x") xlab else zlab,
                                      gen.label(if (xOrZ == "x") bws$xnames[i] else bws$znames[i],
                                      paste(toupper(xOrZ), i, sep = "")))
          plot.args$ylab <- scalar_default(ylab, default.value.ylab)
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
          if (plot.errors && !xi.factor && identical(plot.errors.style, "band") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, interval.construction)) {
            ribbon.err <- data.err[, seq(3*plot.index - 2L, length.out = 3L), drop = FALSE]
            plot.args <- .np_plot_width_ribbon(plot.args, plot.args$x,
              data.err[, 3*plot.index], ribbon.err, data.err.all[[plot.index]], plot.errors.type)
          }
          if (overlay.ok && !xi.factor) {
            type.val <- plot.args$type
            plot.args$type <- "n"
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
            overlay.x <- if (xOrZ == "x") xdat[,i] else zdat[,i]
            do.call(.np_plot_overlay_points_1d,
                    c(list(x = overlay.x, y = ydat),
                      overlay.points.args))
            if (!identical(type.val, "n")) {
              ok.line <- is.finite(allei[,plot.index]) & is.finite(data.eval[,plot.index])
              line.args <- list(x = allei[ok.line, plot.index],
                                y = data.eval[ok.line, plot.index],
                                type = type.val,
                                lty = plot.args$lty,
                                lwd = plot.args$lwd,
                                col = plot.args$col)
              do.call(lines, line.args)
            }
            if (plot.rug)
              .np_plot_draw_rug_1d(overlay.x)
          } else if (overlay.ok && xi.factor) {
            axis.labels <- levels(allei[,plot.index])
            axis.at <- seq_along(axis.labels)
            add.axis <- is.null(plot.user.args$xaxt)
            base.args <- list(x = as.numeric(allei[,plot.index]),
                              y = data.eval[,plot.index],
                              type = "n",
                              xlab = plot.args$xlab,
                              ylab = plot.args$ylab,
                              main = plot.args$main,
                              sub = plot.args$sub,
                              ylim = plot.args$ylim)
            if (add.axis)
              base.args$xaxt <- "n"
            axis.lim <- if (xOrZ == "x") xlim else zlim
            if (!is.null(axis.lim)) {
              base.args$xlim <- axis.lim
            } else {
              base.args$xlim <- c(0.5, length(axis.labels) + 0.5)
            }
            base.args <- .np_plot_merge_user_args(base.args, plot.user.args)
            .np_plot_first_render_begin(first.render)
            do.call(graphics::plot.default, .np_plot_literal_labels(base.args))
            .np_plot_first_render_end(first.render)
            if (add.axis)
              axis(1, at = axis.at, labels = axis.labels)
            overlay.x <- if (xOrZ == "x") xdat[,i] else zdat[,i]
            do.call(.np_plot_overlay_points_factor,
                    c(list(x = overlay.x, y = ydat),
                      overlay.points.args))
            if (plot.bootstrap && plot.bxp) {
              do.call(bxp, c(list(z = all.bxp[[plot.index]], add = TRUE), bxp.args))
            } else {
              l.f <- rep(allei[,plot.index], each = 3)
              l.f[3 * seq_along(allei[,plot.index])] <- NA
              l.y <- unlist(lapply(data.eval[,plot.index], function(p) c(0, p, NA)))
              lines(x = l.f, y = l.y, lty = .np_plot_lty("interval"))
              point.args <- list(x = allei[,plot.index], y = data.eval[,plot.index])
              if (!is.null(col)) point.args$col <- col
              if (!is.null(points.user.args$pch)) point.args$pch <- points.user.args$pch
              if (!is.null(points.user.args$cex)) point.args$cex <- points.user.args$cex
              if (!is.null(points.user.args$bg)) point.args$bg <- points.user.args$bg
              do.call(points, point.args)
            }
          } else {
            .np_plot_first_render_begin(first.render)
            do.call(plot.fun, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
            if (plot.rug && !xi.factor)
              .np_plot_draw_rug_1d(if (xOrZ == "x") xdat[,i] else zdat[,i])
          }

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
            .np_plot_draw_bias_center_1d(
              ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
              x = allei[, plot.index],
              center = data.err[, 3 * plot.index],
              xi.factor = xi.factor,
              plotOnEstimate = plotOnEstimate,
              legend = plot.legend,
              draw.legend = isTRUE(plot.legend)
            )

            if (plot.errors.type == "all") {
              draw.all.error.types(
                ribbon = .np_plot_ribbon_fill(plot.args),
                construction = interval.construction,
                ex = as.numeric(allei[,plot.index]),
                center = as.numeric(if (plotOnEstimate) data.eval[,plot.index] else data.err[,3*plot.index]),
                all.err = data.err.all[[plot.index]],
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
                ex = as.numeric(allei[,plot.index]),
                ely = if (plotOnEstimate) data.eval[,plot.index] - data.err[,3*plot.index-2] else data.err[,3*plot.index] - data.err[,3*plot.index-2],
                ehy = if (plotOnEstimate) data.eval[,plot.index] + data.err[,3*plot.index-1] else data.err[,3*plot.index] + data.err[,3*plot.index-1],
                plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
                plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = .np_plot_lty("interval"),
                annotation = panel.annotation
              )
              do.call(draw.errors, draw.args)
            }


          }
        }
      }

      if (plot.behavior != "data" && plot.par.mfrow)
        par(mfrow=c(1,1),cex=par()$cex)
      
      if (plot.behavior != "plot"){
        names(plot.out) =
          paste(if (gradients) "gsc" else "sc",
                seq_len(bws$xndim + bws$zndim), sep = "")
        
        return(publish.plot(plot.out))
      }
    }

      
  }
