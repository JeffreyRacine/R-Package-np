.np_plot_plbandwidth_engine <-
  function(bws,
           xdat,
           ydat,
           zdat,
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
           plot.errors.boot.method = c("wild", "inid", "fixed", "geom"),
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.wild = c("mammen", "rademacher"),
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
           plot.data.overlay = TRUE,
           plot.rug = FALSE,
           ...,
           random.seed, .np.empty.report = NULL, gaussian.draws = 9999L, .np.structural.training = NULL, .ordinary.sd = FALSE){

    if (.np_data_formal_supplied(sys.call(), sys.function()) &&
        !(missing(xdat) && missing(ydat) && missing(zdat) &&
          !is.null(bws[["formula", exact = TRUE]])))
      .np_plot_data_error()

    saved.plot.style <- list(xlab = xlab, ylab = ylab,
        main = main, sub = sub, xlim = xlim, ylim = ylim, col = col,
        lty = lty, lwd = lwd, type = type,
        theta = theta, phi = phi, zlab = zlab, zlim = zlim)
    saved.common.ylim <- NULL
    publish.plot <- function(value) {
      if (joint.cv) attr(value, "np.plot.factor.support") <- .np_pljoint_plot_support(xdat, zdat)
      .np_plot_data_publish_display(value,
      coordinates = cbind(xdat, zdat), roles = c(rep("X", ncol(xdat)), rep("Z", if (is.null(zdat)) 0L else ncol(zdat))), response = ydat,
      overlay = isTRUE(plot.data.overlay) && !coef, rug = plot.rug,
      resampling = if (plot.errors.method == "bootstrap")
        list(law = plot.errors.boot.method,
             block_length = if (plot.errors.boot.method %in% c("fixed", "geom")) plot.errors.boot.blocklen,
             wild_multiplier = if (plot.errors.boot.method == "wild") plot.errors.boot.wild),
      common_ylim = saved.common.ylim, surface_zlim = zlim, legend = plot.legend,
      axes = list(X = bws$xnames, Z = bws$znames), value_label = response.axis.label,
      surface_label = response.axis.label,
      caption = if (!sub.supplied && plot.errors.method != "none")
        list(band = plot.errors.type, construction = interval.construction),
      style = utils::modifyList(plot.user.args, saved.plot.style),
      points_args = points.user.args, boxplot = plot.bxp,
      interval_style = list(style = plot.errors.style, bar = plot.errors.bar,
        bar_num = plot.errors.bar.num, boxplot_outliers = plot.bxp.out))
    }

    interval.construction <- if (.ordinary.sd) "ordinary-bootstrap-sd"
    panel.inference <- .ordinary.sd || !is.null(attr(bws, "np.plot.shape.component", exact = TRUE)) ||
      isTRUE(attr(bws, "np.plot.shape.default", exact = TRUE))
    sub.supplied <- !missing(sub)

    engine.ctx <- .np_plot_engine_begin(plot.par.mfrow = plot.par.mfrow)
    plot.par.mfrow <- engine.ctx$plot.par.mfrow

    scalar_default <- function(value, default) {
      if (is.null(value)) default else value
    }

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

    if(!missing(gradients))
      stop("gradients not supported with partially linear models. Coefficients may be extracted with coef()")
    coef <- isTRUE(coef)
    joint.cv <- inherits(bws, "pljointbandwidth")
    if (joint.cv && !is.null(bws$formula))
      bws$ynames <- deparse1(bws$formula[[2L]])
    response.axis.label <- .np_plot_resolve_axis_label(
      bws$ynames,
      "Conditional Mean"
    )

    miss.xyz = c(missing(xdat), missing(ydat), missing(zdat))
    
    if (any(miss.xyz) && !all(miss.xyz))
      stop("one of, but not both, xdat and ydat was specified")
    else if (joint.cv) {
      method <- match.arg(plot.errors.method)
      joint.boot <- identical(method, "bootstrap")
      if (match.arg(plot.errors.center) != "estimate")
        stop("joint CV intervals require the estimate center", call. = FALSE)
      if (joint.boot && match.arg(plot.errors.boot.method) != "wild")
        stop("joint CV supports the wild bootstrap at independently fixed tuning", call. = FALSE)
      if (joint.boot && match.arg(plot.errors.type) != "pmzsd" &&
          match.arg(plot.errors.boot.wild) != "rademacher")
        stop("joint bootstrap-t limits require Rademacher multipliers; Mammen supports normal-SD variability", call. = FALSE)
      with.errors <- identical(method, "asymptotic")
      fit <- attr(bws, "np.plot.fit", exact = TRUE)
      attr(bws, "np.plot.fit") <- NULL
      if (!missing(data)) {
        if (!is.null(fit))
          stop("replacement data requires a formula bandwidth plot or an explicit joint refit", call. = FALSE)
        fit <- .np_pljoint_fit(bws, data = data, se = with.errors)
      } else if (!all(miss.xyz)) {
        fit <- .np_pljoint_fit(bws, txdat = xdat, tydat = ydat, tzdat = zdat, se = with.errors)
      } else if (is.null(fit) || (with.errors && is.null(fit$inference))) {
        fit <- .np_pljoint_fit(bws, se = with.errors)
      }
      training <- fit$bws$training
      xdat <- training$x
      ydat <- training$y
      zdat <- training$z
      bws$xdati <- untangle(xdat)
      bws$zdati <- fit$bws$smoother$xdati
      bws$xndim <- ncol(xdat)
      bws$zndim <- ncol(zdat)
    } else if(all(miss.xyz) && !is.null(bws$formula)){
      training <- .np_plreg_formula_training(bws, data)
      xdat <- training$txdat
      ydat <- training$tydat
      .np_plot_require_response(ydat, bws, "plot.plbandwidth")
      zdat <- training$tzdat
    } else {
      if(all(miss.xyz) && !is.null(bws$call)){
        xdat <- data.frame(.np_eval_bws_call_arg(bws, "xdat"), check.names = FALSE)
        ydat = .np_eval_bws_call_arg(bws, "ydat")
        zdat <- data.frame(.np_eval_bws_call_arg(bws, "zdat"), check.names = FALSE)
      }
      .np_plot_require_response(ydat, bws, "plot.plbandwidth")
      xdat = toFrame(xdat)
      zdat = toFrame(zdat)
      
      ## catch and destroy NA's
      keep.rows <- rep_len(TRUE, nrow(xdat))
      rows.omit <- attr(na.omit(data.frame(xdat, ydat, zdat)), "na.action")
      if (length(rows.omit) > 0L)
        keep.rows[as.integer(rows.omit)] <- FALSE

      if (!any(keep.rows))
        stop("Training data has no rows without NAs")

      xdat <- .np_data_rows(xdat, keep.rows)
      ydat <- .np_data_rows(ydat, keep.rows, frame = FALSE)
      zdat <- .np_data_rows(zdat, keep.rows)
    }


    if (!is.null(.np.structural.training)) {
      .np.structural.training$x <- xdat
      .np.structural.training$z <- zdat
      .np.structural.training$y <- ydat
      if (joint.cv) {
        .np.structural.training$provenance <- .np_pljoint_tuning_provenance(fit$bws)
        .np.structural.training$joint.fit <- fit
      }
    }

    nxcon = sum(bws$xdati$icon)
    nxuno = sum(bws$xdati$iuno)
    nxord = sum(bws$xdati$iord)

    nzcon = sum(bws$zdati$icon)
    nzuno = sum(bws$zdati$iuno)
    nzord = sum(bws$zdati$iord)

    xq = double(bws$xndim)+xq
    zq = double(bws$zndim)+zq
    
    xtrim = .np_plot_recycle_xtrim(xtrim, bws$xndim)
    ztrim = double(bws$zndim)+ztrim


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
    joint.calibration <- NULL
    if (joint.request) {
      gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
      joint.eligible <- joint.cv || (!coef && all(vapply(bws[["bw", exact = TRUE]],
        .np_plot_regression_joint_supported, logical(1L))))
    }
    joint_update <- function(interval, fit) {
      .np_plot_joint_try({
      joint.calibration <<- NULL
      if (!joint.eligible) return(interval)
      reason <- fit[[".np.plot.joint.unavailable", exact = TRUE]]
      if (!is.null(reason)) .np_plot_joint_unavailable(reason)
      if (any(!is.finite(fit$merr)))
        .np_plot_joint_unavailable("joint variability bands require identified finite uncertainty at every grid point",
             call. = FALSE)
      family.df <- fit[[".np.plot.family.df", exact = TRUE]]
      family.se <- fit[[".np.plot.family.se", exact = TRUE]]
      if (is.null(family.se)) family.se <- fit$merr
      joint.calibration <<- .np_plot_activity_run("Calibrating Gaussian partially linear maximum",
        .np_plot_gaussian_factor_calibrate(fit[[".np.plot.influence", exact = TRUE]],
          alpha = plot.errors.alpha, draws = gaussian.draws, df = if (is.null(family.df)) Inf else family.df))
      joint.calibration$conditioning <<- "fixed design and fitted smoothing specification; includes coefficient estimation"
      if (!is.null(family.df)) {
        joint.calibration$family.se <<- family.se
        joint.calibration$studentization <<- fit[[".np.plot.family.scale", exact = TRUE]]
      }
      simultaneous <- cbind(family.se, family.se, deparse.level = 0L) * joint.calibration$critical
      if (identical(plot.errors.type, "all"))
        interval$all.err$simultaneous <- simultaneous
      else
        interval$err <- simultaneous
      interval
          }, unavailable = interval)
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
      allow_asymptotic_quantile = FALSE,
      allow_asymptotic_simultaneous = joint.eligible
    )

    plot.behavior <- normalized.opts$plot.behavior
    # Data-only evaluation does not own the caller's graphics state.
    if (plot.behavior != "data")
      on.exit(.np_plot_restore_par(engine.ctx$oldpar), add = TRUE)
    plot.errors.method <- normalized.opts$plot.errors.method
    # Private to this asymptotic plot; no retained objects or cross-call cache.
    training.cache <- if (identical(plot.errors.method, "asymptotic"))
      new.env(parent = emptyenv()) else NULL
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

    plot.errors = (plot.errors.method != "none")
    first.render <- .np_plot_first_render_state()
    on.exit(.np_plot_activity_end(first.render$activity), add = TRUE)
    if (identical(.np_plot_match_renderer(renderer), "rgl") && coef) {
      .np_plot_validate_renderer_request(
        renderer = renderer,
        route = "npplreg/npplregbw",
        perspective = perspective,
        supported.route = TRUE,
        view = if (missing(view)) "fixed" else view,
        gradients = FALSE,
        coef = coef,
        plot.errors.method = plot.errors.method,
        plot.data.overlay = FALSE,
        plot.behavior = plot.behavior
      )
    }

    if (joint.cv && joint.boot) {
      attr(bws, "np.plot.joint.wild") <- .np_pljoint_wild_setup(fit)
      normal.sd <- identical(plot.errors.type, "pmzsd")
      provenance <- .np_pljoint_tuning_provenance(fit$bws)
      interval.info <- list(coverage.status = if (normal.sd) "normal-SD variability" else "approximate confidence interval",
        tuning.provenance = provenance, target = "fixed-design, fixed-tuning linear response target",
        conditioning = "fixed design and independently fixed tuning", marginal.scale = "HC3 residuals",
        construction = "fixed-tuning wild bootstrap", reference.law = plot.errors.boot.wild,
        draws = plot.errors.boot.num, studentization = if (!normal.sd) "HC3 in each draw",
        calibration = if (normal.sd) "normal-quantile" else "studentized wild bootstrap",
        endpoint.construction = if (normal.sd) "normal-SD variability" else "absolute bootstrap-t quantiles")
      if (!sub.supplied) {
        sub <- "Smoothed fixed-tuning target (wild bootstrap)"
        saved.plot.style$sub <- sub
        sub.supplied <- TRUE
      }
    }
    if (joint.cv && with.errors) {
      provenance <- .np_pljoint_tuning_provenance(fit$bws)
      normal.sd <- identical(plot.errors.type, "pmzsd") || isTRUE(attr(bws, "np.plot.normal.sd"))
      bonferroni <- identical(plot.errors.type, "bonferroni")
      known <- is.null(fit$inference$scale)
      robust <- identical(fit$inference$variance.method, "HC3 residual sandwich")
      if (robust && !coef && !normal.sd)
        stop("HC3 curve errors describe variability; use a studentized Rademacher plot for curve limits", call. = FALSE)
      if (!sub.supplied) {
        sub <- if (normal.sd && (!known || robust)) "Smoothed fixed-tuning target (normal-SD variability)" else
          "Smoothed fixed-tuning target"
        saved.plot.style$sub <- sub
        sub.supplied <- TRUE
      }
      interval.info <- list(
        coverage.status = if (normal.sd && (!known || robust)) "normal-SD variability" else
          if (robust) "approximate confidence interval" else "confidence interval",
        tuning.provenance = provenance, target = fit$inference$target, conditioning = "fixed design and independently fixed tuning",
        marginal.scale = fit$inference$variance.method,
        construction = "joint fixed-tuning linear response",
        calibration = if (joint.request && !known) "finite-grid Student t maximum" else if (joint.request) "finite-grid Gaussian maximum" else if (normal.sd || known) "normal-quantile" else "Student t",
        reference.law = if (normal.sd || known) "Gaussian" else "Student t",
        endpoint.construction = if (joint.request) "within-panel maximum and requested marginal limits" else if (bonferroni) "Bonferroni-adjusted symmetric endpoints" else "marginal symmetric endpoints")
      joint.width <- function(value, se, df)
        .np_pljoint_halfwidth(value, se, if (normal.sd) Inf else df, plot.errors.alpha, bonferroni)
    }
    grid.interval <- function(result, m) {
      if (joint.cv && !joint.request) {
        width <- joint.width(result$mean, result$merr, result$df)
        return(list(err = cbind(width, width, deparse.level = 0L)))
      }
      interval <- .np_plot_asymptotic_error_from_se(se = result$merr, alpha = plot.errors.alpha,
                                                    band.type = plot.errors.type, m = m)
      if (joint.cv && joint.request && !known && plot.errors.type == "all") {
        target.width <- function(adjust) {
          w <- .np_pljoint_halfwidth(result$mean, result$merr, result$df, plot.errors.alpha, adjust)
          cbind(w, w, deparse.level = 0L)
        }
        interval$err <- interval$all.err$pointwise <- target.width(FALSE)
        interval$all.err$bonferroni <- target.width(TRUE)
      }
      joint_update(interval, result)
    }

    evaluate.grid <- function(ex, ez) {
      if (joint.cv) {
        value <- predict(fit, exdat = ex, ezdat = ez)
        if (!with.errors) return(list(mean = value))
        if (joint.request) {
          result <- .np_pljoint_plot_factor(fit, ex, ez)
          result$mean <- value
          return(result)
        }
        err <- .np_pljoint_eval_uncertainty(fit, fit$inference, ex, ez)
        return(list(mean = value, merr = err$se, df = err$df))
      }
      if (identical(plot.errors.method, "asymptotic"))
        return(.np_plot_plreg_asymptotic_fit(bws = bws, xdat = xdat, ydat = ydat, zdat = zdat,
          exdat = ex, ezdat = ez, .np.empty.report = .np.empty.report,
          joint = joint.eligible, .training.cache = training.cache))
      .np_plot_plreg_local_fit(bws = bws, xdat = xdat, ydat = ydat, zdat = zdat,
        exdat = ex, ezdat = ez, .np.empty.report = .np.empty.report, se = plot.behavior != "plot")
    }
    panel.result <- function(result, ex, ez, mean) {
      if (joint.cv) {
        if (with.errors) interval.info$degrees.of.freedom <- result$df
        if (joint.boot) interval.info$resolution <- result$wild.resolution
        return(list(mean = result$mean, evalx = ex, evalz = ez,
                    inference = if (with.errors || joint.boot) interval.info))
      }
      plregression(bws = bws, xcoef = result$xcoef, xcoefvcov = vcov(result),
        xcoeferr = result$xcoeferr, evalx = ex, evalz = ez, mean = mean,
        ntrain = nrow(xdat), trainiseval = FALSE, xtra = rep(NA_real_, 6L))
    }

    if (coef) {
      if (joint.cv) {
        cf <- coef(fit)
        se <- if (with.errors) coef(fit, se = TRUE) else rep.int(NA_real_, length(cf))
        fit.coef <- fit
      } else {
        fit.coef <- if (identical(plot.errors.method, "asymptotic")) {
          npplreg(
            bws = bws,
            txdat = xdat,
            tydat = ydat,
            tzdat = zdat,
            se = TRUE
          )
        } else {
          .np_plot_plreg_local_fit(
            bws = bws,
            xdat = xdat,
            ydat = ydat,
            zdat = zdat,
            .np.empty.report = .np.empty.report,
            se = plot.errors || plot.behavior != "plot"
          )
        }
        cf <- as.double(fit.coef$xcoef)
        se <- as.double(fit.coef$xcoeferr)
      }
      cf.names <- if (!is.null(names(fit.coef$xcoef))) names(fit.coef$xcoef) else bws$xnames
      if (is.null(cf.names) || length(cf.names) != length(cf))
        cf.names <- paste0("x", seq_along(cf))

      width <- if (joint.cv && with.errors) joint.width(cf, se, fit$inference$df) else se
      if (joint.cv && joint.request) {
        uncertainty <- list(mean = cf, merr = se, df = fit$inference$df)
        if (known) {
          uncertainty$.np.plot.influence <- sweep(fit$inference$map, 2L, sqrt(fit$inference$variance), "*")
        } else {
          # Every coefficient direction already belongs to the base contrast projection.
          uncertainty$.np.plot.influence <- fit$inference$map
          uncertainty$.np.plot.family.df <- fit$inference$df
        }
        intervals <- grid.interval(uncertainty, length(cf))
        width <- intervals$err[, 1L]
      }
      if (joint.cv && joint.boot) {
        result <- .np_pljoint_wild_interval(attr(bws, "np.plot.joint.wild"), NULL, NULL, cf,
                    plot.errors.boot.num, plot.errors.boot.wild, plot.errors.type, plot.errors.alpha,
                    "Plot coefficient bootstrap", coefficients = TRUE)
        se <- result$se
        width <- result$boot.err[, 1L]
      }
      draw.errors <- plot.errors && length(se) == length(cf) && all(is.finite(se))
      if (plot.behavior != "data") {
        bp <- barplot(cf,
                      ylim = .np_plot_coefficient_ylim(ylim, cf, if (draw.errors) cf - width,
                                                      if (draw.errors) cf + width),
                      xlim = xlim, sub = sub,
                      names.arg = cf.names,
                      ylab = scalar_default(ylab, "Linear Coefficient"),
                      xlab = scalar_default(xlab, "Regressor"),
                      main = scalar_default(main, ""),
                      col = scalar_default(col, .np_plot_color("component_context")),
                      border = scalar_default(border, par("fg")))
        if (draw.errors) {
          draw.error.bars(as.vector(bp), cf - width, cf + width,
                          lty = par("lty"), col = par("fg"),
                          lwd = .np_plot_lwd("component_context"))
        }
      }

      if (plot.behavior == "plot")
        return(invisible(NULL))

      style <- list(col = col, border = border, main = main, sub = sub, xlab = xlab,
                    ylab = ylab, xlim = xlim, ylim = ylim)
      out <- list(coefficients = cf, coefficient.stderr = se, fit = fit.coef,
                  style = Filter(Negate(is.null), style))
      if (joint.cv && with.errors) {
        out$endpoints <- cbind(cf - width, cf + width)
        if (joint.request) {
          out$band.calibration <- joint.calibration
          out$family.endpoints <- lapply(intervals$all.err,
            function(w) cbind(cf - w[, 1L], cf + w[, 2L]))
        }
        interval.info$degrees.of.freedom <- fit$inference$df
        out$inference <- interval.info
      }
      if (joint.cv && joint.boot) {
        out$endpoints <- cbind(cf - width, cf + width)
        interval.info$resolution <- result$resolution
        out$family.endpoints <- lapply(result$boot.all.err, function(w) cbind(cf - w[,1L], cf + w[,2L]))
        out$inference <- interval.info
      }
      if (joint.cv) attr(out, "np.plot.factor.support") <- .np_pljoint_plot_support(xdat, zdat)
      return(out)
    }

    overlay.ok <- .np_plot_overlay_enabled(
      plot.data.overlay = plot.data.overlay,
      plot.behavior = plot.behavior,
      gradients = FALSE,
      coef = coef,
      plot.data.overlay.missing = missing(plot.data.overlay)
    )
    include.overlay.range <- overlay.ok ||
      (plot.behavior == "data" && isTRUE(plot.data.overlay) && !coef)

    surface.supported <-
      (nxcon + nxord == 1) &&
      (nzcon + nzord == 1) &&
      (nxuno + nzuno == 0) &&
      !any(xor(bws$xdati$iord, bws$xdati$inumord)) &&
      !any(xor(bws$zdati$iord, bws$zdati$inumord))

    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "npplreg/npplregbw",
      perspective = perspective,
      supported.route = surface.supported,
      view = if (missing(view)) "fixed" else view,
      gradients = FALSE,
      coef = coef,
      plot.errors.method = plot.errors.method,
      plot.data.overlay = overlay.ok,
      plot.behavior = plot.behavior,
      allow.plot.errors = TRUE,
      allow.plot.data.overlay = TRUE
    )
    plot.rug <- .np_plot_validate_rug_request(
      plot.rug = plot.rug,
      route = "npplreg/npplregbw",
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

    if (surface.supported && perspective && !gradients){
      .np_plot_progress_plan(1L)

      view = match.arg(view)
      rotate = (view == "rotate")
      
      if (is.ordered(xdat[,1])){
        x1.eval = bws$xdati$all.ulev[[1]]
        x1.neval = length(x1.eval)
      } else {
        x1.neval = neval
        qi = trim.quantiles(xdat[,1], xtrim[1])
        x1.eval = seq(qi[1], qi[2], length.out = x1.neval)
      }

      if (is.ordered(zdat[,1])){
        z1.eval = bws$zdati$all.ulev[[1]]
        z1.neval = length(z1.eval)
      } else {
        z1.neval = neval
        qi = trim.quantiles(zdat[,1], ztrim[1])
        z1.eval = seq(qi[1], qi[2], length.out = z1.neval)
      }

      x.eval <- expand.grid(x1.eval, z1.eval)

      if (bws$xdati$iord[1])
        x1.eval <- (bws$xdati$all.dlev[[1]])[as.integer(x1.eval)]
      
      if (bws$zdati$iord[1])
        z1.eval <- (bws$zdati$all.dlev[[1]])[as.integer(z1.eval)]

      tobj <- evaluate.grid(
        x.eval[,1, drop = FALSE],
        x.eval[,2, drop = FALSE])

      terr = matrix(data = NA, nrow = nrow(x.eval), ncol = 3)
      lerr.all <- NULL
      herr.all <- NULL
      
      treg = matrix(data = tobj$mean,
        nrow = x1.neval, ncol = z1.neval, byrow = FALSE)

      if (plot.errors.method == "asymptotic") {
        terr.obj <- grid.interval(tobj, nrow(x.eval))
        terr[,1:2] <- terr.obj$err
        terr.all <- terr.obj$all.err
        lerr = matrix(data = tobj$mean - terr[,1],
          nrow = x1.neval, ncol = z1.neval, byrow = FALSE)
        herr = matrix(data = tobj$mean + terr[,2],
          nrow = x1.neval, ncol = z1.neval, byrow = FALSE)
        if (plot.errors.type == "all" && !is.null(terr.all)) {
          lerr.all <- lapply(terr.all, function(te)
            matrix(data = tobj$mean - te[,1], nrow = x1.neval, ncol = z1.neval, byrow = FALSE))
          herr.all <- lapply(terr.all, function(te)
            matrix(data = tobj$mean + te[,2], nrow = x1.neval, ncol = z1.neval, byrow = FALSE))
        }

      } else if (plot.errors.method == "bootstrap"){
        terr.obj <- compute.bootstrap.errors(
          .ordinary.sd = .ordinary.sd,
          xdat = xdat, ydat = ydat, zdat = zdat,
          exdat = x.eval[,1, drop = FALSE], ezdat = x.eval[,2, drop = FALSE],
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
          bws = bws)
        terr <- terr.obj[["boot.err"]]
        terr.all <- terr.obj[["boot.all.err"]]
        if (joint.cv && joint.boot) tobj$wild.resolution <- terr.obj$resolution

        pc = (.np_plot_center_is_bias_corrected(plot.errors.center))
        center.val <- if(pc) terr[,3] else {tobj$mean}

        lerr = matrix(data = center.val - terr[,1],
          nrow = x1.neval, ncol = z1.neval, byrow = FALSE)

        herr = matrix(data = center.val + terr[,2],
          nrow = x1.neval, ncol = z1.neval, byrow = FALSE)
        if (plot.errors.type == "all" && !is.null(terr.all)) {
          lerr.all <- lapply(terr.all, function(te)
            matrix(data = center.val - te[,1], nrow = x1.neval, ncol = z1.neval, byrow = FALSE))
          herr.all <- lapply(terr.all, function(te)
            matrix(data = center.val + te[,2], nrow = x1.neval, ncol = z1.neval, byrow = FALSE))
        }

      }
      
      if (is.null(zlim)) {
        if (joint.cv && !any(is.finite(treg)) &&
            !(plot.errors && (any(is.finite(lerr)) || any(is.finite(herr))))) {
          if (plot.behavior != "data" && !overlay.ok)
            stop("joint CV surface has no finite values to display", call. = FALSE)
        } else if (plot.errors) {
          zlim <- .np_plot_all_surface_range(treg, lerr, herr, lerr.all, herr.all)
        } else {
          zlim <- .np_plot_finite_range(treg)
        }
        if (include.overlay.range)
          zlim <- .np_plot_overlay_range(zlim, ydat)
      }
        
      if (plot.behavior != "plot"){
        r1 = panel.result(tobj,
            stats::setNames(x.eval[,1, drop = FALSE], names(xdat)),
            stats::setNames(x.eval[,2, drop = FALSE], names(zdat)), tobj$mean)

        r1$merr = NA
        if (identical(plot.errors.method, "asymptotic"))
          r1[[".plot_std_error"]] <- tobj$merr
        if (plot.errors && identical(plot.errors.type, "all"))
          r1[[".plot_band_widths"]] <- terr.all
        if (panel.inference) r1$inference <- terr.obj[["inference"]]
        r1[[".plot_rows"]] <- list(estimate = tobj$mean,
          corrected = terr[, 3L], widths = terr[, 1:2, drop = FALSE])
        r1$bias = NA
        r1$bias.corrected = NA

        if (plot.errors)
          r1$merr = terr[,1:2]
        
        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          r1 <- .np_plot_add_bias_fields(r1, tobj$mean, terr[,3])

        if (joint.request)
          r1 <- .np_plot_joint_band_fields(r1, joint.calibration,
            if (identical(plot.errors.type, "all")) terr.all else NULL)
        if (plot.behavior == "data")
          return(publish.plot(list(r1 = r1)))

      }

      xlab.val <- scalar_default(xlab, gen.label(names(xdat)[1], "X1"))
      ylab.val <- scalar_default(ylab, gen.label(names(zdat)[1], "Z1"))
      zlab.val <- scalar_default(zlab, response.axis.label)

      if (identical(renderer, "rgl")) {
        rgl.view <- .np_plot_rgl_view_angles(theta = theta, phi = phi)
        main.val <- if (!is.null(main)) main else NULL
        overlay.x1 <- xdat[,1]
        if (is.factor(overlay.x1) || is.ordered(overlay.x1))
          overlay.x1 <- (bws$xdati$all.dlev[[1]])[as.integer(overlay.x1)]
        overlay.x2 <- zdat[,1]
        if (is.factor(overlay.x2) || is.ordered(overlay.x2))
          overlay.x2 <- (bws$zdati$all.dlev[[1]])[as.integer(overlay.x2)]
        .np_plot_first_render_begin(first.render)
        rgl.out <- .np_plot_render_surface_rgl(
          automatic.limits = .np_plot_rgl_automatic_limits(saved.plot.style),
          xlim = xlim, ylim = ylim,
          x = x1.eval,
          y = z1.eval,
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
                y = z1.eval,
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

      main.val <- if (!is.null(main)) main else NULL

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
      if (is.factor(overlay.x1) || is.ordered(overlay.x1))
        overlay.x1 <- (bws$xdati$all.dlev[[1]])[as.integer(overlay.x1)]
      overlay.x2 <- zdat[,1]
      if (is.factor(overlay.x2) || is.ordered(overlay.x2))
        overlay.x2 <- (bws$zdati$all.dlev[[1]])[as.integer(overlay.x2)]
      
      ##for (j in 0:((50 %/% dphi - 1)*rotate)*dphi+phi){
        for (frame.idx in seq_along(frame.theta)){
          i <- frame.theta[[frame.idx]]
          .np_plot_first_render_begin(first.render)
          persp.args <- list(x = x1.eval,
                             y = z1.eval,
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
                             xlab = xlab.val,
                             ylab = ylab.val,
                             zlab = zlab.val,
                             theta = i,
                             phi = phi,
                             main = main.val)
          if (!is.null(sub)) persp.args$sub <- sub
          persp.args <- .np_plot_merge_user_args(persp.args, persp.user.args)
          persp.args <- .np_plot_apply_limits(persp.args, xlim, ylim)
          persp.mat <- .np_plot_render_surface_base_frame(
            persp.args = persp.args,
            xlim = range(x1.eval, finite = TRUE),
            ylim = range(z1.eval, finite = TRUE),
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
              y = z1.eval,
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
                continuous = isTRUE(nxcon == 1L && nzcon == 1L),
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
      plot.layout <- .np_plot_layout_begin(
        plot.behavior = plot.behavior,
        plot.par.mfrow = plot.par.mfrow,
        mfrow = n2mfrow(bws$xndim + bws$zndim)
      )
      .np_plot_progress_plan(bws$xndim + bws$zndim)

      x.ev = xdat[1,,drop = FALSE]
      z.ev = zdat[1,,drop = FALSE]

      for (i in seq_len(bws$xndim))
        x.ev[1,i] = uocquantile(xdat[,i], prob=xq[i])

      for (i in seq_len(bws$zndim))
        z.ev[1,i] = uocquantile(zdat[,i], prob=zq[i])


      maxneval = max(c(sapply(xdat,nlevels), sapply(zdat,nlevels), neval))

      ## Preserve original data types (e.g., factors) for evaluation data
      exdat = xdat[rep(1, maxneval), , drop = FALSE]
      ezdat = zdat[rep(1, maxneval), , drop = FALSE]

      for (i in seq_len(bws$xndim))
        exdat[,i] = x.ev[1,i]

      for (i in seq_len(bws$zndim))
        ezdat[,i] = z.ev[1,i]

      if (common.scale){
        data.eval = matrix(data = NA, nrow = maxneval,
          ncol = (bws$xndim + bws$zndim))
        
        data.err = matrix(data = NA, nrow = maxneval,
          ncol = 3*(bws$xndim + bws$zndim))
        data.err.all = vector("list", bws$xndim + bws$zndim)

        allei = as.data.frame(matrix(data = NA, nrow = maxneval,
          ncol = bws$xndim + bws$zndim))

        all.bxp = list()
      }

      all.isFactor = c(vapply(xdat, is.factor, logical(1)), vapply(zdat, is.factor, logical(1)))

      plot.out = list()

      temp.err = matrix(data = NA, nrow = maxneval, ncol = 3)
      temp.mean = replicate(maxneval, NA)

      ## plotting expressions
      
      plot.bootstrap = plot.errors.method == "bootstrap"

      plotOnEstimate = (plot.errors.center == "estimate")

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


        tobj <- evaluate.grid(
          subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
          ezdat[seq_len(xi.neval),, drop = FALSE])

        temp.mean[seq_len(xi.neval)] = tobj$mean

        if (plot.errors){
          if (plot.errors.method == "asymptotic") {
            asym.obj <- grid.interval(tobj, xi.neval)
            temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
            temp.all.err <- asym.obj$all.err
          } else if (plot.errors.method == "bootstrap"){
            temp.boot <- compute.bootstrap.errors(
                      .ordinary.sd = .ordinary.sd,
                      xdat = xdat,
                      ydat = ydat,
                      zdat = zdat,
                      exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                      ezdat = ezdat[seq_len(xi.neval),, drop = FALSE],
                      gradients = gradients,
                      slice.index = plot.index,
                      progress.target = .np_plot_scoef_bootstrap_target_label(
                        bws = bws,
                        slice.index = plot.index
                      ),
                      plot.errors.boot.method = plot.errors.boot.method,
                      t0.override = as.vector(tobj$mean),
                      plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                      plot.errors.boot.wild = plot.errors.boot.wild,
                      plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                      plot.errors.boot.num = plot.errors.boot.num,
                      plot.errors.center = plot.errors.center,
                      plot.errors.type = plot.errors.type,
                      plot.errors.alpha = plot.errors.alpha,
                      bws = bws)
            temp.err[seq_len(xi.neval),] <- temp.boot[["boot.err"]]
            temp.all.err <- temp.boot[["boot.all.err"]]
            if (joint.cv && joint.boot) tobj$wild.resolution <- temp.boot$resolution
            if (panel.inference) component.inference <- temp.boot[["inference"]]
            temp.boot <- temp.boot[["bxp"]]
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
          plot.args$ylab <- scalar_default(ylab, response.axis.label)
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
              ok.line <- is.finite(ei)
              if (!joint.cv) ok.line <- ok.line & is.finite(temp.mean)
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
                center = if (plotOnEstimate) temp.mean else temp.err[,3],
                all.err = temp.all.err,
                plot.errors.method = plot.errors.method,
                xi.factor = xi.factor,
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
                lty = if (xi.factor) 1 else 2,
                annotation = panel.annotation
              )
              do.call(draw.errors, draw.args)
            }

          }
        }

        if (plot.behavior != "plot") {
          plot.out[plot.index] = NA
          if (gradients){
          } else {
            plot.out[[plot.index]] =
              panel.result(tobj,
            subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
            ezdat[seq_len(xi.neval),, drop = FALSE], na.omit(temp.mean))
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
            if (panel.inference) plot.out[[plot.index]]$inference <- component.inference
            plot.out[[plot.index]][[".plot_rows"]] <- list(estimate = temp.mean[seq_len(xi.neval)],
              corrected = temp.err[seq_len(xi.neval), 3L],
              widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
            if (identical(plot.errors.method, "asymptotic"))
              plot.out[[plot.index]][[".plot_std_error"]] <- tobj$merr
            if (identical(plot.errors.type, "all"))
              plot.out[[plot.index]][[".plot_band_widths"]] <- temp.all.err
            if (joint.request)
              plot.out[[plot.index]] <- .np_plot_joint_band_fields(
                plot.out[[plot.index]], joint.calibration,
                if (identical(plot.errors.type, "all")) temp.all.err else NULL)
          }
        }
      }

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

        tobj <- evaluate.grid(
          exdat[seq_len(xi.neval),, drop = FALSE],
          subcol(ezdat,ei,i)[seq_len(xi.neval),, drop = FALSE])

        temp.mean[seq_len(xi.neval)] = tobj$mean

        if (plot.errors){
          if (plot.errors.method == "asymptotic") {
            asym.obj <- grid.interval(tobj, xi.neval)
            temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
            temp.all.err <- asym.obj$all.err
          } else if (plot.errors.method == "bootstrap"){
            temp.boot <- compute.bootstrap.errors(
                      .ordinary.sd = .ordinary.sd,
                      xdat = xdat,
                      ydat = ydat,
                      zdat = zdat,
                      exdat = exdat[seq_len(xi.neval),, drop = FALSE],
                      ezdat = subcol(ezdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                      gradients = gradients,
                      slice.index = plot.index,
                      progress.target = .np_plot_scoef_bootstrap_target_label(
                        bws = bws,
                        slice.index = plot.index
                      ),
                      plot.errors.boot.method = plot.errors.boot.method,
                      t0.override = as.vector(tobj$mean),
                      plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                      plot.errors.boot.wild = plot.errors.boot.wild,
                      plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                      plot.errors.boot.num = plot.errors.boot.num,
                      plot.errors.center = plot.errors.center,
                      plot.errors.type = plot.errors.type,
                      plot.errors.alpha = plot.errors.alpha,
                      bws = bws)
            temp.err[seq_len(xi.neval),] <- temp.boot[["boot.err"]]
            temp.all.err <- temp.boot[["boot.all.err"]]
            if (joint.cv && joint.boot) tobj$wild.resolution <- temp.boot$resolution
            if (panel.inference) component.inference <- temp.boot[["inference"]]
            temp.boot <- temp.boot[["bxp"]]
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
          if (plot.errors)
            plot.args$ylim <- if (joint.request && identical(plot.errors.type, "simultaneous"))
              .np_plot_joint_panel_range(temp.mean, temp.err, plotOnEstimate)
            else .np_plot_panel_error_range(temp.mean, temp.err, temp.all.err,
                plot.errors.type, plotOnEstimate)
          plot.args$ylim <- .np_plot_resolve_requested_ylim(plot.args$ylim, ylim)
          plot.args$xlab <- scalar_default(if (xOrZ == "x") xlab else zlab,
                                      gen.label(if (xOrZ == "x") bws$xnames[i] else bws$znames[i],
                                      paste(toupper(xOrZ), i, sep = "")))
          plot.args$ylab <- scalar_default(ylab, response.axis.label)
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
              ok.line <- is.finite(ei)
              if (!joint.cv) ok.line <- ok.line & is.finite(temp.mean)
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
                center = if (plotOnEstimate) temp.mean else temp.err[,3],
                all.err = temp.all.err,
                plot.errors.method = plot.errors.method,
                xi.factor = xi.factor,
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
                lty = if (xi.factor) 1 else 2,
                annotation = panel.annotation
              )
              do.call(draw.errors, draw.args)
            }

          }
        }

        
        if (plot.behavior != "plot") {
          plot.out[plot.index] = NA
          if (gradients){
          } else {
            plot.out[[plot.index]] =
              panel.result(tobj,
            exdat[seq_len(xi.neval),, drop = FALSE],
            subcol(ezdat,ei,i)[seq_len(xi.neval),, drop = FALSE], na.omit(temp.mean))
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
            if (panel.inference) plot.out[[plot.index]]$inference <- component.inference
            plot.out[[plot.index]][[".plot_rows"]] <- list(estimate = temp.mean[seq_len(xi.neval)],
              corrected = temp.err[seq_len(xi.neval), 3L],
              widths = temp.err[seq_len(xi.neval), 1:2, drop = FALSE])
            if (identical(plot.errors.method, "asymptotic"))
              plot.out[[plot.index]][[".plot_std_error"]] <- tobj$merr
            if (identical(plot.errors.type, "all"))
              plot.out[[plot.index]][[".plot_band_widths"]] <- temp.all.err
            if (joint.request)
              plot.out[[plot.index]] <- .np_plot_joint_band_fields(
                plot.out[[plot.index]], joint.calibration,
                if (identical(plot.errors.type, "all")) temp.all.err else NULL)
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
          plot.args$ylab <- scalar_default(ylab, response.axis.label)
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
              ok.line <- is.finite(allei[,plot.index])
              if (!joint.cv) ok.line <- ok.line & is.finite(data.eval[,plot.index])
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
                center = if (plotOnEstimate)
                  data.eval[,plot.index]
                else
                  data.err[,3*plot.index],
                all.err = data.err.all[[plot.index]],
                plot.errors.method = plot.errors.method,
                xi.factor = xi.factor,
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
                lty = if (xi.factor) 1 else 2,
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
          if (gradients){ }
          else
            paste("plr", seq_len(bws$xndim + bws$zndim), sep = "")
        
        return(publish.plot(plot.out))
      }
    }
  }
