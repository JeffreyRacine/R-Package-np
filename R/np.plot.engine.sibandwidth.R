.np_plot_sibandwidth_engine <-
  function(bws,
           xdat,
           ydat,
           data = NULL,
           common.scale = TRUE,
           gradients = FALSE,
           main = NULL,
           type = NULL,
           cex.axis = NULL,
           cex.lab = NULL,
           cex.main = NULL,
           cex.sub = NULL,
           col = NULL,
           ylab = NULL,
           xlab = NULL,
           sub = NULL,
           ylim = NULL,
           xlim = NULL,
           lty = NULL,
           lwd = NULL,
           plot.behavior = c("plot","plot-data","data"),
           neval = 50,
           xtrim = NULL,
           xq = NULL,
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
           plot.errors.bar.num = NULL,
           plot.par.mfrow = TRUE,
           plot.data.overlay = TRUE,
           plot.rug = FALSE,
           ...,
           random.seed, .np.empty.report = NULL, gaussian.draws = 9999L, .np.structural.training = NULL, .ordinary.sd = FALSE,
           .np.index.pilot = FALSE){

    if (.np_data_formal_supplied(sys.call(), sys.function()))
      .np_plot_data_error()

    if (!is.null(xq))
      stop("grid.control$xq is not applicable to a single-index plot", call. = FALSE)
    if (!is.null(xtrim))
      xtrim <- .np_plot_conmode_resolve_xtrim(xtrim)

    saved.plot.style <- list(xlab = xlab, ylab = ylab,
        main = main, sub = sub, xlim = xlim, ylim = ylim, col = col,
        lty = lty, lwd = lwd, type = type)
    saved.common.ylim <- NULL
    publish.plot <- function(value) .np_plot_data_publish_display(value,
      coordinates = data.frame(index = train.index), roles = "index", response = ydat,
      overlay = isTRUE(plot.data.overlay) && !gradients, rug = plot.rug,
      resampling = if (plot.errors.method == "bootstrap")
        list(law = plot.errors.boot.method,
             block_length = if (plot.errors.boot.method %in% c("fixed", "geom")) plot.errors.boot.blocklen,
             wild_multiplier = if (plot.errors.boot.method == "wild") plot.errors.boot.wild),
      common_ylim = saved.common.ylim, legend = plot.legend,
      axes = list(index = index.axis.label), value_label = response.axis.label,
      caption = .np_plot_saved_band_caption(plot.errors.method, plot.errors.type, index.label, sub.supplied),
      style = utils::modifyList(plot.user.args, saved.plot.style),
      points_args = points.user.args, boxplot = FALSE,
      interval_style = if (identical(plot.errors.style, "bar"))
        list(style = "bar", bar = plot.errors.bar, bar_num = plot.errors.bar.num)
      else list())

    sub.supplied <- !missing(sub)
    index.label <- if (.ordinary.sd) "ordinary-bootstrap-sd"
    mark.ordinary <- function(cnd) index.label <<- "ordinary-spread"

    dots <- list(...)
    .np_singleindex_reject_higher_gradient_order(
      dots,
      where = "plot.sibandwidth"
    )
    engine.ctx <- .np_plot_engine_begin(plot.par.mfrow = plot.par.mfrow)
    plot.par.mfrow <- engine.ctx$plot.par.mfrow

    miss.xy = c(missing(xdat),missing(ydat))
    if (all(miss.xy) && !is.null(bws[["index.design", exact = TRUE]]) &&
        all(c("xdat", "ydat") %in% names(bws$call))) {
      xdat <- toFrame(.np_eval_bws_call_arg(bws, "xdat"))
      ydat <- .np_eval_bws_call_arg(bws, "ydat")
      miss.xy <- c(FALSE, FALSE)
    }
    xy <- .np_plot_resolve_xydat(bws = bws, xdat = xdat, ydat = ydat, miss.xy = miss.xy)
    xdat <- xy$xdat
    ydat <- xy$ydat
    if (!is.null(bws[["index.design", exact = TRUE]]))
      xdat <- .np_index_design_apply(bws[["index.design", exact = TRUE]], xdat)
    if (!is.null(.np.structural.training)) {
      .np.structural.training$x <- xdat
      .np.structural.training$y <- ydat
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
    joint.calibration <- NULL
    if (joint.request) {
      if (isTRUE(.npRmpi_autodispatch_called_from_bcast()))
        stop("asymptotic joint bands require coordinator context in an active session or attach pool; they cannot run inside mpi.bcast.cmd(...)",
             call. = FALSE)
      gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
      joint.eligible <- bws[["type", exact = TRUE]] %in% c("fixed", "generalized_nn", "adaptive_nn") &&
        .np_index_kernel(bws) %in% c("gaussian", "epanechnikov") &&
        identical(as.integer(bws$ckerorder), 2L)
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

    plot.errors = (plot.errors.method != "none")
    first.render <- .np_plot_first_render_state()
    on.exit(.np_plot_activity_end(first.render$activity), add = TRUE)
    overlay.ok <- .np_plot_overlay_enabled(
      plot.data.overlay = plot.data.overlay,
      plot.behavior = plot.behavior,
      gradients = gradients,
      plot.data.overlay.missing = missing(plot.data.overlay)
    )
    plot.rug <- .np_plot_validate_rug_request(
      plot.rug = plot.rug,
      route = "plot.sibandwidth()",
      supported.route = TRUE,
      renderer = "base",
      reason = "supported base plot routes"
    )

    plot.layout <- .np_plot_layout_begin(
      plot.behavior = plot.behavior,
      plot.par.mfrow = plot.par.mfrow,
      mfrow = if (gradients) n2mfrow(bws$ndim) else c(1, 1)
    )

    plot.out = list()
    .np_plot_progress_plan(1L)

    scalar_default <- .np_plot_scalar_default

    index.axis.label <- "Index, X' beta"
    response.axis.label <- .np_plot_resolve_axis_label(
      bws$ynames,
      "Conditional Mean"
    )

    plot.legend <- if (!is.null(dots$legend)) dots$legend else TRUE
    plot.user.args <- .np_plot_user_args(dots, "plot")
    points.user.args <- .np_plot_user_args(dots, "points")
    bxp.user.args <- .np_plot_user_args(dots, "bxp")
    if (!is.null(dots$cex) && is.null(points.user.args$cex))
      points.user.args$cex <- dots$cex
    overlay.points.args <- points.user.args
    bxp.args <- bxp.user.args
    if (!is.null(col)) bxp.args$col <- col
    if (!is.null(lty)) bxp.args$lty <- lty
    if (!is.null(lwd)) bxp.args$lwd <- lwd

    make_singleindex_payload <- function(index,
                                         mean,
                                         grad = NA,
                                         gradients.flag = FALSE,
                                         trainiseval = FALSE) {
      do.call(singleindex, list(
        bws = bws,
        index = index,
        mean = mean,
        grad = grad,
        ntrain = nrow(xdat),
        trainiseval = trainiseval,
        gradients = gradients.flag
      ))
    }

    xdat <- toFrame(xdat)
    neval <- .np_plot_validate_neval(neval, where = "plot.sibandwidth")
    eval.info <- .np_plot_singleindex_eval_grid(
      bws = bws,
      xdat = xdat,
      neval = neval,
      trim = 0.0,
      where = "plot.sibandwidth",
      probs = xtrim
    )
    maxneval <- nrow(eval.info$idx.eval)

    if (is.null(plot.errors.bar.num))
      plot.errors.bar.num = min(maxneval, 25L)

    if (identical(plot.errors.method, "asymptotic")) {
      tobj <- .np_plot_singleindex_asymptotic_eval(
        bws = bws,
        txdat = xdat,
        tydat = ydat,
        gradients = gradients,
        index.eval = eval.info$index.eval,
        .np.empty.report = .np.empty.report
      )
    } else {
      tobj <- .np_plot_singleindex_local_eval(
        bws = bws,
        idx.train = eval.info$idx.train,
        idx.eval = eval.info$idx.eval,
        ydat = ydat,
        gradients = gradients,
        .np.empty.report = .np.empty.report
      )
    }
    
    temp.err = matrix(data = NA, nrow = maxneval, ncol = 3)
    temp.mean = rep(NA_real_, maxneval)
    temp.all.err <- NULL
    

    temp.mean[] = if(gradients) tobj$grad.index else tobj$mean

    if (plot.errors){
      if (plot.errors.method == "asymptotic") {
        asym.obj <- .np_plot_asymptotic_error_from_se(
          se = if (gradients) tobj$gerr.index else tobj$merr,
          alpha = plot.errors.alpha,
          band.type = plot.errors.type,
          m = maxneval
        )
        if (joint.eligible) {
          .np_plot_joint_try({
          target.se <- if (gradients) tobj$gerr.index else tobj$merr
          target.value <- if (gradients) tobj$grad.index else tobj$mean
          if (any(!is.finite(target.se)) || any(!is.finite(target.value)))
            .np_plot_joint_unavailable("joint variability bands require identified finite uncertainty at every grid point",
                 call. = FALSE)
          rbw <- .np_indexhat_rbw(bws, eval.info$idx.train)
          joint <- .np_plot_activity_run("Computing joint single-index plot covariance",
            .np_plot_regression_joint_covariance(rbw, eval.info$idx.train,
              .np_hat_response(ydat, bws[["ydati", exact = TRUE]]), eval.info$idx.eval,
              deriv = if (gradients) 1L else NULL))
          if (gradients && any(abs(joint$estimate - target.value) >
                               1e-9 * pmax(1, abs(target.value))))
            .np_plot_joint_unavailable("joint influence map does not reproduce the single-index derivative",
                 call. = FALSE)
          if (any(abs(sqrt(diag(joint$covariance)) - target.se) >
                  1e-9 * pmax(1, abs(target.se))))
            .np_plot_joint_unavailable("joint covariance does not reproduce the single-index standard errors",
                 call. = FALSE)
          joint.calibration <- .np_plot_activity_run("Calibrating Gaussian plot maximum",
            .np_plot_gaussian_calibrate(joint$covariance,
              alpha = plot.errors.alpha, draws = gaussian.draws))
          joint.calibration$conditioning <- "fitted index coefficients and smoothing specification"
          simultaneous <- cbind(target.se, target.se, deparse.level = 0L) * joint.calibration$critical
          if (identical(plot.errors.type, "all"))
            asym.obj$all.err$simultaneous <- simultaneous
          else
            asym.obj$err <- simultaneous
          })
        }
        temp.err[,1:2] <- asym.obj$err
        temp.all.err <- asym.obj$all.err
      } else if (plot.errors.method == "bootstrap") {
        temp.boot.raw <- withCallingHandlers(compute.bootstrap.errors(
                  .ordinary.sd = .ordinary.sd,
                  .np.index.pilot = .np.index.pilot,
                  xdat = xdat, ydat = ydat,
                  gradients = gradients,
                  plot.errors.boot.method = plot.errors.boot.method,
                  plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
                  plot.errors.boot.wild = plot.errors.boot.wild,
                  plot.errors.boot.blocklen = plot.errors.boot.blocklen,
                  plot.errors.boot.num = plot.errors.boot.num,
                  plot.errors.center = plot.errors.center,
                  plot.errors.type = plot.errors.type,
                  plot.errors.alpha = plot.errors.alpha,
                  idx.eval = eval.info$idx.eval,
                  bws = bws), np_ordinary_spread = mark.ordinary)
        if (.np.index.pilot && identical(temp.boot.raw[["inference"]][["construction"]],
                                        "index-polynomial-wild"))
          index.label <- "index-polynomial-wild"
        if (identical(temp.boot.raw[["inference"]][["construction"]], "joint-wild-pilot"))
          index.label <- "joint-wild-pilot"
        temp.err[,] <- temp.boot.raw[["boot.err"]]
        temp.all.err <- temp.boot.raw[["boot.all.err"]]
      }
    }

    i.sort = sort(tobj$index, index.return=TRUE)$ix
    train.index <- as.numeric(as.matrix(xdat) %*% as.numeric(bws$beta))

    finite_range <- function(...) {
      vals <- unlist(list(...), use.names = FALSE)
      vals <- vals[is.finite(vals)]
      if (!length(vals))
        return(c(NA_real_, NA_real_))
      range(vals)
    }

    singleindex_level_range <- function() {
      if (plot.errors && plot.errors.type == "all") {
        center <- if (plot.errors.center == "estimate") temp.mean else temp.err[, 3L]
        yr <- compute.all.error.range(center, temp.all.err)
        vals <- c(yr, temp.mean)
        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          vals <- c(vals, temp.err[, 3L])
        out <- finite_range(vals)
      } else if (plot.errors) {
        vals <- c(temp.mean,
                  temp.mean + temp.err[, 2L],
                  temp.mean - temp.err[, 1L])
        if (.np_plot_center_is_bias_corrected(plot.errors.center)) {
          vals <- c(vals,
                    temp.err[, 3L],
                    temp.err[, 3L] + temp.err[, 2L],
                    temp.err[, 3L] - temp.err[, 1L])
        }
        out <- finite_range(vals)
      } else {
        out <- finite_range(temp.mean)
      }
      if (overlay.ok) {
        overlay.range <- .np_plot_overlay_range(out, ydat)
        out <- overlay.range
      }
      out
    }

    singleindex_gradient_errors <- function(err, beta.i, idx) {
      if (is.null(err)) return(NULL)
      # A negative index coefficient reverses the endpoints of asymmetric
      # bootstrap intervals, so lower and upper widths exchange roles.
      columns <- if (beta.i < 0) c(2L, 1L) else c(1L, 2L)
      out <- abs(beta.i) * err[idx, columns, drop = FALSE]
      colnames(out) <- colnames(err)
      out
    }

    singleindex_gradient_component_range <- function(beta.i, idx = seq_along(temp.mean)) {
      estimate.i <- beta.i * temp.mean[idx]
      if (plot.errors && plot.errors.type == "all" && !is.null(temp.all.err)) {
        center.base <- if (plot.errors.center == "estimate") temp.mean[idx] else temp.err[idx, 3L]
        center.i <- beta.i * center.base
        scaled.all.err <- lapply(temp.all.err, function(err) {
          singleindex_gradient_errors(err, beta.i, idx)
        })
        yr <- compute.all.error.range(center.i, scaled.all.err)
        vals <- c(estimate.i, yr)
        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          vals <- c(vals, center.i)
        finite_range(vals)
      } else if (plot.errors) {
        center.base <- if (plot.errors.center == "estimate") temp.mean[idx] else temp.err[idx, 3L]
        lo.i <- beta.i * (center.base - temp.err[idx, 1L])
        hi.i <- beta.i * (center.base + temp.err[idx, 2L])
        vals <- c(estimate.i, pmin(lo.i, hi.i), pmax(lo.i, hi.i))
        if (.np_plot_center_is_bias_corrected(plot.errors.center))
          vals <- c(vals, beta.i * temp.err[idx, 3L])
        finite_range(vals)
      } else {
        finite_range(estimate.i)
      }
    }

    singleindex_gradient_common_range <- function() {
      ranges <- lapply(seq_len(ncol(xdat)), function(j) {
        singleindex_gradient_component_range(bws$beta[j])
      })
      finite_range(ranges)
    }

    if (!gradients){
      if(!is.null(ylim)){
        ymin = ylim[1]
        ymax = ylim[2]
      } else {
        yr <- singleindex_level_range()
        ymin <- yr[1L]
        ymax <- yr[2L]
      }


      if (plot.behavior != "data"){      
        plot.layout <- .np_plot_layout_activate(plot.layout)
        .np_plot_variability_panel_begin(engine.ctx$annotation)
        if (plot.errors){
          plot.args <- list(x = tobj$index[i.sort],
                            y = temp.mean[i.sort],
                            ylim = if (!is.null(ylim)) ylim else c(ymin, ymax),
                            xlim = xlim,
                            cex.axis = scalar_default(cex.axis, par()$cex.axis),
                            cex.lab =  scalar_default(cex.lab, par()$cex.lab),
                            cex.main = scalar_default(cex.main, par()$cex.main),
                            cex.sub = scalar_default(cex.sub, par()$cex.sub),
                            xlab = scalar_default(xlab, index.axis.label),
                            ylab = scalar_default(ylab, response.axis.label),
                            type = scalar_default(type, "l"),
                            lty = scalar_default(lty, par()$lty),
                            col = scalar_default(col, par()$col),
                            main = main,
                            sub = sub,
                            lwd = scalar_default(lwd, par()$lwd))
          plot.args <- .np_plot_merge_user_args(plot.args, plot.user.args)
          if (plot.errors && identical(plot.errors.style, "band") &&
              .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, index.label)) {
            width <- if (plot.errors.type == "all") temp.all.err[["simultaneous"]] else temp.err
            if (!is.null(width)) plot.args <- .np_plot_ribbon_layer(plot.args, plot.args$x,
              temp.err[i.sort, 3L] - width[i.sort, 1L], temp.err[i.sort, 3L] + width[i.sort, 2L])
          }
          .np_plot_first_render_begin(first.render)
          do.call(plot, .np_plot_literal_labels(plot.args))
          .np_plot_first_render_end(first.render)
          if (overlay.ok)
            do.call(.np_plot_overlay_points_1d,
                    c(list(x = train.index, y = ydat), overlay.points.args))
          if (plot.rug)
            .np_plot_draw_rug_1d(train.index)
          panel.annotation <- .np_plot_variability_annotation_spec(
            construction = index.label,
            plot.errors.method = plot.errors.method,
            plot.errors.type = plot.errors.type,
            plot.errors.alpha = plot.errors.alpha,
            plot.errors.center = plot.errors.center,
            sub.supplied = sub.supplied,
            plot.args = plot.args,
            context = engine.ctx$annotation
          )
          if (plot.errors.type == "all") {
            sorted.all.err <- lapply(temp.all.err, function(err) {
              if (is.null(err)) return(NULL)
              err[i.sort,,drop = FALSE]
            })
            draw.all.error.types(
              ribbon = .np_plot_ribbon_fill(plot.args),
              ex = tobj$index[i.sort],
              center = if (plot.errors.center == "estimate") temp.mean[i.sort] else temp.err[i.sort,3],
              all.err = sorted.all.err,
              plot.errors.method = plot.errors.method,
              plot.errors.style = plot.errors.style,
              plot.errors.bar = plot.errors.bar,
              plot.errors.bar.num = plot.errors.bar.num,
              lty = .np_plot_lty("interval"),
              legend = plot.legend,
              annotation = panel.annotation)
          } else if (plot.errors.center == "estimate") {
            draw.errors(ex = tobj$index[i.sort],
                        ely = temp.mean[i.sort] - temp.err[i.sort,1],
                        ehy = temp.mean[i.sort] + temp.err[i.sort,2],
                        plot.errors.style = plot.errors.style,
                        plot.errors.bar = plot.errors.bar,
                        plot.errors.bar.num = plot.errors.bar.num,
                        lty = .np_plot_lty("interval"),
                        annotation = panel.annotation)
          } else if (.np_plot_center_is_bias_corrected(plot.errors.center)) {
            lines(na.omit(tobj$index[i.sort]), na.omit(temp.err[i.sort,3]), lty = .np_plot_lty("center"))
            draw.errors(ex = tobj$index[i.sort],
                        ely = temp.err[i.sort,3] - temp.err[i.sort,1],
                        ehy = temp.err[i.sort,3] + temp.err[i.sort,2],
                        plot.errors.style  = plot.errors.style,
                        plot.errors.bar = plot.errors.bar,
                        plot.errors.bar.num = plot.errors.bar.num,
                        lty = .np_plot_lty("interval"),
                        annotation = panel.annotation)
            .np_plot_draw_bias_center_legend(
              ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
              legend = plot.legend,
              estimate.col = scalar_default(col, par()$col),
              estimate.lty = scalar_default(lty, par()$lty),
              estimate.lwd = scalar_default(lwd, par()$lwd),
              center.col = scalar_default(col, par()$col),
              center.lwd = scalar_default(lwd, par()$lwd)
            )
          }
        } else {
          plot.args <- list(x = tobj$index[i.sort],
                            y = temp.mean[i.sort],
                            cex.axis = scalar_default(cex.axis, par()$cex.axis),
                            cex.lab =  scalar_default(cex.lab, par()$cex.lab),
                            cex.main = scalar_default(cex.main, par()$cex.main),
                            cex.sub = scalar_default(cex.sub, par()$cex.sub),
                            xlab = scalar_default(xlab, index.axis.label),
                            ylab = scalar_default(ylab, response.axis.label),
                            type = scalar_default(type, "l"),
                            lty = scalar_default(lty, par()$lty),
                            col = scalar_default(col, par()$col),
                            main = main,
                            sub = sub,
                            xlim = xlim,
                            ylim = if (!is.null(ylim)) ylim else if (overlay.ok) c(ymin, ymax) else ylim,
                            lwd = scalar_default(lwd, par()$lwd))
          plot.args <- .np_plot_merge_user_args(plot.args, plot.user.args)
          .np_plot_first_render_begin(first.render)
          do.call(plot, .np_plot_literal_labels(plot.args))
          .np_plot_first_render_end(first.render)
          if (overlay.ok)
            do.call(.np_plot_overlay_points_1d,
                    c(list(x = train.index, y = ydat), overlay.points.args))
          if (plot.rug)
            .np_plot_draw_rug_1d(train.index)
        }
      }

      if (plot.behavior != "plot") {
        plot.out[1] = NA
        plot.out[[1]] <- make_singleindex_payload(
          index = tobj$index,
          mean = tobj$mean,
          gradients.flag = FALSE,
          trainiseval = eval.info$trainiseval
        )
        plot.out[[1]][[".plot_std_error"]] <- tobj$merr
        if (plot.errors) {
          plot.out[[1]]$merr <- cbind(-temp.err[,1], temp.err[,2])
          if (!is.null(joint.calibration) || identical(plot.errors.type, "all")) {
            plot.out[[1]]$band.calibration <- joint.calibration
            if (identical(plot.errors.type, "all"))
              plot.out[[1]]$band.errors <- temp.all.err
          }
          if (.np_plot_center_is_bias_corrected(plot.errors.center)) {
            plot.out[[1]] <- .np_plot_add_bias_fields(
              object = plot.out[[1]],
              estimate = temp.mean,
              bias.corrected = temp.err[,3]
            )
          }
        }
      }

    } else {

        if (is.null(ylim)) {
          common.ylim <- singleindex_gradient_common_range()
          if (isTRUE(common.scale)) saved.common.ylim <- common.ylim
        } else {
          common.ylim <- ylim
        }


        if (plot.behavior != "plot"){
          plot.out[1] = NA
          plot.out[[1]] <- make_singleindex_payload(
            index = tobj$index[i.sort],
            mean = tobj$mean[i.sort],
            grad = matrix(data = 0, nrow = maxneval, ncol = ncol(xdat)),
            gradients.flag = TRUE,
            trainiseval = eval.info$trainiseval
          )
          plot.out[[1]][[".plot_std_error"]] <- if (is.null(tobj$gerr.index)) NULL else
            outer(tobj$gerr.index[i.sort], abs(bws$beta))
          plot.out[[1]]$glerr = matrix(data=0,nrow = maxneval, ncol = ncol(xdat))
          plot.out[[1]]$gherr = matrix(data=0,nrow = maxneval, ncol = ncol(xdat))
          if (!is.null(joint.calibration) || identical(plot.errors.type, "all")) {
            plot.out[[1]]$band.calibration <- joint.calibration
            if (identical(plot.errors.type, "all"))
              plot.out[[1]]$band.errors <- lapply(temp.all.err, function(err) {
                out <- array(NA_real_, dim = c(maxneval, 2L, ncol(xdat)),
                  dimnames = list(NULL, c("lower", "upper"), bws$xnames))
                for (j in seq_len(ncol(xdat)))
                  out[, , j] <- singleindex_gradient_errors(err, bws$beta[j], i.sort)
                out
              })
          }
          if (.np_plot_center_is_bias_corrected(plot.errors.center)) {
            plot.out[[1]]$gbias = matrix(data=0,nrow = maxneval, ncol = ncol(xdat))
            plot.out[[1]]$gradient.bias.corrected = matrix(data=0,nrow = maxneval, ncol = ncol(xdat))
          }
          
        }


        for (i in seq_len(ncol(xdat))) {
          if (plot.behavior != "data"){
            plot.layout <- .np_plot_layout_activate(plot.layout)
            .np_plot_variability_panel_begin(engine.ctx$annotation)

            if (is.null(ylim)) {
              if (!common.scale) {
                  panel.ylim <- singleindex_gradient_component_range(bws$beta[i], idx = i.sort)
              } else {
                panel.ylim <- common.ylim
              }
            } else {
              panel.ylim <- common.ylim
            }
            
            plot.args <- list(x = tobj$index[i.sort],
                              y = temp.mean[i.sort] * bws$beta[i],
                              xlim = xlim,
                              ylim = panel.ylim,
                              cex.axis = scalar_default(cex.axis, par()$cex.axis),
                              cex.lab =  scalar_default(cex.lab, par()$cex.lab),
                              cex.main = scalar_default(cex.main, par()$cex.main),
                              cex.sub = scalar_default(cex.sub, par()$cex.sub),
                              xlab = scalar_default(xlab, index.axis.label),
                              ylab = scalar_default(
                                ylab,
                                .np_plot_gradient_axis_label(
                                  target = response.axis.label,
                                  predictor = if (!is.null(bws[["index.design", exact = TRUE]]) &&
                                    bws$index.design$factor.columns[i])
                                    paste0(bws$xnames[i], " (contrast)") else bws$xnames[i],
                                  predictor.fallback = paste0("X", i)
                                )
                              ),
                              lty = scalar_default(lty, par()$lty),
                              col = scalar_default(col, par()$col),
                              type = scalar_default(type, "l"),
                              main = main,
                              sub = sub,
                              lwd = scalar_default(lwd, par()$lwd))
            plot.args <- .np_plot_merge_user_args(plot.args, plot.user.args)
            if (plot.errors && identical(plot.errors.style, "band") &&
                .np_plot_ribbon_requested(plot.errors.center, plot.errors.type, index.label)) {
              width <- if (plot.errors.type == "all") temp.all.err[["simultaneous"]] else temp.err
              if (!is.null(width)) {
                width <- singleindex_gradient_errors(width[, 1:2, drop = FALSE], bws$beta[i], i.sort)
                center.i <- bws$beta[i] * temp.err[i.sort, 3L]
                plot.args <- .np_plot_ribbon_layer(plot.args, plot.args$x,
                  center.i - width[, 1L], center.i + width[, 2L])
              }
            }
            .np_plot_first_render_begin(first.render)
            do.call(plot, .np_plot_literal_labels(plot.args))
            .np_plot_first_render_end(first.render)
            if (plot.rug)
              .np_plot_draw_rug_1d(train.index)
            
            if (plot.errors){
              panel.annotation <- .np_plot_variability_annotation_spec(
                construction = index.label,
                plot.errors.method = plot.errors.method,
                plot.errors.type = plot.errors.type,
                plot.errors.alpha = plot.errors.alpha,
                plot.errors.center = plot.errors.center,
                sub.supplied = sub.supplied,
                plot.args = plot.args,
                context = engine.ctx$annotation
              )
              if (plot.errors.type == "all") {
                scaled.all.err <- lapply(temp.all.err, function(err) {
                  singleindex_gradient_errors(err, bws$beta[i], i.sort)
                })
                draw.all.error.types(
                  ribbon = .np_plot_ribbon_fill(plot.args),
                  ex = tobj$index[i.sort],
                  center = bws$beta[i] * if (plot.errors.center == "estimate") temp.mean[i.sort] else temp.err[i.sort,3],
                  all.err = scaled.all.err,
                  plot.errors.method = plot.errors.method,
                  plot.errors.style = plot.errors.style,
                  plot.errors.bar = plot.errors.bar,
                  plot.errors.bar.num = plot.errors.bar.num,
                  lty = .np_plot_lty("interval"),
                  legend = plot.legend,
                  annotation = panel.annotation)
              } else if (plot.errors.center == "estimate") {
                lo.i <- bws$beta[i] * (temp.mean[i.sort] - temp.err[i.sort,1])
                hi.i <- bws$beta[i] * (temp.mean[i.sort] + temp.err[i.sort,2])
                draw.errors(ex = tobj$index[i.sort],
                            ely = pmin(lo.i, hi.i),
                            ehy = pmax(lo.i, hi.i),
                            plot.errors.style = plot.errors.style,
                            plot.errors.bar = plot.errors.bar,
                            plot.errors.bar.num = plot.errors.bar.num,
                            lty = .np_plot_lty("interval"),
                            annotation = panel.annotation)
              } else if (.np_plot_center_is_bias_corrected(plot.errors.center)) {
                lo.i <- bws$beta[i] * (temp.err[i.sort,3] - temp.err[i.sort,1])
                hi.i <- bws$beta[i] * (temp.err[i.sort,3] + temp.err[i.sort,2])
                lines(na.omit(tobj$index[i.sort]), na.omit(bws$beta[i] * temp.err[i.sort,3]), lty = .np_plot_lty("center"))
                draw.errors(ex = tobj$index[i.sort],
                            ely = pmin(lo.i, hi.i),
                            ehy = pmax(lo.i, hi.i),
                            plot.errors.style  = plot.errors.style,
                            plot.errors.bar = plot.errors.bar,
                            plot.errors.bar.num = plot.errors.bar.num,
                            lty = .np_plot_lty("interval"),
                            annotation = panel.annotation)
                .np_plot_draw_bias_center_legend(
                  ribbon = if (plot.errors.type == "simultaneous") .np_plot_ribbon_fill(plot.args),
                  legend = plot.legend,
                  estimate.col = scalar_default(col, par()$col),
                  estimate.lty = scalar_default(lty, par()$lty),
                  estimate.lwd = scalar_default(lwd, par()$lwd),
                  center.col = scalar_default(col, par()$col),
                  center.lwd = scalar_default(lwd, par()$lwd)
                )
              }
            }
          }

          if (plot.behavior != "plot"){
            grad.i <- bws$beta[i]*temp.mean[i.sort]
            plot.out[[1]]$grad[,i] = grad.i
            center.out.i <- if (plot.errors.center == "estimate")
              temp.mean[i.sort] else temp.err[i.sort,3]
            lo.i <- bws$beta[i] * (center.out.i - temp.err[i.sort,1])
            hi.i <- bws$beta[i] * (center.out.i + temp.err[i.sort,2])
            if (.ordinary.sd) {
              widths <- singleindex_gradient_errors(temp.err[,1:2,drop = FALSE], bws$beta[i], i.sort)
              lo.i <- grad.i - widths[,1L]
              hi.i <- grad.i + widths[,2L]
            }
            plot.out[[1]]$glerr[,i] = pmin(lo.i, hi.i)
            plot.out[[1]]$gherr[,i] = pmax(lo.i, hi.i)
            if (.np_plot_center_is_bias_corrected(plot.errors.center)) {
              gradient.bias.corrected.i <- bws$beta[i]*temp.err[i.sort,3]
              plot.out[[1]]$gbias[,i] = grad.i - gradient.bias.corrected.i
              plot.out[[1]]$gradient.bias.corrected[,i] = gradient.bias.corrected.i
            }
          }

        }
      }
    
    if (plot.behavior != "data" && plot.par.mfrow)
      par(mfrow=c(1,1),cex=par()$cex)
    
    if (plot.behavior != "plot"){
      if (gradients && !is.null(bws[["index.design", exact = TRUE]])) {
        for (name in c("grad", "glerr", "gherr", "gbias", "gradient.bias.corrected"))
          if (is.matrix(plot.out[[1L]][[name]]))
            colnames(plot.out[[1L]][[name]]) <- bws$xnames
      }
      if (identical(index.label, "joint-wild-pilot"))
        plot.out[[1L]]$inference <- temp.boot.raw[["inference"]]
      if (identical(index.label, "index-polynomial-wild")) {
        info <- temp.boot.raw[["inference"]]
        if (gradients) info$se <- outer(info$se[i.sort], abs(bws$beta))
        plot.out[[1L]]$inference <- info
      }
      if (.ordinary.sd) {
        info <- temp.boot.raw[["inference"]]
        info$conditioning <- "Fixed fitted index direction and conditional link bootstrap"
        if (gradients) info$se <- outer(info$se[i.sort], abs(bws$beta))
        plot.out[[1L]]$inference <- info
      }
      names(plot.out) = paste(if (gradients) "si.grad" else "si", seq_along(plot.out), sep = "")
      
      return(publish.plot(plot.out))
    }

    
  }
