.np_plot_condbandwidth_engine <-
  function(bws,
           xdat,
           ydat,
           data = NULL,
           xq = 0.5,
           yq = 0.5,
           xtrim = 0.0,
           ytrim = 0.0,
           neval = 50,
           quantreg = FALSE,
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
           legend = TRUE,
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
           plot.data.overlay = FALSE,
           proper = FALSE,
           proper.method = c("isotonic"),
           proper.control = list(),
           plot.rug = FALSE,
           ...,
           .ordinary.sd = FALSE, .np.group.cdf = FALSE, random.seed, .np.empty.report = NULL,
           tol = 1.490116e-04, small = 1.490116e-05, itmax = 10000, gaussian.draws = 9999L, .np.response.pilot = FALSE,
           .np.move = FALSE){

    # Preserve historical quantile slices unless the caller selects a surface.
    # Capture presence before argument forwarding or local assignments.
    perspective.supplied <- !missing(perspective)

    if (!isTRUE(quantreg) && (!missing(tol) || !missing(small) || !missing(itmax)))
      stop("'tol', 'small', and 'itmax' apply only to quantile plots", call. = FALSE)

    # Conditional quantiles expose first derivatives only. The shared engine
    # also serves LSQ and conditional-CDF plots, whose derivative orders remain
    # owned by their existing contracts.
    if (isTRUE(quantreg) && !inherits(bws, "lsqregressionbandwidth") &&
        (!is.numeric(gradient.order) || !length(gradient.order) ||
         anyNA(gradient.order) || any(!is.finite(gradient.order)) ||
         any(gradient.order != 1)))
      stop("conditional-quantile plots support only first derivatives ('gradient.order = 1')",
           call. = FALSE)

    if (.np_data_formal_supplied(sys.call(), sys.function()))
      .np_plot_data_error()

    saved.plot.style <- list(xlab = xlab, ylab = ylab,
        main = main, sub = sub, xlim = xlim, ylim = ylim, col = col,
        lty = lty, lwd = lwd, type = type,
        theta = theta, phi = phi, zlab = zlab, zlim = zlim)
    saved.common.ylim <- NULL
    publish.plot <- function(value) .np_plot_data_publish_display(value,
      coordinates = cbind(xdat, ydat), roles = c(rep("X", ncol(xdat)), rep("Y", ncol(ydat))), response = ydat,
      overlay = isTRUE(quantreg) && isTRUE(plot.data.overlay) && !gradients, rug = plot.rug,
      resampling = if (plot.errors.method == "bootstrap")
        c(list(law = plot.errors.boot.method,
               block_length = if (plot.errors.boot.method %in% c("fixed", "geom")) plot.errors.boot.blocklen),
          if (!is.null(lsq.wild)) list(wild_multiplier = lsq.wild)),
      common_ylim = saved.common.ylim, surface_zlim = zlim, legend = plot.legend,
      axes = list(X = bws$xnames, Y = bws$ynames), value_label = value.label,
      caption = .np_plot_saved_band_caption(plot.errors.method, plot.errors.type, draw.label,
                                            sub.supplied, per.quantile = multi.tau),
      style = utils::modifyList(plot.user.args, saved.plot.style),
      points_args = .np_plot_user_args(dots, "points"), boxplot = plot.bxp,
      interval_style = list(style = plot.errors.style, bar = plot.errors.bar,
        bar_num = plot.errors.bar.num, boxplot_outliers = plot.bxp.out))

    sub.supplied <- !missing(sub)

    plot.gradient.available <- rep.int(TRUE, bws$xndim)
    if (isTRUE(gradients)) {
      reg.spec <- npConditionalRegEngineSpec(bws, where = "plot.condbandwidth()")
      if (identical(reg.spec$reg.engine, "lp") && bws$xncon > 0L) {
        gradient.order <- npConditionalGradientOrder(
          bws = bws,
          reg.engine = reg.spec$reg.engine,
          gradient.order = gradient.order,
          where = "plot.condbandwidth()"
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
            where = "plot.condbandwidth()",
            action = "plot",
            degree.engine = reg.spec$degree.engine,
            gradient.order = gradient.order,
            available = available,
            con.names = bws$xnames[bws$ixcon]
          )
        }
        if (any(!available)) {
          npWarnGlpGradientPartialAvailability(
            where = "plot.condbandwidth()",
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
    plot.legend <- legend
    plot.user.args <- .np_plot_user_args(dots, "plot")
    bxp.user.args <- .np_plot_user_args(dots, "bxp")
    rgl.controls <- .np_plot_rgl_controls(dots, legend = plot.legend)
    bxp.args <- bxp.user.args
    if (!is.null(col)) bxp.args$col <- col
    if (!is.null(lty)) bxp.args$lty <- lty
    if (!is.null(lwd)) bxp.args$lwd <- lwd
    if (!is.null(border)) bxp.args$border <- border

    cdf <- TRUE
    value.label <- if (quantreg)
      .np_plot_resolve_axis_label(bws$ynames, "Conditional quantile") else "Conditional Distribution"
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
    quantile.parent <- quantreg && inherits(bws, "condbandwidth") &&
      identical(plot.errors.boot.calibration, "cdf-inversion")
    if (quantile.parent && (isTRUE(gradients) || isTRUE(proper) || isTRUE(plot.bxp) ||
        bws$yncon != 1L || !is.null(bias.control$cdf.constraint) ||
        (if (identical(bias.control$construction, "block-reference"))
           !as.character(plot.errors.boot.method)[1L] %in% c("fixed", "geom")
         else !identical(as.character(plot.errors.boot.method)[1L], "inid") || !is.null(plot.errors.boot.blocklen)) ||
        !identical(as.character(plot.errors.boot.nonfixed)[1L], "exact") ||
        !error.request$type %in% c("all", "simultaneous", "pointwise", "bonferroni")))
      stop("CDF inversion requires a continuous quantile level and an eligible joint parent on the requested grid", call. = FALSE)
    quantile.polynomial <- quantile.parent && is.null(bias.control)
    if (quantile.polynomial) {
      spec <- npConditionalRegEngineSpec(bws, where="polynomial quantile inversion")
      polynomial <- identical(spec$reg.engine,"lp") && identical(spec$basis.engine,"glp") &&
        length(spec$degree.engine)==1L && isTRUE(spec$degree.engine %in% 1:2) &&
        (isTRUE(spec$bernstein.engine) ||
         (spec$degree.engine == 1L && bws$type == "fixed" && bws$cxkertype == "gaussian")) &&
        bws$cxkerorder==2L &&
        identical(bws$cxkertype,bws$cykertype) &&
        (bws$cxkertype=="gaussian" ||
         (bws$cxkertype %in% c("epanechnikov","uniform") &&
          (bws$type=="fixed" ||
           .np_plot_quantile_compact_nn(bws$type, bws$cxkertype, spec$degree.engine, tau))))
      # The generalized-NN outer quartiles require enough finite response brackets.
      gnn.probabilities <- if (bws$cxkertype != "gaussian" || bws$cxkerorder == 8L) .5
        else if (bws$cxkerorder == 2L) c(.25,.5) else c(.25,.5,.75)
      local.constant <- .np_conditional_scalar_level(bws,spec) &&
        bws$cxkerorder %in% c(2L,4L,6L,8L) && bws$cxkertype %in% c("gaussian","epanechnikov") &&
        bws$cykertype=="gaussian" &&
        (bws$type!="generalized_nn" || (bws$cxkertype=="gaussian" && bws$cxkerorder==6L) ||
         all((tau >= .4 & tau <= .6) | tau %in% gnn.probabilities))
      if (error.request$method != "bootstrap" || !bws$type %in% c("fixed","generalized_nn","adaptive_nn") ||
          bws$xndim!=1L || bws$xncon!=1L || bws$cykerorder!=2L ||
          bws$cxkerbound!="none" || bws$cykerbound!="none" ||
          !(polynomial || local.constant) || any(tau<.25 | tau>.75))
        stop("CDF inversion without a parent control requires a central quantile and a qualified unbounded polynomial or local-constant fit (polynomials require Bernstein GLP except fixed Gaussian GLP degree one)",call.=FALSE)
      .np_plot_gaussian_integer(plot.errors.boot.num,"polynomial CDF draws",maximum=.Machine$integer.max)
    }
    new.conditional <- !quantile.parent && .np_conditional_control(bias.control, bws, cdf,
      error.request$method, as.character(plot.errors.center)[1L],
      plot.errors.boot.calibration, as.character(plot.errors.boot.method)[1L],
      gradients, quantreg, proper, gradient.order, band = error.request$type)
    quantile.score <- quantreg && inherits(bws, "condbandwidth") &&
      identical(plot.errors.boot.calibration, "score-envelope")
    quantile.slope <- quantreg && inherits(bws, "condbandwidth") && identical(plot.errors.boot.calibration, "smoothing-envelope")
    root.interval <- if (quantreg && isTRUE(plot.errors.boot.calibration %in% c("median-root-sd","median-root-percentile")))
      sub("^median-root-", "", plot.errors.boot.calibration)
    quantile.rank <- quantreg && inherits(bws, "condbandwidth") &&
      (identical(plot.errors.boot.calibration, "rank-envelope") || !is.null(root.interval))
    if (quantile.slope || quantile.rank) {
      spec <- npConditionalRegEngineSpec(bws, where="quantile derivative plot")
      lc <- .np_conditional_scalar_level(bws,spec)
      interior <- bws$cxkerbound=="none" && bws$cykerbound=="none"
      compact <- lc && bws$type=="fixed" && interior &&
        bws$cxkertype %in% c("gaussian","epanechnikov") &&
        bws$cykertype %in% c("gaussian","epanechnikov","uniform")
      gaussian <- bws$cxkertype=="gaussian" && bws$cykertype=="gaussian" && interior
      beta <- lc && bws$cxkertype=="beta" && bws$cykertype=="beta" &&
        bws$cxkerbound=="fixed" && bws$cykerbound=="fixed" &&
        all(is.finite(c(bws$cxkerlb,bws$cxkerub,bws$cykerlb,bws$cykerub)))
      linear <- identical(spec$reg.engine,"lp") && identical(spec$basis.engine,"glp") &&
        isTRUE(spec$bernstein.engine) && identical(as.integer(spec$degree.engine),1L)
      native <- bws$type=="fixed" && ((beta && all(tau %in% c(.25,.5,.75))) ||
        (gaussian && linear && all(tau %in% c(.5,.75))))
      neighbour.slope <- all(tau==.5) &&
        ((gaussian && (lc || linear) && bws$type=="generalized_nn") ||
         (gaussian && lc && bws$type=="adaptive_nn") ||
         (beta && bws$type %in% c("generalized_nn","adaptive_nn")))
      rank.lc <- lc && bws$type=="fixed" && interior &&
        (gaussian ||
         (bws$cxkertype=="epanechnikov" && bws$cykertype %in% c("gaussian","epanechnikov","uniform") &&
          all(tau %in% c(.25,.5,.75))) ||
         (all(tau %in% c(.5,.75)) &&
          ((bws$cxkertype=="gaussian" && bws$cykertype %in% c("epanechnikov","uniform")) ||
           (bws$cxkertype=="uniform" && bws$cykertype=="gaussian"))))
      neighbour.rank <- lc && all(tau %in% c(.25,.5,.75)) &&
        ((gaussian && (bws$type == "adaptive_nn" ||
          (bws$type == "generalized_nn" && all(tau >= .5)))) ||
         (beta && bws$type %in% c("fixed", "generalized_nn", "adaptive_nn")))
      factor.slope <- isTRUE(gradients) && identical(spec$reg.engine, "lc") &&
        bws$xndim == 1L && is.factor(xdat[[1L]]) && nlevels(xdat[[1L]]) >= 2L &&
        bws$type == "fixed" && bws$cykertype == "gaussian" && interior &&
        (all(tau == .75) || (quantile.rank && all(tau %in% c(.25,.5,.75)))) && ((bws$xnuno == 1L && bws$uxkertype == "aitchisonaitken") ||
                              (bws$xnord == 1L && bws$oxkertype == "liracine"))
      mixed.rank <- quantile.rank && linear && gaussian && bws$type == "fixed" &&
        all(tau == .5) && bws$xndim == 2L && bws$xncon == 1L &&
        ((bws$xnuno == 1L && bws$uxkertype == "aitchisonaitken") ||
         (bws$xnord == 1L && bws$oxkertype == "liracine"))
      pairs.law <- as.character(plot.errors.boot.method)[1L]
      block <- pairs.law %in% c("fixed", "geom")
      pairs.ok <- if (block)
        gaussian && lc && bws$xncon == 1L && bws$type=="fixed" && all(tau == .5) &&
          (quantile.slope || !is.null(root.interval) || pairs.law=="fixed")
      else pairs.law=="inid" && is.null(plot.errors.boot.blocklen)
      if ((quantile.slope && !isTRUE(gradients)) || !length(tau) || isTRUE(proper) ||
          (if (!is.null(root.interval)) !.np_plot_quantile_root_eligible(bws,tau)
           else if (quantile.rank && isTRUE(gradients)) !(factor.slope || mixed.rank) || block
           else if (quantile.rank) !(rank.lc || neighbour.rank || mixed.rank)
           else !(compact || native || neighbour.slope || factor.slope)) ||
          any(!is.finite(tau) | tau < .25 | tau > .75) ||
          (!is.null(gradient.order) && !identical(as.numeric(gradient.order), 1)) ||
          (bws$xndim!=1L && !mixed.rank) || (bws$xncon!=1L && !factor.slope) || bws$yncon!=1L ||
          bws$cxkerorder!=2L || bws$cykerorder!=2L ||
          error.request$method!="bootstrap" || !pairs.ok || as.character(plot.errors.boot.nonfixed)[1L]!="exact" ||
          isTRUE(plot.bxp) || !error.request$type %in% c("pointwise","simultaneous","bonferroni","all"))
        stop("the requested quantile envelope requires a qualified probability, second-order fit and pairs law", call. = FALSE)
      .np_plot_gaussian_integer(plot.errors.boot.num, "quantile derivative draws", maximum=.Machine$integer.max)
    }
    gaussian.score <- quantile.score && identical(error.request$method, "asymptotic")
    if (quantile.score) {
      spec <- npConditionalRegEngineSpec(bws, where = "quantile score plot")
      product <- ncol(xdat)==2L && bws$xncon==2L && all(tau==.5) &&
        bws$cxkertype=="gaussian" && bws$cykertype=="gaussian" &&
        bws$cxkerbound=="none" && bws$cykerbound=="none" &&
        (gaussian.score || (error.request$method=="bootstrap" &&
         as.character(plot.errors.boot.method)[1L]=="inid")) && is.null(plot.errors.boot.blocklen)
      if (!length(tau) || any(!is.finite(tau) | tau < 0.25 | tau > 0.75) ||
          (!product && (ncol(xdat)!=1L || bws$xncon!=1L)) || bws$yncon != 1L || gradients ||
          !.np_conditional_scalar_level(bws, spec, profile=product) || !identical(bws$type, "fixed") ||
          !bws$cxkertype %in% c("gaussian", "epanechnikov", "uniform", "beta") ||
          !bws$cykertype %in% c("gaussian", "epanechnikov", "uniform", "beta") ||
          bws$cxkerorder != 2L || bws$cykerorder != 2L ||
          !bws$cxkerbound %in% c("none", "fixed") || !bws$cykerbound %in% c("none", "fixed") ||
          (bws$cxkertype == "beta" && !all(is.finite(c(bws$cxkerlb, bws$cxkerub)))) ||
          (bws$cykerbound == "fixed" && !all(is.finite(c(bws$cykerlb, bws$cykerub)))) ||
          isTRUE(proper) || isTRUE(plot.bxp) ||
          !as.character(plot.errors.boot.method)[1L] %in% c("inid", "fixed", "geom") ||
          !identical(as.character(plot.errors.boot.nonfixed)[1L], "exact") ||
          !error.request$type %in% c("pointwise", "simultaneous", "bonferroni", "all"))
        stop("quantile score bands require central probabilities from 0.25 to 0.75, one continuous predictor, fixed second-order local-constant kernels and independent or block pairs, or a fixed-Gaussian two-predictor median with independent pairs or Gaussian multipliers", call. = FALSE)
      .np_plot_gaussian_integer(if (gaussian.score) gaussian.draws else plot.errors.boot.num,
        "quantile score draws", maximum = .Machine$integer.max)
    }
    mixed.profile <- identical(plot.errors.boot.calibration, "mixed-profile")
    profile.pairs <- isTRUE(plot.errors.boot.calibration %in% c("profile-pairs","profile-percentile"))
    fitted.shift <- quantreg && inherits(bws, "lsqregressionbandwidth") &&
      isTRUE(plot.errors.boot.calibration %in% c("mixed-profile","profile-pairs","profile-percentile","symmetric-sd","asymmetric-sd","smoothing-envelope","rank-envelope",
        "tail-envelope","basic-envelope","basic-local-envelope","smoothed-percentile"))
    gaussian.shift <- fitted.shift && error.request$method=="asymptotic" &&
      plot.errors.boot.calibration %in% c("smoothing-envelope","symmetric-sd")
    fixed.response <- FALSE
    if (fitted.shift) {
      members <- .np_plot_lsq_shift_members(bws, tau)
      fixed.response <- all(vapply(members, .np_plot_lsq_fixed_target, logical(1L)))
      child.envelope <- plot.errors.boot.calibration %in% c("tail-envelope","basic-envelope","basic-local-envelope","smoothed-percentile")
      residual.envelope <- identical(plot.errors.boot.calibration,"smoothed-percentile")
      if (residual.envelope && missing(plot.errors.boot.method)) plot.errors.boot.method <- "residual"
      if (child.envelope && !fixed.response)
        stop("this regression bootstrap envelope requires a fixed transformed response for every requested quantile", call.=FALSE)
      law <- as.character(plot.errors.boot.method)[1L]
      eligible <- vapply(members, function(one) {
        reg <- one[["reg.bws", exact = TRUE]]
        if (mixed.profile) return(law == "inid" && length(members) == 1L)
        if (.np_plot_lsq_fixed_target(one))
          return(child.envelope || plot.errors.boot.calibration %in% c("asymmetric-sd", "symmetric-sd"))
        if (profile.pairs)
          return(ncol(xdat)==1L && law %in% c("wild","inid","fixed","geom") && .np_plot_lsq_gaussian_eligible(one,gradients))
        if (gaussian.shift)
          return(ncol(xdat)==1L && bws$xncon==1L &&
                 .np_plot_lsq_gaussian_eligible(one, gradients))
        if (law=="wild" || error.request$method!="bootstrap") return(FALSE)
        if (ncol(xdat)>1L)
          return(bws$xncon>=1L && reg$type=="fixed" && reg$ckertype=="gaussian" &&
            reg$ckerorder==2L && reg$ckerbound=="none" && all(one$degree.engine==1L) &&
            length(one$degree.engine)==bws$xncon && law=="inid" &&
            plot.errors.boot.calibration=="smoothing-envelope")
        if (reg$ckertype == "beta")
          return(bws$xncon == 1L && law == "inid" &&
                 plot.errors.boot.calibration == "smoothing-envelope" &&
                 .np_plot_lsq_beta_eligible(one, gradients, error.request$type))
        degree <- as.integer(one$degree.engine)
        if (reg$ckertype == "gaussian" && reg$ckerorder == 2L && reg$ckerbound == "fixed") {
          bounded.constant <- identical(degree,0L) && bws$xncon==1L &&
            identical(one[["scale.type",exact=TRUE]],"supplied") &&
            length(reg$ckerlb)==1L && length(reg$ckerub)==1L &&
            is.finite(reg$ckerlb) && is.finite(reg$ckerub) && one$tau>=.25 && one$tau<=.75
          return((identical(degree,1L) || bounded.constant) && reg$type=="fixed" &&
            law=="inid" && plot.errors.boot.calibration=="smoothing-envelope")
        }
        if (reg$ckertype=="epanechnikov" && reg$ckerorder==2L && reg$ckerbound=="none")
          return(reg$type=="generalized_nn" && identical(degree,1L) && one$tau==.75 &&
            law=="inid" && plot.errors.boot.calibration=="smoothing-envelope")
        if (reg$ckertype != "gaussian" || reg$ckerorder != 2L || reg$ckerbound != "none")
          return(FALSE)
        if (plot.errors.boot.calibration %in% c("symmetric-sd","rank-envelope"))
          return(identical(reg$type,"fixed") && identical(degree,1L) && law=="inid")
        if (identical(degree,1L)) return(reg$type=="fixed" || law=="inid")
        plot.errors.boot.calibration=="smoothing-envelope" && law=="inid" &&
          (degree %in% c(0L,2L) || (degree==3L && reg$type=="fixed"))
      }, logical(1L))
      if (!all(eligible) || bws$xncon < 1L ||
          (gradients && !is.null(gradient.order) && any(as.integer(gradient.order)!=1L)) ||
          !error.request$method %in% c("bootstrap",if(fixed.response || gaussian.shift) "asymptotic") ||
          (!gaussian.shift && !law %in% c("inid","fixed","geom",if(fixed.response || profile.pairs) "wild", if(residual.envelope) "residual")) ||
          isTRUE(plot.bxp) ||
          !identical(as.character(plot.errors.boot.nonfixed)[1L], "exact") ||
          !error.request$type %in% c("pointwise", "simultaneous", "bonferroni", "all",
              if (mixed.profile || profile.pairs || ((fixed.response || gaussian.shift) && error.request$method=="asymptotic")) "pmzsd"))
        stop("the requested location-scale band requires a qualified fitted shift, pilot, resampling law and derivative order; see the nplsqreg plot details", call. = FALSE)
      if (error.request$method=="bootstrap")
        .np_plot_gaussian_integer(plot.errors.boot.num, "fitted-shift draws", maximum = .Machine$integer.max)
    }
    conditional.label <- if (new.conditional)
      .np_conditional_display_construction(bias.control, plot.errors.boot.calibration, bws)
    if (fitted.shift) conditional.label <- if (fixed.response) "fixed transformed-response band" else "experimental profiled location-scale band"
    if (fitted.shift && profile.pairs)
      conditional.label <- if (plot.errors.boot.calibration=="profile-percentile")
        "joint median percentiles" else "joint median standardized limits"
    if (mixed.profile) conditional.label <- "mixed median joint score"
    if (quantile.parent) conditional.label <- "inverted simultaneous conditional CDF"
    if (quantile.rank) conditional.label <- "experimental refitted quantile rank band"
    if (!is.null(root.interval)) conditional.label <- paste0(if(isTRUE(gradients)) "median-derivative-" else "median-root-", root.interval)
    if (quantile.slope) conditional.label <- "experimental quantile slope sensitivity band"
    if (quantile.score) conditional.label <- "experimental quantile score inversion"
    draw.label <- if (.ordinary.sd) "ordinary-bootstrap-sd" else conditional.label
    mark.ordinary <- function(cnd) draw.label <<- "ordinary-spread"
    ordered.pilot <- (new.conditional && identical(bias.control$construction, "pairs-score")) ||
      (fitted.shift && !fixed.response && length(tau) == 1L &&
         identical(plot.errors.boot.calibration, "smoothing-envelope")) ||
      ((quantile.rank || quantile.slope) && isTRUE(gradients) && bws$xndim == 1L &&
         is.ordered(xdat[[1L]]) && length(tau) == 1L && is.null(root.interval))
    if (new.conditional) {
      if (identical(bias.control$construction, "smoothed-variance")) {
        if (identical(error.request$method,"bootstrap")) {
          if (!identical(error.request$type,"simultaneous") || !missing(gaussian.draws))
            stop("smoothed-variance iid bootstrap requires a simultaneous percentile band; pointwise normal-SD requires asymptotic errors",call.=FALSE)
        } else if (!identical(error.request$type, "pmzsd") || !missing(gaussian.draws))
          stop("smoothed-variance requires interval='normal-sd' and pointwise scope without Gaussian draws", call.=FALSE)
      } else if (!identical(bias.control$construction, "lp-response") &&
                 !(identical(error.request$type, "pmzsd") &&
                   identical(bias.control$construction,
                     "analytic")) &&
                 !error.request$type %in% c("pointwise","simultaneous","bonferroni","all"))
        stop('conditional inference requires an explicit pointwise, simultaneous, bonferroni or all band',call.=FALSE)
      if (isTRUE(plot.bxp) || (!is.null(plot.errors.boot.blocklen) && !identical(bias.control$construction,"block-reference")) ||
          !identical(as.character(plot.errors.boot.nonfixed)[1L],"exact"))
        stop("conditional inference does not admit boxplots, block lengths or frozen-nonfixed controls",call.=FALSE)
      .np_plot_gaussian_integer(if(error.request$method=="bootstrap") plot.errors.boot.num else gaussian.draws,
        "conditional inference draws", maximum=.Machine$integer.max)
    }
    joint.request <- identical(error.request$method, "asymptotic") &&
      error.request$type %in% c("simultaneous", "all")
    if (!missing(gaussian.draws) && !joint.request && !new.conditional && !quantile.score && !quantile.parent)
      stop("gaussian.draws requires asymptotic simultaneous or all bands", call. = FALSE)
    joint.eligible <- joint.request && !quantreg && !isTRUE(proper) && !new.conditional
    quantile.joint <- joint.request && isTRUE(quantreg) && !quantile.parent && !quantile.score && !fixed.response && !gaussian.shift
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
      allow_asymptotic_simultaneous = joint.eligible || quantile.joint || new.conditional || quantile.parent || quantile.score || fixed.response || gaussian.shift,
      allow_asymptotic_bias = new.conditional || quantile.score || quantile.parent || fixed.response || gaussian.shift,
      allow_residual = fitted.shift && residual.envelope,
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

    # Only the ordinary location-scale adapter delegates wild draws to
    # regression. Keep unrelated conditional providers' calls unchanged.
    group.cdf <- .np.group.cdf && !quantreg && !new.conditional && !isTRUE(proper) &&
      !isTRUE(plot.bxp) && identical(plot.errors.boot.method, "inid") &&
      identical(plot.errors.boot.calibration, "default") && is.ordered(xdat[[1L]]) &&
      !anyNA(xdat[[1L]]) && all(is.finite(ydat[[1L]]))
    bootstrap.errors <- compute.bootstrap.errors
    move <- .np.move && !new.conditional && !quantreg && !proper && !plot.bxp &&
      identical(plot.errors.boot.method, "inid") &&
      identical(plot.errors.boot.calibration, "default") &&
      (!gradients || all(gradient.order == 1L))
    if (group.cdf) {
      bootstrap.errors <- .np_group_cdf_boot
      draw.label <- "group-cdf-pairs"
      if (plot.errors.type == "pmzsd") plot.errors.type <- "pointwise"
    }
    lsq.wild <- NULL
    if (inherits(bws, "lsqregressionbandwidth") && !fitted.shift &&
        identical(plot.errors.method, "bootstrap") && identical(plot.errors.boot.method, "wild")) {
      lsq.wild <- .np_plot_data_field(dots, "plot.errors.boot.wild", "mammen")
      bootstrap.errors <- function(...) {
        out <- compute.bootstrap.errors(..., plot.errors.boot.wild = lsq.wild)
        if (identical(out[["inference"]][["construction"]], "joint-wild-pilot"))
          draw.label <<- "joint-wild-pilot"
        out
      }
    }

    if (mixed.profile) {
      if (identical(plot.errors.type, "pmzsd")) plot.errors.type <- "pointwise"
      mixed.job <- .np_mixed_median_prepare(bws)
    }
    if (fitted.shift) lsq.interval <- function(grid, component=1L) {
      if (mixed.profile)
        return(.np_plot_corrected_activity_run("Calibrating median scores",
          .np_mixed_median_band(mixed.job, grid, component, gradients,
            plot.errors.boot.num, plot.errors.alpha, plot.errors.type)))
      wild <- dots[["plot.errors.boot.wild",exact=TRUE]]
      if (is.null(wild)) wild <- "mammen"
      compute <- function()
        .np_plot_lsq_shift_panels(members, xdat, ydat, grid, plot.errors.boot.num,
          plot.errors.alpha, plot.errors.type, gradients, plot.errors.boot.method,
          plot.errors.boot.blocklen, plot.errors.boot.calibration, component,
          plot.errors.method, gaussian.draws, wild)
      if (!profile.pairs) return(compute())
      tryCatch(compute(), np_bias_unavailable=function(e) {
        class(e) <- c("np_lsq_profile_unavailable",class(e))
        stop(e)
      })
    }
    if (quantile.score || quantile.rank || quantile.slope)
      root.controls <- list(tol=tol, small=small, itmax=itmax)
    if (quantile.rank || quantile.slope) refit.interval <- function(grid, component=1L)
      .np_plot_quantile_common_panels(as.list(tau), tau, nrow(grid), function(prob)
        .np_plot_quantile_slope_interval(bws, xdat, ydat, grid, prob, plot.errors.boot.num,
          plot.errors.alpha, plot.errors.type, as.character(plot.errors.boot.method)[1L],
          plot.errors.boot.blocklen, level=!isTRUE(gradients), controls=root.controls,
          rank=quantile.rank, component=component, interval=root.interval))
    if (quantile.score) score.interval <- function(grid)
      .np_plot_quantile_score_interval(bws,xdat,ydat,grid,tau,
        if (gaussian.score) gaussian.draws else plot.errors.boot.num,plot.errors.alpha,plot.errors.type,
        if (gaussian.score) "gaussian" else as.character(plot.errors.boot.method)[1L],plot.errors.boot.blocklen, root.controls)
    if (quantile.parent) parent.interval <- function(grid) {
      if (quantile.polynomial) return(.np_plot_quantile_polynomial(bws,xdat,ydat,grid,
        tau,plot.errors.boot.num,plot.errors.alpha,plot.errors.type))
      .np_plot_quantile_parent(bws, xdat, ydat, grid, tau, plot.errors.method,
        if (plot.errors.method == "bootstrap") plot.errors.boot.num else gaussian.draws,
        plot.errors.alpha, plot.errors.type, bias.control, as.character(plot.errors.boot.method)[1L],
        plot.errors.boot.blocklen, conditional.block.automatic)
    }
    if (quantreg) {
      tau <- .npqreg_validate_tau(tau)
    }
    plot.data.overlay <- .np_plot_match_flag(plot.data.overlay, "plot.data.overlay")
    multi.tau <- isTRUE(quantreg) && length(tau) > 1L
    if (multi.tau) {
      common.scale <- FALSE
      perspective <- FALSE
    }
    if (isTRUE(quantreg) && isTRUE(plot.data.overlay) && !isTRUE(gradients))
      common.scale <- FALSE

    plot.errors = (plot.errors.method != "none")
    proper.args <- .np_condist_validate_proper_args(
      proper = proper,
      proper.method = proper.method,
      proper.control = proper.control
    )
    surface.supported <- isTRUE((bws$xncon + bws$xnord + bws$yncon + bws$ynord - quantreg == 2) &&
                                (bws$xnuno + bws$ynuno == 0) &&
                                !any(xor(bws$xdati$iord, bws$xdati$inumord)) &&
                                (!isTRUE(quantreg) ||
                                 (perspective.supplied && isTRUE(perspective) && !multi.tau)))
    renderer <- .np_plot_validate_renderer_request(
      renderer = renderer,
      route = "plot.condbandwidth()",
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
      route = "plot.condbandwidth()",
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
      if (new.conditional && identical(bias.control$construction, "lp-response"))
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
      if (quantreg) names(x.eval) <- bws$xnames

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
          tol = tol, small = small, itmax = itmax,
          allow.external = TRUE,
          need.errors = plot.behavior != "plot" || plot.errors.method == "asymptotic",
          txdat = xdat,
          tydat = ydat,
          exdat = x.eval,
          tau = tau,
          bws = bws,
          .np.empty.report = .np.empty.report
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
          cdf = cdf,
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
      tex <- if (quantreg) x.eval else x.eval[,1]
      tey <- if (quantreg) NA else x.eval[,2]

      tdens = matrix(data = tcomp,
        nrow = x1.neval, ncol = x2.neval, byrow = FALSE)

      terr = matrix(data = tcerr, nrow = length(tcomp), ncol = 3)
      terr[,3] = NA
      lerr.all <- NULL
      herr.all <- NULL
      
      surface.boot.se <- NULL
      if (quantile.parent || fitted.shift || quantile.score || quantile.rank) {
        result <- if (fitted.shift) lsq.interval(x.eval) else if (quantile.score) score.interval(x.eval) else
          if (quantile.rank) refit.interval(x.eval) else parent.interval(x.eval)
        if (fitted.shift || quantile.rank) surface.boot.se <- result$se
        terr <- result$err
        terr.all <- result$all.err
        center.val <- terr[, 3L]
        shape <- function(value) matrix(value, x1.neval, x2.neval)
        lerr <- shape(center.val-terr[, 1L])
        herr <- shape(center.val+terr[, 2L])
        if (plot.errors.type == "all") {
          lerr.all <- lapply(terr.all, function(v) shape(center.val-v[, 1L]))
          herr.all <- lapply(terr.all, function(v) shape(center.val+v[, 2L]))
        }
      } else if (new.conditional) {
        conditional.interval <- .np_conditional_plot_interval(bws,xdat,ydat,
          x.eval[,1L,drop=FALSE],x.eval[,2L,drop=FALSE],cdf,plot.errors.method,
          plot.errors.boot.calibration,
          if(plot.errors.method=="bootstrap") plot.errors.boot.num else gaussian.draws,
          plot.errors.alpha,plot.errors.type,construction=bias.control$construction,
          pointwise=bias.control[["pointwise", exact = TRUE]],
          simultaneous=bias.control[["simultaneous", exact = TRUE]],
          pilot.bandwidth=bias.control[["pilot.bandwidth", exact = TRUE]],
          cdf.constraint=bias.control[["cdf.constraint", exact = TRUE]],
          block.check=bias.control[["block.check", exact = TRUE]],
          proper.control=if (isTRUE(proper.args$proper.requested)) proper.args$proper.control,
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

        terr.obj <- withCallingHandlers(bootstrap.errors(.ordinary.sd = .ordinary.sd, tol = tol, small = small, itmax = itmax,xdat = xdat, ydat = ydat,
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
        surface.boot.se <- terr.obj[["bootstrap.se", exact = TRUE]]
        terr.all <- terr.obj[["boot.all.err"]]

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
            else if (quantreg)
              .np_plot_finite_range(c(tcomp, lerr, herr))
            else
              .np_plot_finite_range(c(tcomp, lerr, herr))
          } else if (quantreg)
            .np_plot_finite_range(tcomp) else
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
          ret.args$fit.controls <- list(tol = tol, small = small, itmax = as.integer(itmax))
          ret.args$quantile <- tcomp
          ret.args$quanterr <- terr[,1:2]
        } else {
          result.y <- x.eval[, 2L, drop = FALSE]
          names(result.y) <- bws$ynames
          ret.args$yeval <- result.y
          if (cdf) ret.args$condist <- tcomp else ret.args$condens <- tcomp
          ret.args$conderr <- terr[,1:2]
          if (cdf) {
            ret.args$proper.requested <- tobj$proper.requested
            ret.args$proper.applied <- tobj$proper.applied
            ret.args$proper.method <- tobj$proper.method
            ret.args$condist.raw <- tobj$condist.raw
            ret.args$proper.info <- tobj$proper.info
          }
        }
        cd1 <- do.call(ret.fun, ret.args)
        if (!is.null(surface.boot.se)) cd1[[".plot_std_error"]] <- surface.boot.se
        if (.ordinary.sd || group.cdf) cd1$inference <- terr.obj$inference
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
        
        if (quantile.parent || fitted.shift || quantile.score || quantile.rank) cd1$inference <- result$inference
        if(new.conditional)
          cd1 <- .np_conditional_plot_fields(cd1,conditional.interval,plot.errors.type)
        if (plot.behavior == "data")
          return(publish.plot(list(cd1 = cd1)))
      }


      # rows = constant x2
      # cols = constant x1

      xlab.val <- scalar_default(xlab, gen.label(names(xdat)[1], "X"))
      ylab.val <- scalar_default(ylab, if (quantreg)
        gen.label(names(xdat)[2], "X2") else gen.label(names(ydat)[1], "Y"))
      zlab.val <- scalar_default(zlab, value.label)
      surface.overlay <- isTRUE(quantreg) && isTRUE(plot.data.overlay)
      if (surface.overlay) {
        overlay.x1 <- xdat[[1L]]; overlay.x2 <- xdat[[2L]]
        if (is.ordered(overlay.x1))
          overlay.x1 <- bws$xdati$all.dlev[[1L]][as.integer(overlay.x1)]
        if (is.ordered(overlay.x2))
          overlay.x2 <- bws$xdati$all.dlev[[2L]][as.integer(overlay.x2)]
        overlay.points.args <- .np_plot_user_args(dots, "points")
      }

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
            if (surface.overlay)
              .np_plot_overlay_points_rgl(overlay.x1, overlay.x2, ydat[[1L]])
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

          if (surface.overlay)
            do.call(.np_plot_overlay_points_persp,
              c(list(x1 = overlay.x1, x2 = overlay.x2, y = ydat[[1L]],
                     persp.mat = persp.mat), overlay.points.args))

          rotation.progress <- .np_plot_rotation_progress_tick(rotation.progress, done = frame.idx)
          Sys.sleep(if (isTRUE(rotate)) rotate.defaults$sleep else 0.5)
      }

      if (plot.behavior == "plot-data")
        return(publish.plot(list(cd1 = cd1)))
    } else {

      quantreg.gradient.diagonal <- isTRUE(quantreg) && isTRUE(gradients)
      dsf <- if (gradients && !quantreg.gradient.diagonal) bws$xndim else 1L
      tot.dim = bws$xndim + bws$yndim - quantreg
      .np_plot_progress_plan(if (!gradients) tot.dim else
        sum(plot.gradient.available) * if (quantreg) 1L else tot.dim)

      gradient_component_index <- function(slice.index, component.index) {
        if (quantreg.gradient.diagonal) slice.index else component.index
      }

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
      tylabE <- value.label
      plotOnEstimate <- (plot.errors.center == "estimate")

      conditional_gradient_axis_label <- function(component) {
        if (isTRUE(quantreg) && !inherits(bws, "lsqregressionbandwidth") &&
            !isTRUE(bws$ixcon[component]))
          return(.np_plot_quantile_contrast(bws)$label)
        .np_plot_conditional_gradient_axis_label(
          target = tylabE,
          predictor = bws$xnames[component],
          component = component,
          continuous = bws$ixcon,
          gradient.order = gradient.order
        )
      }

      quantile_matrix_extract <- function(obj, jj) {
        if (gradients) {
          if (multi.tau) {
            g <- obj$quantgrad
            matrix(
              g[, jj, , drop = FALSE],
              nrow = dim(g)[1L],
              dimnames = list(NULL, dimnames(g)[[3L]])
            )
          } else {
            obj$quantgrad[, jj]
          }
        } else if (multi.tau) {
          obj$quantile
        } else {
          obj$quantile
        }
      }

      quantile_error_extract <- function(obj, jj) {
        if (gradients) {
          if (multi.tau) {
            gerr <- obj$quantgerr
            matrix(
              gerr[, jj, , drop = FALSE],
              nrow = dim(gerr)[1L],
              dimnames = list(NULL, dimnames(gerr)[[3L]])
            )
          } else {
            obj$quantgerr[, jj]
          }
        } else if (multi.tau) {
          obj$quanterr
        } else {
          obj$quanterr
        }
      }

      multi_tau_plotout_err <- function(err) {
        if (is.null(err))
          return(NULL)
        out <- array(
          NA_real_,
          dim = c(dim(err)[1L], 2L, dim(err)[3L]),
          dimnames = list(NULL, c("lower", "upper"), dimnames(err)[[3L]])
        )
        out[, 1L, ] <- -err[, 1L, ]
        out[, 2L, ] <- err[, 2L, ]
        out
      }

      plot_multi_tau <- function(ei, value, xi.factor, xlab.value, ylab.value,
                                 err = NULL, all.err = NULL) {
        tau.labels <- colnames(value)
        if (is.null(tau.labels))
          tau.labels <- .npqreg_tau_labels(tau)
        .np_plot_quantile_overlay_1d(
          construction = draw.label,
          ei = ei,
          value = value,
          xi.factor = xi.factor,
          xlab.value = xlab.value,
          ylab.value = ylab.value,
          err = err,
          all.err = all.err,
          tau.labels = tau.labels,
          tau = tau,
          overlay.x = if (xOrY == "x") xdat[, i] else ydat[, i],
          overlay.y = ydat[, 1L],
          plot.data.overlay = isTRUE(quantreg) && isTRUE(plot.data.overlay) && !isTRUE(gradients),
          gradients = gradients,
          plotOnEstimate = plotOnEstimate,
          plot.errors.type = plot.errors.type,
          plot.errors.style = plot.errors.style,
          plot.errors.bar = plot.errors.bar,
          plot.errors.bar.num = plot.errors.bar.num,
          plot.user.args = plot.user.args,
          legend = plot.legend,
          col = col,
          lty = lty,
          lwd = lwd,
          type = type,
          xlim = xlim,
          ylim = ylim,
          main = main,
          sub = sub,
          cex.axis = cex.axis,
          cex.lab = cex.lab,
          cex.main = cex.main,
          cex.sub = cex.sub,
          annotation = .np_plot_variability_annotation_spec(
                construction = draw.label,
            plot.errors.method, plot.errors.type, plot.errors.alpha,
            plot.errors.center, sub.supplied, plot.args = list(),
            context = engine.ctx$annotation, continuous = !xi.factor,
            per.quantile = TRUE
          )
        )
      }

      # Compute all mixed median intervals before activating the first
      # panel. A late eligibility failure can then replay the original
      # request once without leaving a partially rendered figure.
      if (mixed.profile) {
        mixed.intervals <- lapply(seq_len(bws$xndim), function(i) {
          ei <- if (all.isFactor[i]) {
            lev <- levels(xdat[,i])
            .np_factor_with_levels(lev, levels = lev)
          } else {
            qi <- trim.quantiles(xdat[,i], xtrim[i])
            seq(qi[1L], qi[2L], length.out = neval)
          }
          count <- length(ei)
          if (count < maxneval) ei[(count + 1L):maxneval] <- NA
          slice <- subcol(exdat, ei, i)[seq_len(count), , drop = FALSE]
          lsq.interval(slice, gradient_component_index(i, 1L))
        })
      }
      slice.errors <- bootstrap.errors
      if (move) {
        moved <- .np_plot_move_attempt(.np_plot_move_slices(
          bws, xdat, ydat, exdat, eydat, xtrim, ytrim, neval,
          gradients, plot.gradient.available, plot.errors.boot.num,
          plot.errors.type, plot.errors.alpha))
        move <- !is.null(moved)
        if (move) {
          slice.errors <- function(slice.index, gradient.index, ...)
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
            tol = tol, small = small, itmax = itmax,
            allow.external = TRUE,
            need.errors = plot.behavior != "plot" || plot.errors.method == "asymptotic",
            txdat = xdat,
            tydat = ydat,
            exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
            gradients = gradients,
            lp.first.se.demand = if (plot.behavior != "plot") NULL else if (plot.errors.method != "asymptotic") FALSE else which(bws$ixcon) %in% vapply(seq_len(dsf), function(jj) gradient_component_index(i, jj), integer(1L)),
            cat.se.demand = if (plot.behavior != "plot") NULL else if (plot.errors.method != "asymptotic") FALSE else which(bws$ixuno | bws$ixord) %in% vapply(seq_len(dsf), function(jj) gradient_component_index(i, jj), integer(1L)),
            gradient.order = gradient.order,
            tau = tau,
            bws = bws,
            .np.empty.report = .np.empty.report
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
        if (cdf && isTRUE(proper.args$proper.requested)) {
          tobj$proper.requested <- TRUE
          tobj$proper.applied <- FALSE
          tobj$proper.method <- proper.args$proper.method
          tobj$proper.info <- .np_condist_make_reason_info(
            reason = "x_slices_not_repeated",
            supported = FALSE
          )
        }

        
        ## if there are gradients then we need to repeat the process for each component

        eval.extract <- function(obj, jj){
          if (gradients) {
            if (quantreg) quantile_matrix_extract(obj, jj) else obj$congrad[,jj]
          } else if (quantreg) {
            quantile_matrix_extract(obj, jj)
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
            if (quantreg) quantile_error_extract(obj, jj) else obj$congerr[,jj]
          } else if (quantreg) {
            quantile_error_extract(obj, jj)
          } else {
            obj$conderr
          }
        }

        if (plot.behavior != "plot"){
          plot.out[plot.index] = NA
          plot.out[[plot.index]] = tobj
        }

        for (j in seq_len(dsf)){
          grad.j <- gradient_component_index(i, j)
          component.available <- !isTRUE(gradients) || plot.gradient.available[grad.j]
          component.boot.se <- NULL
          component.inference <- NULL
          temp.boot = list()
          temp.all.err <- NULL
          temp.err <- matrix(data = NA, nrow = maxneval, ncol = 3)
          temp.err.arr <- NULL
          temp.eval <- eval.extract(tobj, grad.j)
          multi.eval <- is.matrix(temp.eval)
          if (multi.eval) {
            temp.dens.mat <- matrix(NA_real_, nrow = maxneval,
                                    ncol = ncol(temp.eval),
                                    dimnames = list(NULL, colnames(temp.eval)))
            temp.dens.mat[seq_len(xi.neval), ] <- temp.eval
            temp.dens[seq_len(xi.neval)] <- temp.eval[, 1L]
          } else {
            temp.dens[seq_len(xi.neval)] <- temp.eval
          }
          
          if (plot.errors && component.available){
            if (fitted.shift || quantile.score || quantile.parent || quantile.slope || quantile.rank) {
              slice <- subcol(exdat, ei, i)[seq_len(xi.neval), , drop = FALSE]
              result <- if (quantile.slope || quantile.rank) refit.interval(slice, grad.j) else
                if (quantile.parent) parent.interval(slice) else if (mixed.profile)
                mixed.intervals[[i]] else if (fitted.shift)
                lsq.interval(slice, grad.j) else
                score.interval(slice)
              if (multi.eval) temp.err.arr <- result$err
              else temp.err[seq_len(xi.neval), ] <- result$err
              temp.all.err <- result$all.err
              component.boot.se <- result$se
              if (plot.behavior != "plot") plot.out[[plot.index]]$inference <- result$inference
            } else if (new.conditional) {
              conditional.interval <- .np_conditional_plot_interval(bws,xdat,ydat,
                subcol(exdat,ei,i)[seq_len(xi.neval),,drop=FALSE],eydat[seq_len(xi.neval),,drop=FALSE],cdf,plot.errors.method,
                plot.errors.boot.calibration,
                if(plot.errors.method=="bootstrap") plot.errors.boot.num else gaussian.draws,
                plot.errors.alpha,plot.errors.type,construction=bias.control$construction,
                pointwise=bias.control[["pointwise", exact = TRUE]],
                simultaneous=bias.control[["simultaneous", exact = TRUE]],
                pilot.bandwidth=bias.control[["pilot.bandwidth", exact = TRUE]],
                cdf.constraint=bias.control[["cdf.constraint", exact = TRUE]],
                block.check=bias.control[["block.check", exact = TRUE]],
          proper.control=if (isTRUE(proper.args$proper.requested)) proper.args$proper.control,
          law=plot.errors.boot.method,blocklen=plot.errors.boot.blocklen,block.automatic=conditional.block.automatic)
              temp.err[seq_len(xi.neval),] <- conditional.interval$err
              temp.all.err <- conditional.interval$all.err
              if(plot.behavior!="plot") plot.out[[plot.index]] <-
                .np_conditional_plot_fields(plot.out[[plot.index]],conditional.interval,plot.errors.type)
            } else if (plot.errors.method == "asymptotic") {
              terr.j <- err.extract(tobj, grad.j)
              if (multi.eval) {
                ntau.j <- ncol(terr.j)
                temp.err.arr <- array(
                  NA_real_,
                  dim = c(maxneval, 3L, ntau.j),
                  dimnames = list(NULL, c("lower", "upper", "center"), colnames(terr.j))
                )
                temp.all.err <- vector("list", ntau.j)
                names(temp.all.err) <- colnames(terr.j)
                for (kk in seq_len(ntau.j)) {
                  asym.obj <- .np_plot_asymptotic_error_from_se(
                    se = terr.j[, kk],
                    alpha = plot.errors.alpha,
                    band.type = plot.errors.type,
                    m = xi.neval
                  )
                  if (quantile.joint) {
                    asym.obj <- .np_plot_quantile_interval(asym.obj,
                      bws, xdat, ydat, subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                      tau[kk], temp.eval[, kk], terr.j[, kk],
                      gradient = if (gradients) grad.j else NULL,
                      gradient.order = gradient.order, alpha = plot.errors.alpha,
                      band.type = plot.errors.type, gaussian.draws = gaussian.draws)
                    if (plot.behavior != "plot")
                      plot.out[[plot.index]] <- .np_plot_quantile_band_fields(
                        plot.out[[plot.index]], asym.obj,
                        if (gradients) grad.j else NULL, kk)
                  }
                  temp.err.arr[seq_len(xi.neval), 1:2, kk] <- asym.obj$err
                  temp.all.err[[kk]] <- asym.obj$all.err
                }
              } else {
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
                    gradient = if (gradients) grad.j else NULL,
                    gradient.order = gradient.order, alpha = plot.errors.alpha,
                    band.type = plot.errors.type, gaussian.draws = gaussian.draws)
                  if (plot.behavior != "plot")
                    plot.out[[plot.index]] <- .np_plot_quantile_band_fields(
                      plot.out[[plot.index]], asym.obj, if (gradients) grad.j else NULL)
                }
                if (joint.eligible) {
                  asym.obj <- .np_plot_density_interval(asym.obj,
                    bws, xdat, subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                    terr.j, temp.dens[seq_len(xi.neval)],
                    y = ydat, ey = eydat[seq_len(xi.neval),, drop = FALSE],
                    cdf = cdf, gradient = if (gradients) grad.j else NULL,
                    gradient.order = gradient.order, alpha = plot.errors.alpha,
                    band.type = plot.errors.type, gaussian.draws = gaussian.draws)
                  if (plot.behavior != "plot")
                    plot.out[[plot.index]] <- .np_plot_density_band_fields(
                      plot.out[[plot.index]], asym.obj, gradients, grad.j)
                }
                temp.err[seq_len(xi.neval),1:2] <- asym.obj$err
                temp.all.err <- asym.obj$all.err
              }
            }
            else if (plot.errors.method == "bootstrap"){
              temp.boot.raw <- withCallingHandlers(slice.errors(.ordinary.sd = .ordinary.sd, tol = tol, small = small, itmax = itmax,
                        xdat = xdat,
                        ydat = ydat,
                        exdat = subcol(exdat,ei,i)[seq_len(xi.neval),, drop = FALSE],
                        eydat = eydat[seq_len(xi.neval),, drop = FALSE],
                        cdf = cdf,
                        quantreg = quantreg,
                        tau = tau,
                        gradients = gradients,
                        gradient.order = gradient.order,
                        gradient.index = grad.j,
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
                          gradient.index = grad.j
                        ),
                        bws = bws), np_ordinary_spread = mark.ordinary)
              if (multi.eval) {
                temp.err.arr <- array(
                  NA_real_,
                  dim = c(maxneval, dim(temp.boot.raw[["boot.err"]])[2:3]),
                  dimnames = dimnames(temp.boot.raw[["boot.err"]])
                )
                temp.err.arr[seq_len(xi.neval), , ] <- temp.boot.raw[["boot.err"]]
                temp.all.err <- temp.boot.raw[["boot.all.err"]]
                temp.boot <- temp.boot.raw[["bxp"]]
              } else {
                component.boot.se <- temp.boot.raw[["bootstrap.se", exact = TRUE]]
                if (.ordinary.sd || group.cdf || move || identical(draw.label, "joint-wild-pilot"))
                  component.inference <- temp.boot.raw$inference
                temp.err[seq_len(xi.neval),] <- temp.boot.raw[["boot.err"]]
                temp.all.err <- temp.boot.raw[["boot.all.err"]]
                temp.boot <- temp.boot.raw[["bxp"]]
              }
              if (!multi.eval && !plot.bxp.out){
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
          } else if (plot.behavior == "data" && multi.eval && plot.errors) {
            err.name <- if (gradients) paste("gc", grad.j, "err", sep = "") else "quanterr"
            bias.name <- if (gradients) paste("gc", grad.j, "bias", sep = "") else "bias"
            multi.err <- temp.err.arr[seq_len(xi.neval), , , drop = FALSE]
            plot.out[[plot.index]][[err.name]] <- multi_tau_plotout_err(multi.err)
            plot.out[[plot.index]][[bias.name]] <-
              temp.dens.mat[seq_len(xi.neval), , drop = FALSE] -
              multi.err[, 3L, , drop = TRUE]
            plot.out[[plot.index]]$bxp <- temp.boot
            plot.out[[plot.index]] <- .np_plot_data_publish_target(
              plot.out[[plot.index]], if (gradients) paste0("gradient", grad.j) else "value",
              corrected = if (is.null(multi.err)) NULL else
                matrix(multi.err[, 3L, , drop = FALSE], nrow = xi.neval),
              std_error = if (identical(plot.errors.method, "asymptotic")) err.extract(tobj, grad.j) else NULL,
              bands = if (identical(plot.errors.type, "all")) temp.all.err else NULL,
              boxplot = temp.boot)
          } else if (plot.behavior != "data") {
            plot.layout <- .np_plot_layout_activate(plot.layout)
            .np_plot_variability_panel_begin(engine.ctx$annotation)
            if (multi.eval) {
              multi.err <- if (plot.errors) temp.err.arr[seq_len(xi.neval), , , drop = FALSE] else NULL
              plot_multi_tau(
                ei = ei,
                value = temp.dens.mat[seq_len(xi.neval), , drop = FALSE],
                xi.factor = xi.factor,
                xlab.value = scalar_default(xlab, gen.label(if (xOrY == "x") bws$xnames[i] else bws$ynames[i], paste(toupper(xOrY), i, sep = ""))),
                ylab.value = scalar_default(ylab, if (gradients) conditional_gradient_axis_label(grad.j) else tylabE),
                err = multi.err,
                all.err = temp.all.err
              )
              if (plot.rug && !xi.factor)
                .np_plot_draw_rug_1d(if (xOrY == "x") xdat[,i] else ydat[,i])
              if (plot.behavior != "plot" && plot.errors) {
                err.name <- if (gradients) paste("gc", grad.j, "err", sep = "") else "quanterr"
                bias.name <- if (gradients) paste("gc", grad.j, "bias", sep = "") else "bias"
                plot.out[[plot.index]][[err.name]] <- multi_tau_plotout_err(multi.err)
                plot.out[[plot.index]][[bias.name]] <-
                  temp.dens.mat[seq_len(xi.neval), , drop = FALSE] -
                  multi.err[, 3L, , drop = TRUE]
                plot.out[[plot.index]]$bxp <- temp.boot
                plot.out[[plot.index]] <- .np_plot_data_publish_target(
                  plot.out[[plot.index]], if (gradients) paste0("gradient", grad.j) else "value",
                  corrected = if (is.null(multi.err)) NULL else
                matrix(multi.err[, 3L, , drop = FALSE], nrow = xi.neval),
                  std_error = if (identical(plot.errors.method, "asymptotic")) err.extract(tobj, grad.j) else NULL,
                  bands = if (identical(plot.errors.type, "all")) temp.all.err else NULL,
                  boxplot = temp.boot)
              }
              next
            }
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
            overlay.ok <- isTRUE(quantreg) && isTRUE(plot.data.overlay) && !isTRUE(gradients)
            if (overlay.ok && is.null(ylim))
              plot.args$ylim <- .np_plot_overlay_range(if (is.null(plot.args$ylim)) range(temp.dens, finite = TRUE) else plot.args$ylim,
                                                       ydat[, 1L])
            plot.args$xlab <- scalar_default(xlab, gen.label(if (xOrY == "x") bws$xnames[i] else bws$ynames[i], paste(toupper(xOrY), i, sep = "")))
            plot.args$ylab <- scalar_default(ylab, if (gradients) conditional_gradient_axis_label(grad.j) else tylabE)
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
            if (overlay.ok) {
              overlay.x <- if (xOrY == "x") xdat[, i] else ydat[, i]
              overlay.y <- ydat[, 1L]
              if (xi.factor) {
                data.args <- plot.args
                if (!is.null(data.args$.np.background)) {
                  data.args$panel.first <- data.args$.np.background[[1L]]
                  data.args$.np.background <- NULL
                }
                data.args$f <- NULL
                data.args$z <- NULL
                data.args$x <- overlay.x
                data.args$y <- overlay.y
                data.args$type <- NULL
                data.args$lty <- NULL
                data.args$lwd <- NULL
                data.args$col <- NULL
                do.call(graphics::plot, .np_plot_literal_labels(data.args))
              } else {
                data.args <- plot.args
                data.args$x <- overlay.x
                data.args$y <- overlay.y
                data.args$type <- "p"
                data.args$lty <- NULL
                data.args$lwd <- NULL
                data.args$pch <- scalar_default(data.args$pch, 20)
                data.args$cex <- scalar_default(data.args$cex, 0.5)
                data.args$col <- .np_plot_color("data_overlay")
                do.call(graphics::plot, .np_plot_literal_labels(data.args))
              }
            } else {
              do.call(plot.fun, .np_plot_literal_labels(plot.args))
            }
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
                draw.all.error.types(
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
                draw.vec <- .np_plot_error_draw_vectors(ei, temp.dens, temp.err, plotOnEstimate)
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
                do.call(draw.errors, draw.args)
              }

            }
            if (overlay.ok) {
              line.x <- if (xi.factor) seq_len(length(ei)) else ei
              lines(line.x, temp.dens, type = scalar_default(type, "l"),
                    col = scalar_default(col, par()$col),
                    lty = scalar_default(lty, par()$lty),
                    lwd = scalar_default(lwd, par()$lwd))
            }
          }
        
          if (plot.behavior != "plot" && plot.errors && !multi.eval) {
            err.name <- if (gradients) paste("gc", grad.j, "err", sep = "") else if (quantreg) "quanterr" else "conderr"
            bias.name <- if (gradients) paste("gc", grad.j, "bias", sep = "") else "bias"
            corrected.name <- if (gradients) paste("gc", grad.j, "bias.corrected", sep = "") else "bias.corrected"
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
              plot.out[[plot.index]], if (gradients) paste0("gradient", grad.j) else "value",
              corrected = temp.err[seq_len(xi.neval), 3L],
              std_error = if (fixed.response || gaussian.shift) component.boot.se else if (identical(plot.errors.method, "asymptotic")) err.extract(tobj, grad.j) else component.boot.se,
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
              tol = tol, small = small, itmax = itmax,
              allow.external = TRUE,
              need.errors = plot.behavior != "plot" || plot.errors.method == "asymptotic",
              txdat = xdat,
              tydat = ydat,
              eydat = subcol(eydat,ei,i)[seq_len(xi.neval),, drop = FALSE],
              gradients = gradients,
              lp.first.se.demand = if (plot.behavior != "plot") NULL else FALSE,
              cat.se.demand = if (plot.behavior != "plot") NULL else FALSE,
              tau = tau,
              bws = bws,
              .np.empty.report = .np.empty.report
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

          
          ## if there are gradients then we need to repeat the process for each component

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
            component.boot.se <- NULL
            component.inference <- NULL
            temp.boot = list()
            temp.all.err <- NULL
            temp.dens[seq_len(xi.neval)] <- eval.extract(tobj, j)
            
            if (plot.errors && component.available){
              if (new.conditional) {
              conditional.interval <- .np_conditional_plot_interval(bws,xdat,ydat,
                exdat[seq_len(xi.neval),,drop=FALSE],subcol(eydat,ei,i)[seq_len(xi.neval),,drop=FALSE],cdf,plot.errors.method,
                plot.errors.boot.calibration,
                if(plot.errors.method=="bootstrap") plot.errors.boot.num else gaussian.draws,
                plot.errors.alpha,plot.errors.type,construction=bias.control$construction,
                pointwise=bias.control[["pointwise", exact = TRUE]],
                simultaneous=bias.control[["simultaneous", exact = TRUE]],
                pilot.bandwidth=bias.control[["pilot.bandwidth", exact = TRUE]],
                cdf.constraint=bias.control[["cdf.constraint", exact = TRUE]],
                block.check=bias.control[["block.check", exact = TRUE]],
          proper.control=if (isTRUE(proper.args$proper.requested)) proper.args$proper.control,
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
                temp.boot <- withCallingHandlers(slice.errors(.ordinary.sd = .ordinary.sd, tol = tol, small = small, itmax = itmax,
                          xdat = xdat,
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
                            gradient.index = j
                          ),
                          proper = isTRUE(proper.args$proper.requested),
                          proper.method = proper.args$proper.method,
                          proper.control = proper.args$proper.control,
                          bws = bws), np_ordinary_spread = mark.ordinary)
                component.boot.se <- temp.boot[["bootstrap.se", exact = TRUE]]
                if (.ordinary.sd || group.cdf || move || identical(draw.label, "joint-wild-pilot"))
                  component.inference <- temp.boot$inference
                temp.err[seq_len(xi.neval),] <- temp.boot[["boot.err"]]
                temp.all.err <- temp.boot[["boot.all.err"]]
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
                  draw.all.error.types(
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
                  draw.vec <- .np_plot_error_draw_vectors(ei, temp.dens, temp.err, plotOnEstimate)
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
                  do.call(draw.errors, draw.args)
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
        if (plot.errors && plot.errors.type == "all") {
          y.min <- Inf
          y.max <- -Inf
          for (k in seq_len(tot.dim*dsf)) {
            if (is.null(data.err.all[[k]])) next
            nkeep.k <- nrow(data.err.all[[k]]$pointwise)
            if (nkeep.k == 0) next
            err.block <- data.err[, seq(3*k - 2L, length.out = 3L), drop = FALSE]
            range.k <- .np_plot_panel_error_range(
              estimate = data.eval[, k],
              err = err.block,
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
          y.min <- Inf
          y.max <- -Inf
          for (k in seq_len(tot.dim*dsf)) {
            err.block <- if (plot.errors)
              data.err[, seq(3*k - 2L, length.out = 3L), drop = FALSE]
            else
              NULL
            range.k <- .np_plot_panel_error_range(
              estimate = data.eval[, k],
              err = err.block,
              plot.errors.type = plot.errors.type,
              plotOnEstimate = plotOnEstimate
            )
            y.min <- min(y.min, range.k[1L], na.rm = TRUE)
            y.max <- max(y.max, range.k[2L], na.rm = TRUE)
          }
          if (!is.finite(y.min) || !is.finite(y.max)) {
            y.range <- .np_plot_finite_range(data.eval)
            y.min <- y.range[1L]
            y.max <- y.range[2L]
          }
        }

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
            grad.j <- if (plot.index <= bws$xndim) gradient_component_index(i, j) else j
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
            plot.args$ylab <- scalar_default(ylab, if (gradients) conditional_gradient_axis_label(grad.j) else tylabE)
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
                draw.all.error.types(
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
                draw.vec <- .np_plot_error_draw_vectors(allei[,plot.index], data.eval[,idx], err.block, plotOnEstimate)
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
                do.call(draw.errors, draw.args)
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
