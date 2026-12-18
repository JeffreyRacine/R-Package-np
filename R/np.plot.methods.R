.np_plot_match_coef_index <- function(value, maximum = NULL) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 1L || value > .Machine$integer.max)
    stop("coef.index must be a positive finite numeric scalar", call. = FALSE)
  index <- as.integer(value)
  if (!is.null(maximum) && index > maximum)
    stop(sprintf("coef.index exceeds the %d available coefficients", maximum), call. = FALSE)
  index
}

.np_plot_scalar_match <- function(value, choices, argname) {
  if (is.null(value))
    return(NULL)
  if (length(value) != 1L || is.na(value))
    stop(sprintf("%s must be one of %s",
                 argname,
                 paste(sprintf("\"%s\"", choices), collapse = ", ")),
         call. = FALSE)
  value <- as.character(value)
  if (!(value %in% choices))
    stop(sprintf("%s must be one of %s",
                 argname,
                 paste(sprintf("\"%s\"", choices), collapse = ", ")),
         call. = FALSE)
  value
}

.np_plot_validate_count <- function(value, argname) {
  if (is.null(value))
    return(NULL)
  if (!is.numeric(value) ||
      length(value) != 1L ||
      is.na(value) ||
      !is.finite(value) ||
      value < 1 ||
      value != floor(value))
    stop(sprintf("%s must be a positive integer scalar", argname), call. = FALSE)
  value
}

np_boot_control <- function(nonfixed = c("exact", "frozen"),
                            wild = c("mammen", "rademacher"),
                            blocklen = NULL, ...) {
  if (...length())
    stop("np_boot_control() accepts nonfixed, wild and blocklen; move calibration to plot(interval=), or omit interval for the default", call. = FALSE)
  nonfixed <- match.arg(nonfixed)
  wild <- match.arg(wild)
  blocklen <- .np_plot_validate_count(blocklen, "blocklen")
  structure(
    list(nonfixed = nonfixed, wild = wild, blocklen = blocklen),
    class = "np_boot_control"
  )
}

.np_plot_boot_calibration <- function(control) {
  if (!inherits(control, "np_boot_control") || anyDuplicated(names(control)) ||
      any(!names(control) %in% c("nonfixed", "wild", "blocklen", "calibration")))
    stop("invalid np_boot_control object", call. = FALSE)
  if (!"calibration" %in% names(control)) return("default")
  value <- control[["calibration", exact = TRUE]]
  # Downstream exact comparisons must see the same scalar as the constructor.
  if (is.character(value)) attributes(value) <- NULL
  if (!is.character(value) || length(value) != 1L || is.na(value) ||
      !value %in% c("default", "absolute", "separate-tails", "tail-envelope", "basic-envelope", "basic-local-envelope", "percentile-tails", "symmetric-sd", "asymmetric-sd", "smoothed-percentile", "legacy"))
    stop("invalid bootstrap calibration control", call. = FALSE)
  value
}

.np_plot_legacy_bias_control <- function(calibration, control, family, center, method) {
  if (!identical(calibration, "legacy")) return(control)
  if (!identical(center, "bias-corrected") || !identical(method, "bootstrap"))
    stop('calibration="legacy" requires center="bias-corrected" and errors="bootstrap"', call.=FALSE)
  constructor <- switch(family, regression=np_bias_control,
    density=np_udens_bias_control, distribution=np_udist_bias_control,
    stop("legacy calibration is unavailable for this estimator", call.=FALSE))
  expected <- constructor(construction="legacy")
  if (is.null(control)) return(expected)
  if (!inherits(control, class(expected)) || !is.list(control) ||
      !identical(control[["construction", exact=TRUE]], "legacy"))
    stop("calibration=\"legacy\" conflicts with the supplied nonlegacy bias.control", call.=FALSE)
  control # The family's existing validator checks the complete retained control.
}

.np_plot_calibration_method <- function(value, family) {
  if (identical(value, "symmetric-sd")) return("absolute")
  if (identical(value, "asymmetric-sd"))
    return(if (identical(family, "density")) "percentile-tails" else "separate-tails")
  value
}

np_grid_control <- function(xtrim = NULL, xq = NULL, slices = NULL) {
  if (!is.null(xtrim) &&
      (!is.numeric(xtrim) || length(xtrim) != 2L ||
       any(is.na(xtrim)) || any(xtrim < 0) || any(xtrim > 1) ||
       xtrim[1L] >= xtrim[2L]))
    stop("xtrim must be a numeric length-two vector with 0 <= xtrim[1] < xtrim[2] <= 1",
         call. = FALSE)
  structure(
    list(xtrim = xtrim, xq = xq, slices = slices),
    class = "np_grid_control"
  )
}

np_render_control <- function(style = c("band", "bar"),
                              bar = c("|", "I"),
                              bar.num = NULL) {
  style <- match.arg(style)
  bar <- match.arg(bar)
  bar.num <- .np_plot_validate_count(bar.num, "bar.num")
  structure(
    list(style = style, bar = bar, bar_num = bar.num),
    class = "np_render_control"
  )
}

.np_plot_dot_names <- function(dots_call) {
  if (is.null(dots_call) || length(dots_call) == 0L)
    return(character())
  nms <- names(dots_call)
  if (is.null(nms))
    rep.int("", length(dots_call))
  else
    nms
}

.np_plot_reject_retired_spelling <- function(dots_call, replacements) {
  retired <- chartr(".", "_", replacements)
  bad <- intersect(.np_plot_dot_names(dots_call), retired)
  .np_plot_stop_unused_args(bad, replacements)
}

.np_plot_stop_unused_args <- function(bad, allowed) {
  bad <- unique(bad[nzchar(bad)])
  if (!length(bad))
    return(invisible(NULL))
  msg <- if (length(bad) == 1L)
    sprintf("unused plot argument: %s", bad)
  else
    sprintf("unused plot arguments: %s", paste(bad, collapse = ", "))
  close <- vapply(bad, function(x) {
    d <- utils::adist(x, allowed, partial = FALSE, ignore.case = FALSE)
    if (!length(d))
      return(NA_character_)
    i <- which.min(d)
    if (is.finite(d[i]) && d[i] <= max(2L, floor(nchar(x) / 3L)))
      allowed[i]
    else
      NA_character_
  }, character(1L))
  close <- unique(stats::na.omit(close))
  if (length(close))
    msg <- paste0(msg, "; did you mean ",
                  paste(close, collapse = " or "), "?")
  stop(msg, call. = FALSE)
}

.np_plot_reject_unconstructed_grid <- function(dots, context, hint,
                                               controls = c("xtrim", "xq", "neval")) {
  bad <- controls[vapply(controls, function(nm)
    !is.null(dots[[nm, exact = TRUE]]), logical(1L))]
  ctrl <- dots[["grid.control", exact = TRUE]]
  if (!is.null(ctrl)) {
    if (!inherits(ctrl, "np_grid_control"))
      stop("grid.control must be created by np_grid_control()", call. = FALSE)
    fields <- c("xtrim", "xq", "slices")
    fields <- fields[vapply(fields, function(nm)
      !is.null(ctrl[[nm, exact = TRUE]]), logical(1L))]
    if (length(fields))
      bad <- c(bad, paste0("grid.control$", fields))
  }
  if (length(bad))
    stop(sprintf("%s does not construct a grid; unsupported controls: %s; %s",
                 context, paste(bad, collapse = ", "), hint), call. = FALSE)
  invisible(NULL)
}

.np_plot_par_arg_names <- function() {
  setdiff(
    get(".Pars", envir = asNamespace("graphics"), inherits = FALSE),
    c("cin", "cra", "csi", "cxy", "din", "page")
  )
}

.np_plot_graphics_arg_names <- function() {
  unique(c(
    setdiff(names(formals(graphics::plot.default)), c("x", "y", "...")),
    .np_plot_par_arg_names(),
    "panel.first", "panel.last", "zlab", "zlim", "theta", "phi", "border",
    "view", "type", "lty", "lwd", "col", "pch", "cex", "main", "sub",
    "xlab", "ylab", "xlim", "ylim"
  ))
}

.np_plot_canonical_arg_names <- function() {
  c("errors", "band", "alpha", "bootstrap", "B", "center",
    "output", "data.overlay", "data.rug", "layout", "legend",
    "factor.boxplot", "boxplot.outliers", "coef.index",
    "common.scale", "proper.method", "proper.control",
    "renderer", "neval", "perspective",
    "boot.control", "grid.control", "render.control")
}

.np_plot_legacy_arg_names <- function() {
  c("plot.errors.method", "plot.errors.type", "plot.errors.alpha",
    "plot.errors.boot.method", "plot.errors.boot.num",
    "plot.errors.boot.nonfixed", "plot.errors.boot.wild",
    "plot.errors.boot.blocklen", "plot.errors.center",
    "plot.errors.style", "plot.errors.bar", "plot.errors.bar.num",
    "plot.behavior", "gradient", "persp", "plot.par.mfrow",
    "plot.data.overlay", "plot.rug", "plot.bxp", "plot.bxp.out",
    "behavior")
}

.np_plot_engine_for_bws <- function(bws) {
  cls <- class(bws)
  if ("rbandwidth" %in% cls)
    return(.np_plot_rbandwidth_engine)
  if ("conbandwidth" %in% cls)
    return(.np_plot_conbandwidth_engine)
  if ("condbandwidth" %in% cls)
    return(.np_plot_condbandwidth_engine)
  if ("plbandwidth" %in% cls)
    return(.np_plot_plbandwidth_engine)
  if ("sibandwidth" %in% cls)
    return(.np_plot_sibandwidth_engine)
  if ("scbandwidth" %in% cls)
    return(.np_plot_scbandwidth_engine)
  if ("dbandwidth" %in% cls)
    return(.np_plot_dbandwidth_engine)
  if ("bandwidth" %in% cls)
    return(.np_plot_bandwidth_engine)
  NULL
}

.np_plot_allowed_engine_args <- function(method = NULL, bws = NULL) {
  if (!is.null(method) && identical(method, .np_plot_compat_dispatch))
    method <- .np_plot_engine_for_bws(bws)
  if (is.null(method))
    return(character())
  internal <- c("bws", "...", ".np.empty.report", ".np.shape", ".np.response.pilot",
                ".np.structural.training", ".ordinary.sd", ".require.sd", ".np.group.cdf", ".np.index.pilot", ".np.move")
  args <- setdiff(names(formals(method)), internal)
  if (identical(method, .np_plot_sibandwidth_engine))
    args <- c(args, "gradient.order", "direction.refit")
  args
}

.np_plot_validate_public_dots <- function(dots_call,
                                          method = NULL,
                                          bws = NULL,
                                          context = "plot") {
  dot.names <- .np_plot_dot_names(dots_call)
  if (context %in% c("plot.npregression","plot.rbandwidth") &&
      "plot.errors.boot.calibration" %in% dot.names)
    stop("for regression replace plot.errors.boot.calibration with interval",call.=FALSE)
  .np_plot_check_public_names(dot.names)
  if ("data" %in% dot.names) {
    data.owner <- if (identical(method, .np_plot_compat_dispatch))
      .np_plot_engine_for_bws(bws) else method
    if (identical(data.owner, .np_plot_bandwidth_engine) ||
        identical(data.owner, .np_plot_dbandwidth_engine) ||
        identical(data.owner, .np_plot_rbandwidth_engine) ||
        identical(data.owner, .np_plot_conbandwidth_engine) ||
        identical(data.owner, .np_plot_condbandwidth_engine) ||
        identical(data.owner, .np_plot_scbandwidth_engine) ||
        identical(data.owner, .np_plot_sibandwidth_engine))
      .np_plot_data_error()
  }
  if (any(!nzchar(dot.names)))
    stop(sprintf("unnamed plot arguments are not supported for %s", context),
         call. = FALSE)
  regression <- context %in% c("plot.npregression", "plot.rbandwidth")
  if (regression && "intervals" %in% dot.names)
    stop("unused plot argument: intervals; did you mean interval?", call. = FALSE)
  if ("intervals" %in% dot.names)
    stop("unused plot argument: intervals; did you mean errors?",
         call. = FALSE)
  if ("boot" %in% dot.names)
    stop("unused plot argument: boot; did you mean bootstrap?",
         call. = FALSE)
  if ("bands" %in% dot.names)
    stop("unused plot argument: bands; did you mean band?",
         call. = FALSE)
  canonical <- .np_plot_canonical_arg_names()
  if (regression || context %in% names(.np_plot_interval_families)) canonical <- c(canonical, "interval")
  engine <- .np_plot_allowed_engine_args(method = method, bws = bws)
  engine <- setdiff(engine, .np_plot_legacy_arg_names())
  allowed <- unique(c(canonical, "random.seed", engine,
                      .np_plot_graphics_arg_names(),
                      .np_plot_rgl_prefixed_arg_names()))
  bad <- setdiff(dot.names[nzchar(dot.names)], allowed)
  .np_plot_stop_unused_args(bad, allowed)
  invisible(NULL)
}

.np_plot_set_normalized_arg <- function(dots, public, internal, value) {
  same <- !is.null(dots[[internal]]) &&
    isTRUE(all.equal(dots[[internal]], value, check.attributes = FALSE))
  if (!is.null(dots[[internal]]) && !same)
    stop(sprintf("conflicting plot arguments: %s and %s specify different values",
                 public, internal),
         call. = FALSE)
  dots[[internal]] <- value
  dots
}

.np_plot_match_layout <- function(value) {
  if (is.logical(value)) {
    if (length(value) != 1L || is.na(value))
      stop("layout must be TRUE/FALSE or one of \"auto\", \"current\"",
           call. = FALSE)
    return(isTRUE(value))
  }
  layout <- .np_plot_scalar_match(value, c("auto", "current"), "layout")
  identical(layout, "auto")
}

.np_plot_center_needs_bootstrap <- function(center, method,
                                             allow_asymptotic_bias = FALSE) {
  !(identical(method, "asymptotic") &&
      (identical(center, "estimate") || allow_asymptotic_bias))
}

.np_plot_normalize_public_dots <- function(dots, context = "plot", allow_asymptotic_bias = FALSE,
                                            allow_smoothed_q6 = FALSE, allow_smoothed_beta_binomial = FALSE,
                                            allow_basic_local_envelope = FALSE, structural.bands = FALSE,
                                            quantile.bws = NULL) {
  dots <- .np_plot_unique_args(dots)
  if (context %in% names(.np_plot_interval_families))
    dots <- .np_plot_family_interval_request(dots, .np_plot_interval_families[[context]], structural.bands, quantile.bws)
  if (identical(dots[["bootstrap", exact=TRUE]], "smoothed-q6") ||
      identical(dots[["plot.errors.boot.method", exact=TRUE]], "smoothed-q6"))
    .np_udens_q6_options(dots, allow_smoothed_q6)
  if (identical(dots[["bootstrap",exact=TRUE]],"smoothed-beta-binomial") ||
      identical(dots[["plot.errors.boot.method",exact=TRUE]],"smoothed-beta-binomial"))
    .np_udens_bb_options(dots,allow_smoothed_beta_binomial)
  supplied <- names(dots)
  has <- function(x) x %in% supplied

  if (has("intervals"))
    stop("unused plot argument: intervals; did you mean errors?", call. = FALSE)
  if (has("boot"))
    stop("unused plot argument: boot; did you mean bootstrap?", call. = FALSE)
  if (has("bands"))
    stop("unused plot argument: bands; did you mean band?", call. = FALSE)

  if (has("errors")) {
    errors <- .np_plot_scalar_match(dots$errors,
                                    c("none", "bootstrap", "asymptotic"),
                                    "errors")
    dots$errors <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "errors",
                                        "plot.errors.method", errors)
  }
  if (has("band")) {
    band <- .np_plot_scalar_match(dots$band,
                                  c("pmzsd", "pointwise", "bonferroni",
                                    "simultaneous", "all"),
                                  "band")
    dots$band <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "band",
                                        "plot.errors.type", band)
  }
  if (has("alpha")) {
    alpha <- dots$alpha
    if (!is.numeric(alpha) || length(alpha) != 1L ||
        is.na(alpha) || alpha <= 0 || alpha >= 0.5)
      stop("alpha must lie in (0, 0.5)", call. = FALSE)
    dots$alpha <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "alpha",
                                        "plot.errors.alpha", alpha)
  }
  if (has("bootstrap")) {
    if (is.list(dots$bootstrap))
      stop("unused plot argument: bootstrap list; use scalar bootstrap, B, and boot.control",
           call. = FALSE)
    bootstrap <- .np_plot_scalar_match(dots$bootstrap,
                                       c("wild", "inid", "fixed", "geom", "residual", "conditional-pilot", "smoothed-q6", "smoothed-beta-binomial"),
                                       "bootstrap")
    dots$bootstrap <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "bootstrap",
                                        "plot.errors.boot.method", bootstrap)
    # Scalar normalization can remove names/classes; recheck the explicit Q6 tuple.
    if (identical(bootstrap, "smoothed-q6"))
      .np_udens_q6_options(dots, allow_smoothed_q6)
    if (identical(bootstrap,"smoothed-beta-binomial"))
      .np_udens_bb_options(dots,allow_smoothed_beta_binomial)
  }
  if (has("B")) {
    B <- dots$B
    if (inherits(dots[["bias.control",exact=TRUE]],"np_conditional_bias_control") &&
        (!is.numeric(B) || length(B)!=1L || !is.finite(B) || B<2 || B!=floor(B) || B>.Machine$integer.max))
      stop("conditional inference B must be an integer from 2 through .Machine$integer.max",call.=FALSE)
    if (!is.numeric(B) || length(B) != 1L || is.na(B) || B < 1)
      stop("B must be a positive numeric scalar", call. = FALSE)
    dots$B <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "B",
                                        "plot.errors.boot.num", as.integer(B))
  }
  if (has("center")) {
    center <- .np_plot_scalar_match(dots$center,
                                    c("estimate", "bias-corrected"),
                                    "center")
    dots$center <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "center",
                                        "plot.errors.center", center)
  }
  if (has("output")) {
    output <- .np_plot_scalar_match(dots$output,
                                    c("plot", "data", "plot-data"),
                                    "output")
    if (identical(output, "both"))
      output <- "plot-data"
    dots$output <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "output",
                                        "plot.behavior", output)
  }
  if (has("behavior")) {
    behavior <- .np_plot_scalar_match(dots$behavior,
                                      c("plot", "plot-data", "data"),
                                      "behavior")
    dots$behavior <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "behavior",
                                        "plot.behavior", behavior)
  }
  if (has("data.overlay")) {
    data_overlay <- .np_plot_match_flag(dots$data.overlay, "data.overlay")
    dots$data.overlay <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "data.overlay",
                                        "plot.data.overlay", data_overlay)
  }
  if (has("data.rug")) {
    data_rug <- .np_plot_match_flag(dots$data.rug, "data.rug")
    dots$data.rug <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "data.rug",
                                        "plot.rug", data_rug)
  }
  if (has("layout")) {
    layout <- .np_plot_match_layout(dots$layout)
    dots$layout <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "layout",
                                        "plot.par.mfrow", layout)
  }
  if (has("factor.boxplot")) {
    factor_boxplot <- .np_plot_match_flag(dots$factor.boxplot,
                                          "factor.boxplot")
    dots$factor.boxplot <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "factor.boxplot",
                                        "plot.bxp", factor_boxplot)
  }
  if (has("boxplot.outliers")) {
    boxplot_outliers <- .np_plot_match_flag(dots$boxplot.outliers,
                                            "boxplot.outliers")
    dots$boxplot.outliers <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "boxplot.outliers",
                                        "plot.bxp.out", boxplot_outliers)
  }
  if (has("coef.index"))
    dots$coef.index <- .np_plot_match_coef_index(dots$coef.index)
  if (has("common.scale"))
    dots$common.scale <- .np_plot_match_flag(dots$common.scale, "common.scale")
  if (has("perspective")) {
    perspective <- isTRUE(dots$perspective)
    dots$perspective <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "perspective",
                                        "perspective", perspective)
  }
  if (has("boot.control")) {
    if (!inherits(dots$boot.control, "np_boot_control"))
      stop("boot.control must be created by np_boot_control()", call. = FALSE)
    ctrl <- dots$boot.control
    calibration <- .np_plot_boot_calibration(ctrl)
    dots$boot.control <- NULL
    if (calibration != "default")
      dots <- .np_plot_set_normalized_arg(dots, "boot.control$calibration",
                                          "plot.errors.boot.calibration", calibration)
    dots <- .np_plot_set_normalized_arg(dots, "boot.control$nonfixed",
                                        "plot.errors.boot.nonfixed",
                                        ctrl$nonfixed)
    dots <- .np_plot_set_normalized_arg(dots, "boot.control$wild",
                                        "plot.errors.boot.wild",
                                        ctrl$wild)
    if (!is.null(ctrl$blocklen))
      dots <- .np_plot_set_normalized_arg(dots, "boot.control$blocklen",
                                          "plot.errors.boot.blocklen",
                                          ctrl$blocklen)
  }
  if (has("grid.control")) {
    if (!inherits(dots$grid.control, "np_grid_control"))
      stop("grid.control must be created by np_grid_control()", call. = FALSE)
    ctrl <- dots$grid.control
    dots$grid.control <- NULL
    if (!is.null(ctrl$xtrim)) {
      # These owners interpret a direct pair as lower/upper probabilities.
      # Elsewhere a numeric vector can mean per-variable symmetric trimming.
      if (context %in% c("plot.singleindex", "plot.sibandwidth", "plot.conmode") &&
          is.numeric(dots$xtrim) && length(dots$xtrim) == 2L)
        dots$xtrim <- structure(list(probs = dots$xtrim),
                                class = "np_plot_trim_range")
      dots <- .np_plot_set_normalized_arg(dots, "grid.control$xtrim",
                                          "xtrim", structure(list(probs = ctrl$xtrim),
                                            class = "np_plot_trim_range"))
    }
    if (!is.null(ctrl$xq))
      dots <- .np_plot_set_normalized_arg(dots, "grid.control$xq",
                                          "xq", ctrl$xq)
    if (!is.null(ctrl$slices))
      stop(sprintf("grid.control$slices is not yet supported for %s", context),
           call. = FALSE)
  }
  if (has("render.control")) {
    if (!inherits(dots$render.control, "np_render_control"))
      stop("render.control must be created by np_render_control()", call. = FALSE)
    ctrl <- dots$render.control
    dots$render.control <- NULL
    dots <- .np_plot_set_normalized_arg(dots, "render.control$style",
                                        "plot.errors.style", ctrl$style)
    dots <- .np_plot_set_normalized_arg(dots, "render.control$bar",
                                        "plot.errors.bar", ctrl$bar)
    if (!is.null(ctrl$bar_num))
      dots <- .np_plot_set_normalized_arg(dots, "render.control$bar_num",
                                          "plot.errors.bar.num", ctrl$bar_num)
  }

  method <- if (!is.null(dots$plot.errors.method))
    as.character(dots$plot.errors.method)[1L]
  else
    "none"
  # An explicit quantile score construction owns its Gaussian approximation.
  quantile.score <- isTRUE(dots[[".np.interval.request", exact = TRUE]]$interval %in% c("score-envelope", "cdf-inversion")) &&
    (identical(context, "plot.qregression") || isTRUE(dots[["quantreg", exact = TRUE]]))
  lsq.gaussian <- identical(context, "plot.lsqregression") &&
    isTRUE(dots[[".np.interval.request",exact=TRUE]]$interval %in% c("symmetric-sd","normal-sd","smoothing-envelope","sd"))
  allow_asymptotic_bias <- allow_asymptotic_bias || quantile.score || lsq.gaussian
  boot.only <- c("plot.errors.boot.method", "plot.errors.boot.num",
                 "plot.errors.boot.nonfixed", "plot.errors.boot.wild",
                 "plot.errors.boot.blocklen", "plot.errors.boot.calibration")
  center.only <- if (.np_plot_center_needs_bootstrap(
    dots[["plot.errors.center", exact = TRUE]], method, allow_asymptotic_bias))
    c("center", "plot.errors.center") else character()
  boot.supplied <- any(c("bootstrap", "B", "boot.control", boot.only) %in% supplied)
  if (any(center.only %in% supplied) && !boot.supplied && identical(method, "asymptotic")) {
    if (identical(context, "plot.qregression") && isTRUE(dots[["gradients", exact = TRUE]]))
      stop("asymptotic bias correction is unavailable for conditional quantile derivatives and factor contrasts",
           call. = FALSE)
    stop(sprintf("asymptotic bias correction is unavailable for this %s request", context),
         call. = FALSE)
  }
  boot.supplied <- boot.supplied || any(center.only %in% supplied)
  if (!identical(method, "bootstrap") && boot.supplied)
    stop("bootstrap controls require errors = \"bootstrap\"",
         call. = FALSE)
  error.only <- c("plot.errors.type", "plot.errors.alpha",
                  "plot.errors.style", "plot.errors.bar",
                  "plot.errors.bar.num")
  if (identical(dots[["plot.errors.boot.calibration", exact=TRUE]], "basic-local-envelope") &&
      !isTRUE(allow_basic_local_envelope))
    stop("basic-local-envelope calibration requires bias-corrected regression", call.=FALSE)
  error.supplied <- any(c("band", "alpha", "render.control",
                          error.only) %in% supplied)
  if (identical(method, "none") && error.supplied)
    stop("band, alpha, and interval rendering controls require errors != \"none\"",
         call. = FALSE)

  dots
}

.npRmpi_plot_bandwidth <- function(bws) {
  # Plot entry still removes dispatch tags, but may reuse the caller's handle.
  # The unchanged resolver verifies full identity and ownership at each use.
  fields <- .npRmpi_lease_handle_fields(bws)
  handle <- if (!is.null(fields))
    attr(bws, "npRmpi.autodispatch.lease", exact = TRUE) else NULL
  value <- .npRmpi_autodispatch_untag(bws)
  if (!is.null(handle)) attr(value, "npRmpi.autodispatch.lease") <- handle
  value
}

.np_plot_call_method <- function(method, bws, ..., where = "plot()",
                                 .plot_dots_call = NULL, .np.reg.request = NULL,
                                 .np.public.names = names(.plot_dots_call),
                                 .plot_context = where) {
  .np_shape_guard(bws)
  .np_plot_validate_public_dots(
    .plot_dots_call,
    method = method,
    bws = bws,
    context = .plot_context
  )
  dots <- .np_plot_unique_args(list(...))
  if (identical(dots[["errors"]], "rank")) {
    if (inherits(bws, "dbandwidth"))
      return(.np_udist_rank_plot(bws, dots, .np.public.names))
    if (inherits(bws, "condbandwidth") && isTRUE(dots[["quantreg", exact = TRUE]]))
      return(.np_qreg_rank_plot(bws, dots, .np.public.names))
  }
  if (identical(.plot_context,"plot.rbandwidth")) {
    resolved <- .np_reg_interval_request(dots)
    dots <- resolved$dots
    .np.reg.request <- resolved$request
  }
  index.auto <- inherits(bws, "sibandwidth") && !"direction.refit" %in% names(dots) &&
    .np_plot_index_default(bws, dots)
  index.refit <- index.auto
  if ("direction.refit" %in% names(dots)) {
    index.refit <- dots[["direction.refit"]]
    if (!inherits(bws, "sibandwidth") || !is.logical(index.refit) ||
        length(index.refit) != 1L || is.na(index.refit) || !is.null(dim(index.refit)))
      stop("direction.refit requires a single TRUE or FALSE for a single-index plot.", call. = FALSE)
    dots[["direction.refit"]] <- NULL
    if (index.refit && !.np_plot_index_structural_request(bws, dots))
      stop("direction.refit = TRUE requires a supported bias-corrected single-index band without an affine shape restriction.", call. = FALSE)
  }
  structural.bands <- .np_plot_structural_request(bws, dots)
  if (isTRUE(dots$coef)) {
    # Fitted wrappers have already normalized these request fields; bandwidth
    # wrappers have not. Apply the same display-only policy at this shared owner.
    coefficient.errors <- dots[["errors", exact = TRUE]]
    if (is.null(coefficient.errors))
      coefficient.errors <- dots[["plot.errors.method", exact = TRUE]]
    coefficient.inference.args <- c("band", "alpha", "center", "bootstrap", "B",
      "boot.control", "bias.control", "plot.errors.type", "plot.errors.alpha",
      "plot.errors.center", "plot.errors.boot.method", "plot.errors.boot.num",
      "plot.errors.boot.nonfixed", "plot.errors.boot.wild",
      "plot.errors.boot.blocklen", "plot.errors.boot.calibration")
    coefficient.inference <- !is.null(dots[["interval", exact = TRUE]]) ||
      any(coefficient.inference.args %in% names(dots))
    if (inherits(bws, "scbandwidth") && !structural.bands &&
        ((!is.null(coefficient.errors) && !identical(coefficient.errors, "none")) ||
         coefficient.inference))
      stop("smooth coefficient displays do not implement confidence intervals; use errors='none'", call. = FALSE)
    if (inherits(bws, "plbandwidth") && coefficient.inference && !structural.bands)
      stop("parametric coefficient bars show one standard error; band/alpha/calibration requests are not supported", call. = FALSE)
  }
  if (!is.null(dots[["bias.control", exact = TRUE]]))
    .np_udist_score_scope(dots[["bias.control", exact = TRUE]], inherits(bws, "dbandwidth"))
  if (.plot_context %in% c("plot.conbandwidth", "plot.condbandwidth"))
    dots <- .np_conditional_default(bws, dots)
  conditional.optin <- inherits(dots[["bias.control", exact=TRUE]], "np_conditional_bias_control")
  if (conditional.optin && !inherits(bws,c("conbandwidth","condbandwidth")))
    stop("np_conditional_bias_control requires conditional density/distribution plots",call.=FALSE)
  dots <- .np_plot_normalize_public_dots(dots, context = .plot_context,
    quantile.bws = bws,
    allow_basic_local_envelope = inherits(bws, "rbandwidth"),
    allow_smoothed_q6 = inherits(bws, "bandwidth"),
    allow_smoothed_beta_binomial = inherits(bws, "bandwidth"),
    structural.bands = structural.bands || index.refit,
    allow_asymptotic_bias = structural.bands || index.refit || conditional.optin || identical(method, .np_plot_rbandwidth_engine) ||
      identical(method, .np_plot_bandwidth_engine) ||
      identical(method, .np_plot_dbandwidth_engine) ||
      (identical(method, .np_plot_compat_dispatch) &&
       (inherits(bws, "rbandwidth") || inherits(bws, "bandwidth") ||
        inherits(bws, "dbandwidth"))))
  selection <- dots[[".np.interval.request", exact = TRUE]]
  if (inherits(bws, "bandwidth") && isTRUE(selection$interval %in% c("symmetric-sd", "asymmetric-sd")) &&
      !"band" %in% selection$supplied && identical(dots$plot.errors.method, "bootstrap")) {
    control <- dots[["bias.control", exact = TRUE]]
    center <- dots$plot.errors.center
    calibration <- dots$plot.errors.boot.calibration
    if (.np_udens_compact_request(bws, control, center, "bootstrap", calibration, TRUE) ||
        .np_udens_compact_q2_request(bws, control, center, "bootstrap", "pointwise", calibration, TRUE) ||
        .np_udens_fgd_request(bws, control, center, "bootstrap", calibration) ||
        .np_udens_beta_request(bws, control, center, "bootstrap"))
      stop("this bounded density bootstrap construction requires an explicit band scope", call. = FALSE)
  }
  if (identical(dots[["plot.errors.boot.method", exact=TRUE]], "smoothed-q6"))
    .np_udens_q6_public_spec(bws, dots[["plot.errors.boot.calibration", exact=TRUE]],
      dots[["plot.errors.type", exact=TRUE]])
  if (identical(dots[["plot.errors.boot.method",exact=TRUE]],"smoothed-beta-binomial"))
    .np_udens_bb_spec(bws)
  quantile.score <- inherits(bws, "condbandwidth") && isTRUE(dots[["quantreg", exact = TRUE]]) &&
    identical(selection$interval, "score-envelope") &&
    identical(dots[["plot.errors.boot.calibration", exact = TRUE]], "score-envelope")
  if (!is.null(dots[["plot.errors.boot.calibration", exact = TRUE]]) &&
      !inherits(bws, c("rbandwidth", "bandwidth", "dbandwidth")) && !conditional.optin && !quantile.score && !structural.bands && !index.refit)
    stop("explicit bootstrap calibration currently requires bias-corrected regression or supported density/distribution inference", call. = FALSE)
  if (isTRUE(dots[["plot.errors.boot.calibration", exact = TRUE]] %in%
             c("basic-envelope", "basic-local-envelope")) &&
      !inherits(bws, "rbandwidth"))
    stop("basic-envelope calibration requires bias-corrected regression", call. = FALSE)
  if (isTRUE(dots[["plot.errors.boot.calibration", exact = TRUE]] %in% "percentile-tails") &&
      !inherits(bws, "bandwidth"))
    stop("percentile density calibration requires supported density inference", call. = FALSE)
  if (identical(dots[["plot.errors.boot.method", exact = TRUE]], "residual") &&
      !(inherits(bws, "rbandwidth") &&
        identical(dots[["plot.errors.boot.calibration", exact = TRUE]], "smoothed-percentile")))
    stop('bootstrap="residual" requires bias-corrected regression with interval="outer-calibrated-percentile"', call. = FALSE)
  if (identical(dots[["plot.errors.boot.method", exact=TRUE]], "conditional-pilot") &&
      !conditional.optin && !isTRUE(selection[["response.draws"]]))
    stop('bootstrap="conditional-pilot" requires np_conditional_bias_control()',call.=FALSE)
  random.seed <- if (!is.null(dots$random.seed)) dots$random.seed else 42L
  dots$random.seed <- NULL

  # Keep backward compatibility with legacy plot argument aliases.
  gradient.alias <- dots[["gradient", exact = TRUE]]
  gradients.alias <- dots[["gradients", exact = TRUE]]
  if (!is.null(gradient.alias) && is.null(gradients.alias)) {
    dots[["gradients"]] <- gradient.alias
  }
  dots[["gradient"]] <- NULL

  if (!is.null(dots$persp) && is.null(dots$perspective)) {
    dots$perspective <- dots$persp
  }
  dots$persp <- NULL

  if (!is.null(dots$plot.rug)) {
    dots$plot.rug <- .np_plot_match_flag(dots$plot.rug, "data.rug")
    if (isTRUE(dots$plot.rug) &&
        !identical(method, .np_plot_rbandwidth_engine) &&
        !identical(method, .np_plot_bandwidth_engine) &&
        !identical(method, .np_plot_dbandwidth_engine) &&
        !identical(method, .np_plot_conbandwidth_engine) &&
        !identical(method, .np_plot_condbandwidth_engine) &&
        !identical(method, .np_plot_plbandwidth_engine) &&
        !identical(method, .np_plot_scbandwidth_engine) &&
        !identical(method, .np_plot_sibandwidth_engine) &&
        !identical(method, .np_plot_compat_dispatch)) {
      stop("plot.rug=TRUE is not yet implemented for this plot route.",
           call. = FALSE)
    }
  }

  if (!is.null(dots$renderer)) {
    dots$renderer <- .np_plot_match_renderer(dots$renderer)
    if (identical(dots$renderer, "rgl") &&
        !identical(method, .np_plot_rbandwidth_engine) &&
        !identical(method, .np_plot_bandwidth_engine) &&
        !identical(method, .np_plot_dbandwidth_engine) &&
        !identical(method, .np_plot_conbandwidth_engine) &&
        !identical(method, .np_plot_condbandwidth_engine) &&
        !identical(method, .np_plot_scbandwidth_engine) &&
        !identical(method, .np_plot_plbandwidth_engine) &&
        !identical(method, .np_plot_compat_dispatch)) {
      stop("renderer='rgl' is not yet implemented for this plot route. Use renderer='base'.",
           call. = FALSE)
    }
    if (identical(dots$renderer, "rgl") && is.null(dots$view))
      dots$view <- "fixed"
  }

  .npRmpi_require_active_slave_pool(where = where)
  .npRmpi_guard_no_auto_object_in_manual_bcast(bws, where = where)

  if (isTRUE(.npRmpi_autodispatch_called_from_bcast())) {
    req.method <- if (!is.null(dots$plot.errors.method) &&
                      length(dots$plot.errors.method) >= 1L &&
                      !is.na(dots$plot.errors.method[1L])) {
      as.character(dots$plot.errors.method[1L])
    } else {
      NA_character_
    }
    if (identical(req.method, "bootstrap")) {
      stop(
        sprintf(
          "%s cannot run errors=\"bootstrap\" inside mpi.bcast.cmd(...); call plot(...) from master context with npRmpi.autodispatch=TRUE",
          where
        ),
        call. = FALSE
      )
    }
  }

  family.request <- dots[[".np.interval.request", exact = TRUE]]
  if (isTRUE(family.request[["ordinary.bootstrap.sd"]])) dots$.ordinary.sd <- TRUE
  if (inherits(bws, "scbandwidth") && !structural.bands && isTRUE(dots[["gradients"]]) &&
      identical(dots[["plot.errors.method"]], "bootstrap") &&
      identical(dots[["plot.errors.center"]], "bias-corrected") &&
      !is.null(family.request) && is.null(family.request[["interval"]]) &&
      !"interval" %in% family.request[["supplied"]] && is.null(dots[["bias.control"]]) &&
      !isTRUE(dots[["plot.bxp"]]) && !isTRUE(dots[["coef"]]) &&
      is.null(bws[["zdati"]]) && is.null(bws[["bw.fitted"]]) &&
      identical(bws[["pmethod"]], "Manual") && identical(bws[["scaling"]], FALSE) &&
      identical(bws[["type"]], "fixed") && identical(bws[["regtype"]], "lc") &&
      identical(bws[["ckertype"]], "gaussian") && isTRUE(bws[["ckerorder"]] == 2) &&
      identical(bws[["ckerbound"]], "none") && isTRUE(bws[["ncon"]] == 1) &&
      !isTRUE(attr(bws, "np.plot.shape.affine", exact = TRUE)))
    attr(bws, "np.plot.wild.correction") <- TRUE
  if (isTRUE(family.request[["median.roots"]]))
    dots$plot.errors.boot.calibration <- paste0("median-root-", family.request$interval)
  if (isTRUE(family.request[["marginal.draws"]]))
    dots$plot.errors.boot.calibration <- paste0("donor-", family.request$interval)
  if (isTRUE(family.request[["conditional.gaussian.sd"]]))
    dots$plot.errors.boot.calibration <- "coordinate-sd"
  if (isTRUE(family.request[["response.draws"]])) {
    dots$.np.response.pilot <- is.null(dots[["bias.control"]])
    dots$plot.errors.boot.method <- "conditional-pilot"
    dots$plot.errors.boot.calibration <- paste0("response-", family.request$interval)
  } else if (inherits(bws, c("conbandwidth", "condbandwidth")) && .np_conditional_response_default(bws, dots, family.request))
    dots$.np.response.pilot <- TRUE
  strict.percentile <- identical(family.request[["interval"]], "percentile") &&
    identical(dots[["plot.errors.center"]], "bias-corrected") &&
    identical(dots[["plot.errors.method"]], "bootstrap")
  if (strict.percentile && identical(bws[["type"]], "fixed") &&
      isTRUE(dots[["plot.errors.boot.method"]] %in% c("inid", "fixed", "geom"))) {
    conditional <- inherits(bws, c("conbandwidth", "condbandwidth")) &&
      !isTRUE(dots[["quantreg"]])
    if ((inherits(bws, "sibandwidth") && !index.refit) ||
        (conditional && is.null(dots[["bias.control"]]) && !isTRUE(dots[[".np.response.pilot"]])))
      .np_plot_percentile_correction_error()
  }
  if (inherits(bws, "pljointbandwidth") && !structural.bands && !is.null(family.request$interval)) {
    if (!identical(family.request$interval, "normal-sd"))
      stop("joint CV plots support the normal-sd selector or the default fixed-tuning interval", call. = FALSE)
    attr(bws, "np.plot.normal.sd") <- TRUE
  }
  if (inherits(bws, "condbandwidth") && !is.null(family.request) &&
      is.null(family.request[["interval"]]) && !isTRUE(dots[["quantreg"]]) &&
      identical(dots[["plot.errors.center"]], "bias-corrected") &&
      identical(dots[["plot.errors.method"]], "bootstrap") &&
      isTRUE(bws[["xnord"]] == 1L && bws[["xndim"]] == 1L && bws[["yncon"]] == 1L &&
             bws[["yndim"]] == 1L) && identical(bws[["regtype"]], "lc") &&
      identical(bws[["type"]], "fixed") && is.null(dots[["bias.control"]]))
    if (!isTRUE(dots[["plot.bxp"]]) && !isTRUE(dots[["proper"]]) &&
        (is.null(dots[["plot.errors.boot.method"]]) ||
         identical(dots[["plot.errors.boot.method"]], "inid")))
      dots$.np.group.cdf <- TRUE
  if (inherits(bws, c("conbandwidth", "condbandwidth")) &&
      .np_plot_move_request(bws, dots, family.request))
    dots$.np.move <- TRUE
  if (inherits(bws, "sibandwidth") && !index.refit && !is.null(family.request) &&
      identical(bws[["pmethod"]], "Manual") && identical(bws[["regtype"]], "ll") &&
      identical(bws[["type"]], "fixed") && identical(bws[["ckerbound"]], "none") &&
      identical(.np_index_kernel(bws), "gaussian") && isTRUE(bws[["ckerorder"]] == 2L) &&
      is.null(family.request[["interval"]]) && is.null(dots[["bias.control"]]) &&
      identical(dots[["plot.errors.center"]], "bias-corrected") &&
      identical(dots[["plot.errors.method"]], "bootstrap") &&
      (is.null(dots[["plot.errors.boot.method"]]) ||
       identical(dots[["plot.errors.boot.method"]], "wild"))) {
    if (!isTRUE(attr(bws, "np.plot.shape.affine", exact = TRUE)))
      dots$.np.index.pilot <- TRUE
    else if (isTRUE(attr(bws, "np.plot.shape.scalar", exact = TRUE)) &&
             !"interval" %in% family.request[["supplied"]])
      attr(bws, "np.plot.wild.correction") <- TRUE
  }
  dots$.np.interval.request <- NULL
  if (identical(family.request$interval, "score-envelope") && isTRUE(dots$quantreg) &&
      identical(dots$plot.errors.method, "asymptotic"))
    dots$plot.errors.boot.calibration <- "score-envelope"
  if (isTRUE(family.request$interval %in% c("cdf-inversion", "smoothing-envelope", "rank-envelope")) && isTRUE(dots$quantreg))
    dots$plot.errors.boot.calibration <- family.request$interval
  if (isTRUE(dots[["plot.behavior"]] %in% c("data", "plot-data")) && !is.null(.np.public.names))
    attr(dots, "np.plot.origin") <- list(version = 1L,
      supplied = .np_plot_data_supplied_names(.np.public.names))
  if (!is.null(family.request)) attr(dots, "np.family.interval") <- family.request
  if (isTRUE(.np.reg.request[["ordinary.bootstrap.sd"]])) dots$.ordinary.sd <- TRUE
  else if (identical(.np.reg.request[["interval"]], "sd"))
    dots$.require.sd <- TRUE
  if (!is.null(.np.reg.request)) attr(dots,"np.reg.interval") <- .np.reg.request
  .np_plot_rng_replay_preflight(method, bws, dots)
  if ((index.refit || structural.bands) &&
      identical(dots[["plot.errors.boot.nonfixed"]], "frozen") &&
      isTRUE(dots[["plot.errors.boot.method"]] %in% c("inid", "fixed", "geom"))) {
    smoothers <- if (inherits(bws, "pljointbandwidth")) list(bws[["smoother"]]) else
      if (inherits(bws, "plbandwidth")) bws[["bw"]] else list(bws)
    if (any(vapply(smoothers, function(b) !identical(b[["type"]], "fixed"), logical(1L))))
      stop("Structural pairs bands recompute neighbour geometry. Use np_boot_control(nonfixed = 'exact').",
           call. = FALSE)
  }
  if (index.refit) {
    ans <- .np_with_seed(random.seed, .np_plot_index_structural_run(
      bws, dots, random.seed, automatic=index.auto))
    if (!inherits(ans, "np_index_unverified")) return(ans)
    if (!identical(dots$plot.errors.method, "bootstrap") || isTRUE(family.request[["structural.sd"]]))
      stop("Cannot verify the fitted direction on these data. Check the sample before requesting direction.refit=TRUE.", call.=FALSE)
    reason <- paste("Keeping the fitted direction fixed because the", ans$reason)
    warning(structure(list(message=reason,call=NULL),
                      class=c("np_index_unverified_warning","warning","condition")))
    # Resolve from the original arguments so no structural calibration,
    # labels or supplied-control flags leak into the ordinary construction.
    out <- .np_plot_call_method(method, bws, ..., direction.refit=FALSE,
      .plot_dots_call=.plot_dots_call, .np.reg.request=.np.reg.request,
      .np.public.names=.np.public.names, .plot_context=.plot_context)
    if (inherits(out, "np_plot_data")) {
      for (i in seq_along(out$inference)) {
        info <- out$inference[[i]]
        info$direction_status <- reason
        info$conditioning <- paste(c(info[["conditioning"]], reason), collapse = " ")
        out$inference[[i]] <- info
      }
    }
    return(invisible(out))
  }
  if (structural.bands)
    return(.np_with_seed(random.seed, .np_plot_structural_run(bws, dots, random.seed)))

  owns.empty.rows <- identical(method, .np_plot_rbandwidth_engine) ||
    identical(method, .np_plot_conbandwidth_engine) ||
    identical(method, .np_plot_condbandwidth_engine) ||
    identical(method, .np_plot_plbandwidth_engine) ||
    identical(method, .np_plot_sibandwidth_engine) ||
    (identical(method, .np_plot_compat_dispatch) &&
     any(c("rbandwidth", "plbandwidth", "sibandwidth",
           "conbandwidth", "condbandwidth") %in% class(bws)))
  progress.enabled <- (identical(dots$plot.errors.method, "bootstrap") || conditional.optin) &&
    !identical(dots$plot.errors.boot.nonfixed, "frozen")
  progress.label <- if (identical(dots$plot.errors.method, "asymptotic"))
    "Plot inference" else "Plot bootstrap"
  if (!owns.empty.rows && (.np_udens_beta_request(bws, dots$bias.control,
      dots$plot.errors.center, dots$plot.errors.method) ||
      .np_udens_fgd_request(bws, dots$bias.control,
      dots$plot.errors.center, dots$plot.errors.method,
      dots$plot.errors.boot.calibration))) {
    # Bounded density inference owns its child stream; preserve cached normals.
    npValidateNonNegativeInteger(random.seed, "random.seed")
    dots$random.seed <- random.seed
    value <- .np_plot_progress_run(.np_udens_resolution_run(
      do.call(method, .np_plot_literal_labels(c(list(bws = bws), dots)))), enabled = TRUE, label = progress.label)
    return(.np_plot_data_finish(value, bws, dots, method, random.seed))
  }
  if (!owns.empty.rows && !isTRUE(family.request[["marginal.draws"]]) && .np_udens_d8_default(bws, dots$bias.control,
      dots$plot.errors.center, dots$plot.errors.method,
      if (is.null(dots$plot.errors.alpha)) .05 else dots$plot.errors.alpha)) {
    # The D8 entry owns its seed. An outer set.seed scope would destroy the
    # caller's cached Box-Muller normal even if .Random.seed were restored.
    npValidateNonNegativeInteger(random.seed, "random.seed")
    dots$random.seed <- random.seed
    value <- .np_plot_progress_run(.np_udens_resolution_run(
      do.call(method, .np_plot_literal_labels(c(list(bws = bws), dots)))), enabled = TRUE, label = progress.label)
    return(.np_plot_data_finish(value, bws, dots, method, random.seed))
  }
  if (!owns.empty.rows && inherits(bws, c("bandwidth", "dbandwidth"))) {
    # Compact inference owns a child seed in addition to this outer scope.
    # Forward the request without bypassing either existing RNG admission guard.
    if (identical(dots$plot.errors.boot.method, "smoothed-beta-binomial") ||
        identical(dots$plot.errors.boot.method, "smoothed-q6") ||
        .np_udens_u5_request(bws, dots$bias.control,
        dots$plot.errors.center, dots$plot.errors.method, dots$plot.errors.type,
        dots$plot.errors.boot.calibration) ||
        .np_udens_uniform_normal_request(bws, dots$bias.control,
        dots$plot.errors.center, dots$plot.errors.method, dots$plot.errors.type,
        dots$plot.errors.boot.calibration) ||
        .np_udens_m4_request(bws, dots$bias.control,
        dots$plot.errors.center, dots$plot.errors.method, dots$plot.errors.type,
        dots$plot.errors.boot.calibration) ||
        .np_udens_compact_q2_request(bws, dots$bias.control,
        dots$plot.errors.center, dots$plot.errors.method, dots$plot.errors.type,
        dots$plot.errors.boot.calibration,
        identical(dots$plot.errors.boot.method, "inid") &&
          isTRUE(dots$plot.errors.type %in% c("pointwise", "simultaneous", "bonferroni", "all"))) ||
        .np_udens_compact_normal_q2_request(bws, dots$bias.control,
        dots$plot.errors.center, dots$plot.errors.method,
        dots$plot.errors.type, dots$plot.errors.boot.calibration) ||
        .np_udens_compact_request(bws, dots$bias.control,
        dots$plot.errors.center, dots$plot.errors.method,
        dots$plot.errors.boot.calibration,
        identical(dots$plot.errors.boot.method, "inid") &&
          isTRUE(dots$plot.errors.type %in%
            c("pointwise", "simultaneous", "bonferroni", "all"))))
      dots$random.seed <- random.seed
    value <- .np_plot_progress_run(
      .np_with_seed(random.seed, .np_udens_resolution_run(
        do.call(method, .np_plot_literal_labels(c(list(bws = bws), dots))))),
      enabled = progress.enabled, label = progress.label)
    return(.np_plot_data_finish(value, bws, dots, method, random.seed))
  }
  .np_plot_spread_notice({
    if(!owns.empty.rows) {
      value <- .np_plot_progress_run(
        .np_with_seed(random.seed, do.call(method, .np_plot_literal_labels(c(list(bws = .npRmpi_plot_bandwidth(bws)), dots)))),
        enabled = progress.enabled, label = progress.label)
    } else {
      publisher <- .npreg_plot_empty_publisher(.plot_context)
      dots$.np.empty.report <- publisher$record
      value <- .np_plot_progress_run(.npreg_finish_plot_call(
        .np_with_seed(random.seed, do.call(method, .np_plot_literal_labels(c(list(bws = .npRmpi_plot_bandwidth(bws)), dots)))), publisher),
        enabled = progress.enabled, label = progress.label)
    }
    .np_plot_data_finish(value, bws, dots, method, random.seed)
  }, require.correction = strict.percentile &&
       inherits(bws, c("conbandwidth", "condbandwidth", "sibandwidth")) &&
       !isTRUE(dots[["quantreg"]]),
     descriptive = isTRUE(attr(bws, "np.plot.shape.default", exact = TRUE)) ||
       .np_plot_descriptive_request(.np.public.names))
}

.np_plot_compat_dispatch <- function(bws, ...) {
  cls <- class(bws)
  dots <- list(...)

  if (!is.null(dots$renderer)) {
    dots$renderer <- .np_plot_match_renderer(dots$renderer)
    if (identical(dots$renderer, "rgl") &&
        !any(c("rbandwidth", "bandwidth", "dbandwidth",
               "conbandwidth", "condbandwidth", "scbandwidth", "plbandwidth") %in% cls)) {
      stop("renderer='rgl' is not yet implemented for this plot route. Use renderer='base'.",
           call. = FALSE)
    }
    if (identical(dots$renderer, "rgl") && is.null(dots$view))
      dots$view <- "fixed"
  }

  if (!is.null(dots$plot.rug)) {
    dots$plot.rug <- .np_plot_match_flag(dots$plot.rug, "data.rug")
    if (isTRUE(dots$plot.rug) &&
        !any(c("rbandwidth", "bandwidth", "dbandwidth",
               "conbandwidth", "condbandwidth",
               "plbandwidth", "scbandwidth", "sibandwidth") %in% cls)) {
      stop("plot.rug=TRUE is not yet implemented for this plot route.",
           call. = FALSE)
    }
  }

  if (!is.null(dots$plot.data.overlay) &&
      !any(c("rbandwidth", "plbandwidth", "scbandwidth", "sibandwidth") %in% cls) &&
      !("condbandwidth" %in% cls && isTRUE(dots$quantreg))) {
    dots$plot.data.overlay <- .np_plot_match_flag(dots$plot.data.overlay,
                                                  "plot.data.overlay")
    if (isTRUE(dots$plot.data.overlay)) {
      stop("data.overlay=TRUE is available only for regression, quantile regression, single-index, partially linear, and smooth coefficient plot surfaces.",
           call. = FALSE)
    }
    dots$plot.data.overlay <- NULL
  }

  if ("rbandwidth" %in% cls)
    return(do.call(.np_plot_rbandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))
  if ("conbandwidth" %in% cls)
    return(do.call(.np_plot_conbandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))
  if ("condbandwidth" %in% cls)
    return(do.call(.np_plot_condbandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))
  if ("plbandwidth" %in% cls)
    return(do.call(.np_plot_plbandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))
  if ("sibandwidth" %in% cls)
    return(do.call(.np_plot_sibandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))
  if ("scbandwidth" %in% cls)
    return(do.call(.np_plot_scbandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))
  if ("dbandwidth" %in% cls)
    return(do.call(.np_plot_dbandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))
  if ("bandwidth" %in% cls)
    return(do.call(.np_plot_bandwidth_engine, .np_plot_literal_labels(c(list(bws = bws), dots))))

  stop("unsupported bandwidth class for plotting")
}

.np_plot_from_slot <- function(object, slot = "bws", ...,
                               .plot_dots_call = NULL,
                               .plot_context = "plot()") {
  bws <- object[[slot]]
  if (is.null(bws))
    stop("plot object does not contain expected bandwidth slot")
  .np_plot_call_method(.np_plot_compat_dispatch, bws = bws, ...,
                       where = "plot()",
                       .plot_dots_call = .plot_dots_call,
                       .plot_context = .plot_context)
}

.np_plot_restore_bandwidth_from_call <- function(object, bws, caller_env = parent.frame()) {
  # The fitted sample is authoritative; calls only recover legacy state.
  if (!is.null(bws$formula) ||
      !is.null(bws[[".np.native.training", exact = TRUE]]) ||
      is.null(object$call))
    return(bws)

  bws.orig <- tryCatch(
    .np_eval_call_arg(object$call, "bws", caller_env = caller_env),
    error = function(e) NULL
  )

  if (!is.null(bws.orig) && any(grepl("bandwidth$", class(bws.orig))))
    return(bws.orig)

  bws
}

.np_plot_plreg_training_data <- function(bws) {
  out <- list(xdat = NULL, ydat = NULL, zdat = NULL)

  if (is.null(bws))
    return(out)

  if (!is.null(bws$formula) && !is.null(bws$call)) {
    training <- .np_plreg_formula_training(bws)
    out$ydat <- training$tydat
    out$xdat <- training$txdat
    out$zdat <- training$tzdat
    return(out)
  }

  if (!is.null(bws$call)) {
    out$xdat <- tryCatch(data.frame(.np_eval_bws_call_arg(bws, "xdat"), check.names = FALSE),
                         error = function(e) NULL)
    out$ydat <- tryCatch(.np_eval_bws_call_arg(bws, "ydat"),
                         error = function(e) NULL)
    out$zdat <- tryCatch(data.frame(.np_eval_bws_call_arg(bws, "zdat"), check.names = FALSE),
                         error = function(e) NULL)
  }

  out
}

.np_plot_npregression <- function(object, ..., shape = NULL, band.target = "unrestricted", .plot_dots_call = NULL) {
  band.target <- match.arg(band.target, c("unrestricted", "constrained"))
  constrained <- !is.null(object[["shape", exact = TRUE]])
  if (constrained) {
    if (!is.null(shape)) stop("supply shape with the unrestricted regression fit", call. = FALSE)
    shape <- object
    object <- .np_shape_plot_parent(shape)
    if ("component" %in% names(.plot_dots_call))
      .plot_dots_call <- .plot_dots_call[names(.plot_dots_call) != "component"]
  }
  .np_plot_validate_public_dots(
    .plot_dots_call,
    method = .np_plot_compat_dispatch,
    bws = object$bws,
    context = "plot.npregression"
  )
  supplied <- .np_plot_unique_args(list(...))
  if (!is.null(shape)) {
    s <- if (inherits(shape, "npregression")) shape[["shape", exact = TRUE]]
    if (!identical(s$family, "npreg") || object$bws$ndim != 1L ||
        (object$bws$ncon != 1L && is.null(s$ordinal)))
      stop("shape requires a constrained regression on one continuous predictor or one ordered factor", call. = FALSE)
    if (!is.null(s$ordinal) && identical(band.target, "constrained"))
      stop("constrained intervals are unavailable on an ordered shape coordinate", call. = FALSE)
    if (!is.null(supplied$gradients))
      supplied$gradients <- npValidateScalarLogical(supplied$gradients, "gradients")
    gradient <- isTRUE(supplied$gradients)
    order <- supplied[["gradient.order", exact = TRUE]]
    if ("gradient.index" %in% names(supplied) ||
        (!is.null(order) && !(gradient && is.numeric(order) && isTRUE(order == 1L))))
      stop("shape overlays support the first ordinary regression gradient", call. = FALSE)
    if (constrained) {
      supplied$component <- NULL  # For npreg the constrained component is the mean.
      if (any(c("xdat", "ydat", "fit.mean.train") %in% names(supplied)))
        stop("shape comparisons use the original training data", call. = FALSE)
    } else if (!isTRUE(all.equal(object$bws, .np_shape_unmark(shape)$bws, tolerance = 0, check.environment = FALSE))) {
      stop("shape must come from this unrestricted regression fit", call. = FALSE)
    }
  }
  target.shape <- identical(band.target, "constrained")
  if (target.shape)
    supplied <- .np_shape_band_request(supplied, if (!is.null(shape)) s)
  resolved <- .np_reg_interval_request(supplied, ordinary.curves=is.null(shape))
  dots <- resolved$dots
  dots <- .np_plot_normalize_public_dots(dots, context = "plot.npregression",
    allow_asymptotic_bias = TRUE, allow_basic_local_envelope = TRUE)
  legacy.shape <- target.shape && identical(supplied$bias.control$construction, "legacy")
  if (!is.null(shape)) dots$.np.shape <- list(state = s, constrained.band = target.shape && !legacy.shape)
  if (target.shape) {
    output <- if (is.null(dots$plot.behavior)) "plot" else dots$plot.behavior
    dots$plot.behavior <- "data"
  }
  if (is.null(dots$xdat) && is.null(dots$ydat))
    object$bws <- .np_plot_restore_bandwidth_from_call(
      object, object$bws, caller_env = parent.frame(2L)
    )

  if (is.null(dots$xdat) && is.null(dots$ydat) &&
      isTRUE(object$trainiseval) &&
      !is.null(object$eval) &&
      !is.null(object$mean) &&
      !is.null(object$resid) &&
      NROW(object$eval) == length(object$mean) &&
      length(object$mean) == length(object$resid) &&
      all(is.finite(object$mean)) &&
      all(is.finite(object$resid))) {
    dots$xdat <- object$eval
    dots$ydat <- .np_plot_reconstruct_response(object, object$bws,
                                                 "plot.npregression")
    dots$fit.mean.train <- object$mean
  }

  plot.args <- c(list(object = object, slot = "bws", .np.public.names = names(.plot_dots_call), .np.reg.request = resolved$request), dots)
  use.local.plot <- !.npRmpi_autodispatch_called_from_bcast() &&
    !.npRmpi_has_active_slave_pool(comm = 1L) &&
    identical(as.character(dots$plot.behavior)[1L], "data")

  if (use.local.plot)
    value <- withVisible(.npRmpi_with_local_regression(do.call(.np_plot_from_slot, .np_plot_literal_labels(plot.args))))
  else value <- withVisible(do.call(.np_plot_from_slot, .np_plot_literal_labels(plot.args)))
  if (legacy.shape) value$value <- .np_shape_regression_legacy(value$value,object,s,supplied)
  if (target.shape && !identical(value$value$request$band.target, "constrained"))
    stop("the selected regression provider does not supply a corrected level operator", call. = FALSE)
  if (target.shape) {
    implicit <- setdiff(c("errors", "center", "band"), names(.plot_dots_call))
    value$value$request$supplied <- c(setdiff(value$value$request$supplied, implicit), "band.target")
  }
  if (target.shape && output != "data") {
    plot(value$value, renderer = if (is.null(dots$renderer)) "base" else dots$renderer,
      layout = if (is.null(dots$plot.par.mfrow)) "auto" else dots$plot.par.mfrow)
    if (output == "plot") return(invisible(NULL))
  }
  if (value$visible) value$value else invisible(value$value)
}
.np_plot_npdensity <- function(object, ..., .plot_dots_call = NULL) {
  error.arg <- match("errors", names(.plot_dots_call), nomatch = 0L)
  if (error.arg && identical(...elt(error.arg), "exact-binomial"))
    return(.np_mass_exact_plot(object, list(...)))
  .np_plot_validate_public_dots(
    .plot_dots_call,
    method = .np_plot_compat_dispatch,
    bws = object$bws,
    context = "plot.npdensity"
  )
  if ("plot.rug" %in% .np_plot_dot_names(.plot_dots_call))
    stop("unused plot argument: plot.rug; did you mean data.rug?",
         call. = FALSE)
  dots <- list(...)
  dots <- .np_plot_normalize_public_dots(dots, context = "plot.npdensity",
    quantile.bws = if (isTRUE(dots[["interval"]] %in% c("sd","percentile","smoothed-sd"))) object$bws,
    allow_asymptotic_bias = TRUE, allow_smoothed_q6 = TRUE, allow_smoothed_beta_binomial = TRUE)
  do.call(.np_plot_from_slot, .np_plot_literal_labels(c(list(object = object, slot = "bws", .np.public.names = names(.plot_dots_call)), dots)))
}
.np_plot_conditional_fitted_dots <- function(object, dots, dots.call, context) {
  .np_plot_validate_public_dots(dots.call, method = .np_plot_compat_dispatch,
                                bws = object$bws, context = context)
  dots <- .np_plot_unique_args(dots)
  dots <- .np_conditional_replay_proper(object, dots)
  dots <- .np_conditional_default(object$bws, dots)
  .np_plot_normalize_public_dots(dots, context = context,
    quantile.bws = if (isTRUE(dots[["interval"]] %in% c("sd","percentile")) ||
                       (identical(context, "plot.condistribution") &&
                        isTRUE(dots[["quantreg"]]) && is.null(dots[["interval"]]))) object$bws,
    allow_asymptotic_bias = inherits(dots[["bias.control", exact = TRUE]], "np_conditional_bias_control"))
}
.np_plot_condensity <- function(object, ..., .plot_dots_call = NULL) {
  error.arg <- match("errors", names(.plot_dots_call), nomatch = 0L)
  if (error.arg && identical(...elt(error.arg), "exact-binomial"))
    return(if ("contrast" %in% names(.plot_dots_call))
      .np_plot_adjacent_counts(object, list(...), .np_conditional_mass_plot) else
        .np_conditional_mass_plot(object, list(...)))
  dots <- .np_plot_conditional_fitted_dots(object, list(...), .plot_dots_call, "plot.condensity")
  do.call(.np_plot_from_slot, .np_plot_literal_labels(c(list(object = object, slot = "bws", .np.public.names = names(.plot_dots_call)), dots)))
}
.np_plot_condistribution <- function(object, ..., .plot_dots_call = NULL) {
  error.arg <- match("errors", names(.plot_dots_call), nomatch = 0L)
  if (error.arg && identical(...elt(error.arg), "exact-binomial"))
    return(if ("contrast" %in% names(.plot_dots_call))
      .np_plot_adjacent_counts(object, list(...), .np_plot_conditional_cdf_counts) else
        if ("support" %in% names(.plot_dots_call))
          .np_ordered_cdf_plot(object, list(...), TRUE) else .np_cdf_exact_plot(object, list(...)))
  dots <- .np_plot_conditional_fitted_dots(object, list(...), .plot_dots_call, "plot.condistribution")
  do.call(.np_plot_from_slot, .np_plot_literal_labels(c(list(object = object, slot = "bws", .np.public.names = names(.plot_dots_call)), dots)))
}
.np_plot_npdistribution <- function(object, ..., .plot_dots_call = NULL) {
  error.arg <- match("errors", names(.plot_dots_call), nomatch = 0L)
  if (error.arg && identical(...elt(error.arg), "exact-binomial"))
    return(.np_ordered_cdf_plot(object, list(...), FALSE))
  .np_plot_from_slot(object, "bws", ...,
                     .plot_dots_call = .plot_dots_call,
                     .plot_context = "plot.npdistribution")
}
.np_plot_qregression <- function(object, ..., .plot_dots_call = NULL) {
  if ("contrast" %in% names(.plot_dots_call)) {
    error.arg <- match("errors", names(.plot_dots_call), nomatch = 0L)
    if (error.arg && identical(...elt(error.arg), "rank"))
      return(.np_plot_adjacent_medians(object, list(...)))
  }
  .np_plot_validate_public_dots(
    .plot_dots_call,
    method = .np_plot_compat_dispatch,
    bws = object$bws,
    context = "plot.qregression"
  )
  dots <- list(...)
  if (identical(dots[["errors"]], "rank"))
    return(.np_qreg_rank_plot(object, dots, names(.plot_dots_call)))
  if (is.null(dots$tau) && !is.null(object$tau))
    dots$tau <- object$tau
  dots <- .np_plot_normalize_public_dots(dots, context = "plot.qregression", quantile.bws = object$bws)
  if (is.null(dots$quantreg))
    dots$quantreg <- TRUE
  if (isTRUE(dots$quantreg))
    dots <- .npqreg_replay_controls(object, dots)
  if (is.null(dots$plot.data.overlay) && !isTRUE(dots$gradients))
    dots$plot.data.overlay <- TRUE
  reset <- get0(".npRmpi_npqreg_reset_worker_comm_state",
                envir = asNamespace("npRmpi"),
                inherits = FALSE)
  if (is.function(reset))
    on.exit(reset(comm = 1L), add = TRUE)
  old.local <- getOption("npRmpi.local.regression.mode", FALSE)
  options(npRmpi.local.regression.mode = TRUE)
  on.exit(options(npRmpi.local.regression.mode = old.local), add = TRUE)
  do.call(.np_plot_from_slot, .np_plot_literal_labels(c(list(object = object, slot = "bws", .np.public.names = names(.plot_dots_call)), dots)))
}
.np_plot_conmode_data <- function(object,
                                  gradients = FALSE,
                                  level = NULL,
                                  errors = "none",
                                  alpha = 0.05,
                                  band = "pointwise",
                                  center = "estimate",
                                  bootstrap = "inid",
                                  B = 399L,
                                  blocklen = NULL,
                                       gaussian.draws = 9999L, .ordinary.sd = FALSE) {
  reconstruct.uncertainty <- (identical(errors, "bootstrap") && !isTRUE(gradients)) ||
    (identical(errors, "asymptotic") &&
       (isTRUE(gradients) || band %in% c("simultaneous", "all")))
  if (reconstruct.uncertainty)
    .np_conditional_require_replay_policy(object, "plot.conmode")
  lev <- if (!is.null(object$probability.levels)) {
    as.character(object$probability.levels)
  } else if (!is.null(object$probability.gradient.level)) {
    as.character(object$probability.gradient.level)
  } else {
    levels(object$conmode)
  }
  lev <- unique(lev)
  if (!length(lev))
    stop("conmode object does not contain response-level metadata", call. = FALSE)

  if (is.null(level)) {
    if (isTRUE(gradients) && !is.null(object$probability.gradient.level)) {
      level <- as.character(object$probability.gradient.level)
    } else {
      level <- lev[1L]
    }
  }
  if (length(level) != 1L || is.na(level) || !(as.character(level) %in% lev))
    stop("'level' must identify one response level in the fitted conmode object",
         call. = FALSE)
  level <- as.character(level)
  level.idx <- match(level, lev)

  if (isTRUE(gradients)) {
    .np_plot_conmode_gradient_availability(
      bws = object$bws,
      where = "plot.conmode"
    )
    values <- object$probability.gradients
    if (is.null(values))
      .np_stop_missing_output(
        quote(NULL), "npconmode",
        message = "class-probability gradients/effects are not available.",
        switches = "gradients = TRUE")
    stored.level <- object$probability.gradient.level
    if (!identical(as.character(level), as.character(stored.level)))
      stop(sprintf("stored class-probability gradients are for level %s; refit with level=%s to plot that level",
                   sQuote(as.character(stored.level)),
                   sQuote(as.character(level))),
           call. = FALSE)
    p <- ncol(values)
    ymat <- as.matrix(values)
    value.name <- "effect"
  } else {
    values <- object$probabilities
    if (is.null(values))
      stop("class probabilities are not available: fit with probabilities=TRUE or gradients=TRUE",
           call. = FALSE)
    p <- object$xndim
    ymat <- matrix(values[, level.idx], nrow = nrow(values), ncol = 1L)
    if (p > 1L)
      ymat <- ymat[, rep(1L, p), drop = FALSE]
    value.name <- "probability"
  }

  xeval <- as.data.frame(object$xeval)
  boot.raw <- NULL
  boot.se <- NULL
  if (!isTRUE(gradients) && identical(errors, "bootstrap")) {
    training <- .np_plot_conmode_training_data(object)
    boot.raw <- .np_plot_conmode_bootstrap_raw(
      object = object,
      xtrain = training$xtrain,
      ytrain = training$ytrain,
      exdat = xeval,
      level = level,
      levels = lev,
      t0 = ymat[, 1L],
      alpha = alpha,
      band = band,
      center = center,
      method = bootstrap,
      B = B,
      blocklen = blocklen, .ordinary.sd = .ordinary.sd
    )
    boot.se <- rep(NA_real_, nrow(xeval))
  }
  out <- vector("list", p)
  xnames <- object$xnames
  if (is.null(xnames) || length(xnames) != p)
    xnames <- names(xeval)[seq_len(p)]
  for (j in seq_len(p)) {
    out[[j]] <- data.frame(
      variable = xnames[j],
      x = xeval[[j]],
      value = ymat[, j],
      level = level,
      gradients = isTRUE(gradients),
      stringsAsFactors = FALSE
    )
    names(out[[j]])[3L] <- value.name
    if (!isTRUE(gradients) && !identical(errors, "none")) {
      se <- rep(NA_real_, nrow(out[[j]]))
      if (identical(errors, "asymptotic")) {
        se <- .np_require_stored_se(
          object, object[["probability.errors", exact = TRUE]], "npconmode",
          what = "class-probability standard errors", expr = substitute(object),
          switches = "probabilities = TRUE, se = TRUE"
        )
        se <- as.matrix(se)[, level.idx]
        repaired <- object$probability.repaired.rows
        if (!is.null(repaired)) {
          repaired <- as.logical(repaired)
          se[is.na(repaired) | repaired] <- NA_real_
        }
      }
      out[[j]] <- .np_plot_conmode_add_interval_columns(
        out[[j]],
        se = if (identical(errors, "bootstrap")) boot.se else se,
        errors = errors,
        alpha = alpha,
        band = band,
        center = center,
        bootstrap_raw = boot.raw,
        family_size = sum(complete.cases(xeval))
      )
      if (identical(errors, "asymptotic") && band %in% c("simultaneous", "all")) {
        if (j == 1L) {
          training <- .np_plot_conmode_training_data(object)
          out[[j]] <- .np_plot_conmode_joint_columns(out[[j]], object,
            training$xtrain, training$ytrain, xeval, level, lev, se,
            alpha, band, gaussian.draws)
        } else {
          fields <- if (identical(band, "all")) c("simultaneous.lower", "simultaneous.upper") else c("lower", "upper")
          out[[j]][fields] <- out[[1L]][fields]
          attr(out[[j]], "band.calibration") <- attr(out[[1L]], "band.calibration", exact = TRUE)
        }
      }
    }
  }
  if (isTRUE(gradients) && identical(errors,"asymptotic")) {
    training <- .np_plot_conmode_training_data(object)
    for(j in seq_len(p)) out[[j]] <- .np_plot_conmode_joint_columns(
      out[[j]],object,training$xtrain,training$ytrain,xeval,level,lev,
      rep(NA_real_,nrow(xeval)),alpha,band,gaussian.draws)
  }
  for (j in seq_len(p)) attr(out[[j]], "plot.grid") <- xeval
  names(out) <- xnames
  out
}

.np_plot_conmode_gradient_availability <- function(bws, where) {
  available <- rep.int(TRUE, bws$xndim)
  reg.spec <- npConditionalRegEngineSpec(bws, where = where)
  if (!identical(reg.spec$reg.engine, "lp") || bws$xncon < 1L)
    return(available)

  order <- rep.int(1L, bws$xncon)
  continuous.available <- npGlpGradientAvailability(
    regtype.engine = reg.spec$reg.engine,
    degree.engine = reg.spec$degree.engine,
    gradient.order = order,
    ncon = bws$xncon
  )
  available[which(bws$ixcon)] <- continuous.available
  if (!any(available)) {
    npStopGlpGradientNoneAvailable(
      where = where,
      action = "plot",
      degree.engine = reg.spec$degree.engine,
      gradient.order = order,
      available = continuous.available,
      con.names = bws$xnames[bws$ixcon]
    )
  }
  if (any(!continuous.available)) {
    npWarnGlpGradientPartialAvailability(
      where = where,
      degree.engine = reg.spec$degree.engine,
      gradient.order = order,
      available = continuous.available,
      con.names = bws$xnames[bws$ixcon]
    )
  }
  available
}

.np_plot_conmode_cast_like <- function(x, template) {
  if (is.factor(template))
    return(.np_factor_with_levels(x,
                  levels = levels(template),
                  ordered = is.ordered(template)))
  if (is.numeric(template))
    return(as.numeric(x))
  x
}

.np_plot_conmode_grid_values <- function(x, neval, xtrim) {
  if (is.factor(x)) {
    return(.np_factor_with_levels(levels(x), levels = levels(x), ordered = is.ordered(x)))
  }
  rng <- stats::quantile(x, probs = xtrim, names = FALSE, na.rm = TRUE)
  seq(rng[1L], rng[2L], length.out = neval)
}

.np_plot_conmode_base_row <- function(xtrain, xq) {
  out <- xtrain[1L, , drop = FALSE]
  for (j in seq_along(xtrain)) {
    val <- uocquantile(xtrain[[j]], prob = xq[j])
    out[[j]] <- .np_plot_conmode_cast_like(val, xtrain[[j]])
  }
  out
}

.np_plot_conmode_level_factor <- function(ytrain, level, n) {
  y <- ytrain[[1L]]
  .np_factor_with_levels(rep(level, n),
         levels = levels(y),
         ordered = is.ordered(y))
}

.np_plot_conmode_training_data <- function(object) {
  xtrain <- object$xtrain
  ytrain <- object$ytrain
  if ((is.null(xtrain) || is.null(ytrain)) &&
      isTRUE(object$trainiseval) &&
      !is.null(object$xeval) &&
      !is.null(object$yeval)) {
    xtrain <- object$xeval
    ytrain <- object$yeval
  }
  if (is.null(xtrain) || is.null(ytrain))
    stop("fixed-grid plot.conmode displays require an object fitted with probabilities=TRUE or gradients=TRUE",
         call. = FALSE)
  xtrain <- as.data.frame(xtrain)
  ytrain <- as.data.frame(ytrain)
  # Training outputs may have been padded to their original NA positions.
  # Numerical plot owners use the compact paired sample, retaining its order.
  if (anyNA(xtrain) || anyNA(ytrain)) {
    keep <- complete.cases(xtrain, ytrain)
    xtrain <- .np_data_rows(xtrain, keep)
    ytrain <- .np_data_rows(ytrain, keep)
  }
  list(xtrain = xtrain, ytrain = ytrain)
}

.np_plot_conmode_levels <- function(object, ytrain) {
  lev <- if (!is.null(object$probability.levels)) {
    as.character(object$probability.levels)
  } else {
    levels(ytrain[[1L]])
  }
  lev <- unique(lev)
  if (!length(lev))
    stop("conmode object does not contain response-level metadata", call. = FALSE)
  lev
}

.np_plot_conmode_resolve_level <- function(object, ytrain, gradients, level) {
  lev <- .np_plot_conmode_levels(object, ytrain)
  if (is.null(level)) {
    if (isTRUE(gradients) && !is.null(object$probability.gradient.level)) {
      level <- as.character(object$probability.gradient.level)
    } else {
      level <- lev[1L]
    }
  }
  if (length(level) != 1L || is.na(level) || !(as.character(level) %in% lev))
    stop("'level' must identify one response level in the fitted conmode object",
         call. = FALSE)
  level <- as.character(level)
  if (isTRUE(gradients) &&
      !identical(level, as.character(object$probability.gradient.level)))
    stop(sprintf("stored class-probability gradients are for level %s; refit with level=%s to plot that level",
                 sQuote(as.character(object$probability.gradient.level)),
                 sQuote(level)),
         call. = FALSE)
  list(level = level, levels = lev)
}

.np_plot_conmode_resolve_neval <- function(neval) {
  if (!is.numeric(neval) || length(neval) != 1L || is.na(neval) || neval < 2L)
    stop("neval must be a numeric scalar at least 2 for fixed-grid plot.conmode displays",
         call. = FALSE)
  as.integer(neval)
}

.np_plot_conmode_resolve_xtrim <- function(xtrim) {
  if (inherits(xtrim, "np_plot_trim_range")) xtrim <- xtrim$probs
  if (!is.numeric(xtrim) || length(xtrim) != 2L ||
      any(is.na(xtrim)) || any(xtrim < 0) || any(xtrim > 1) ||
      xtrim[1L] >= xtrim[2L])
    stop("xtrim must be a numeric length-two vector with 0 <= xtrim[1] < xtrim[2] <= 1",
         call. = FALSE)
  xtrim
}

.np_plot_conmode_resolve_xq <- function(xq, p) {
  if (is.null(xq))
    xq <- rep(0.5, p)
  if (!is.numeric(xq) || any(is.na(xq)) || any(xq < 0) || any(xq > 1))
    stop("xq must contain probabilities in [0,1]", call. = FALSE)
  if (length(xq) == 1L)
    xq <- rep(xq, p)
  if (length(xq) != p)
    stop("xq must be a scalar or have one entry for each conditioning variable",
         call. = FALSE)
  xq
}

.np_plot_conmode_probability_se <- function(object,
                                            xtrain,
                                            ytrain,
                                            exdat,
                                            level) {
  dens.obj <- npcdens(
    txdat = xtrain,
    tydat = ytrain,
    exdat = exdat,
    eydat = .np_plot_conmode_level_factor(ytrain, level, nrow(exdat)),
    bws = object$bws,
    se = TRUE
  )
  as.vector(dens.obj$conderr)
}

.np_plot_conmode_proper_control <- function(object) {
  out <- list()
  if (!is.null(object$proper.info$tol))
    out$tol <- object$proper.info$tol
  out
}

.np_plot_conmode_probability_matrix <- function(object,
                                                xtrain,
                                                ytrain,
                                                exdat,
                                                levels) {
  rhs <- rep.int(1.0, nrow(xtrain))
  pmat <- matrix(NA_real_, nrow(exdat), length(levels),
                 dimnames = list(NULL, levels))
  for (k in seq_along(levels)) {
    pmat[, k] <- npcdenshat(
      bws = object$bws,
      txdat = xtrain,
      tydat = ytrain,
      exdat = exdat,
      eydat = .np_plot_conmode_level_factor(ytrain, levels[k], nrow(exdat)),
      y = rhs,
      output = "apply"
    )
  }
  .npConmodeProperProbabilities(
    pmat,
    levels = levels,
    proper = isTRUE(object$proper.requested),
    proper.control = .np_plot_conmode_proper_control(object)
  )
}

.np_plot_conmode_boot_counts <- function(n, B, method, blocklen) {
  if (identical(method, "inid"))
    return(.np_inid_counts_matrix(n = n, B = B))
  drawer <- .np_block_counts_drawer(
    n = n,
    sim = method,
    blocklen = blocklen,
    B = B
  )
  .np_inid_counts_matrix(n = n, B = B, counts = drawer(1L, B))
}

.np_plot_conmode_apply_block_bytes <- function() {
  target <- getOption("np.plot.conmode.apply.block.bytes",
                      128 * 1024^2)
  target <- suppressWarnings(as.numeric(target)[1L])
  if (!is.finite(target) || is.na(target) || target <= 0)
    target <- 128 * 1024^2
  target
}

.np_plot_conmode_apply_block_rows <- function(ntrain, neval) {
  ntrain <- as.integer(ntrain)
  neval <- as.integer(neval)
  target <- .np_plot_conmode_apply_block_bytes()
  rows <- as.integer(floor(target / (8 * max(1L, ntrain))))
  rows <- max(1L, rows)
  min(neval, rows)
}

.np_plot_conmode_apply_needs_chunk <- function(ntrain, neval) {
  as.double(ntrain) * as.double(neval) * 8.0 >
    .np_plot_conmode_apply_block_bytes()
}

.np_plot_conmode_bootstrap_values_chunked <- function(object,
                                                      xtrain,
                                                      ytrain,
                                                      exdat,
                                                      level,
                                                      levels,
                                                      t0,
                                                      B,
                                                      counts) {
  n <- nrow(xtrain)
  neval <- nrow(exdat)
  level.idx <- match(level, levels)
  if (is.na(level.idx))
    stop("'level' must identify one response level in the fitted conmode object",
         call. = FALSE)

  block.rows <- .np_plot_conmode_apply_block_rows(ntrain = n, neval = neval)
  block.starts <- seq.int(1L, neval, by = block.rows)
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  proper.control <- .np_plot_conmode_proper_control(object)

  progress <- .np_plot_bootstrap_progress_begin(
    total = length(block.starts),
    label = "Conmode probability bootstrap"
  )
  on.exit(.np_plot_progress_end(progress), add = TRUE)

  old.progress <- getOption("np.plot.progress", TRUE)
  options(np.plot.progress = FALSE)
  on.exit(options(np.plot.progress = old.progress), add = TRUE)

  for (ii in seq_along(block.starts)) {
    start <- block.starts[ii]
    stopi <- min(neval, start + block.rows - 1L)
    rows <- start:stopi
    ex.block <- exdat[rows, , drop = FALSE]
    level.boot <- vector("list", length(levels))

    for (k in seq_along(levels)) {
      out <- .np_inid_boot_from_ksum_conditional(
        xdat = xtrain,
        ydat = ytrain,
        exdat = ex.block,
        eydat = .np_plot_conmode_level_factor(ytrain, levels[k], length(rows)),
        bws = object$bws,
        B = B,
        cdf = FALSE,
        seed.count.tasks = FALSE,
        counts = counts
      )
      if (is.null(out) || !is.matrix(out$t) ||
          nrow(out$t) != B || ncol(out$t) != length(rows)) {
        stop("conmode chunked probability bootstrap helper returned unexpected output shape",
             call. = FALSE)
      }
      level.boot[[k]] <- out$t
    }

    for (bb in seq_len(B)) {
      pmat <- matrix(NA_real_, nrow = length(rows), ncol = length(levels),
                     dimnames = list(NULL, levels))
      for (k in seq_along(levels))
        pmat[, k] <- level.boot[[k]][bb, ]
      proper.out <- .npConmodeProperProbabilities(
        pmat,
        levels = levels,
        proper = isTRUE(object$proper.requested),
        proper.control = proper.control
      )
      tmat[bb, rows] <- proper.out$probabilities[, level.idx]
    }
    progress <- .np_plot_progress_tick(progress, ii)
  }

  list(t = tmat, t0 = t0)
}

.np_plot_conmode_bootstrap_values <- function(object,
                                              xtrain,
                                              ytrain,
                                              exdat,
                                              level,
                                              levels,
                                              t0,
                                              B,
                                              method,
                                              blocklen) {
  if (identical(method, "wild"))
    stop("wild bootstrap is not available for class-probability plot.conmode intervals; use bootstrap=\"inid\", \"fixed\", or \"geom\"",
         call. = FALSE)
  B <- as.integer(B)
  if (!is.numeric(B) || length(B) != 1L || is.na(B) || B < 1L)
    stop("plot.errors.boot.num must be a positive integer", call. = FALSE)
  n <- nrow(xtrain)
  counts <- .np_plot_conmode_boot_counts(
    n = n,
    B = B,
    method = method,
    blocklen = blocklen
  )
  level.idx <- match(level, levels)
  # At fixed LC tuning the numerator (including the response kernel)
  # and denominator are linear in donor counts. Reuse the tiled operator
  # on ordinary grids too. Other small-grid fits still refit each draw.
  bw <- object$bws
  batch <- identical(bw$type, "fixed") && identical(.np_con_xregtype(bw), "lc") &&
    !.np_con_has_beta_kernel(bw) && .np_con_inid_ksum_eligible(bw)
  if (batch || .np_plot_conmode_apply_needs_chunk(ntrain = n, neval = nrow(exdat))) {
    return(.np_plot_conmode_bootstrap_values_chunked(
      object = object,
      xtrain = xtrain,
      ytrain = ytrain,
      exdat = exdat,
      level = level,
      levels = levels,
      t0 = t0,
      B = B,
      counts = counts
    ))
  }
  tmat <- matrix(NA_real_, nrow = B, ncol = length(t0))
  progress <- .np_plot_bootstrap_progress_begin(
    total = B,
    label = "Conmode probability bootstrap"
  )
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  for (bb in seq_len(B)) {
    idx <- rep.int(seq_len(n), counts[, bb])
    proper.out <- .np_plot_conmode_probability_matrix(
      object = object,
      xtrain = xtrain[idx, , drop = FALSE],
      ytrain = ytrain[idx, , drop = FALSE],
      exdat = exdat,
      levels = levels
    )
    tmat[bb, ] <- proper.out$probabilities[, level.idx]
    progress <- .np_plot_progress_tick(progress, bb)
  }
  list(t = tmat, t0 = t0)
}

.np_plot_conmode_bootstrap_raw <- function(object,
                                           xtrain,
                                           ytrain,
                                           exdat,
                                           level,
                                           levels,
                                           t0,
                                           alpha,
                                           band,
                                           center,
                                           method,
                                           B,
                                           blocklen, .ordinary.sd = FALSE) {
  # Padded display rows are not bootstrap targets. Compute on defined
  # conditioning rows, then restore the original display positions.
  if (anyNA(exdat)) {
    keep <- complete.cases(exdat)
    omit <- which(!keep)
    if (length(omit)) {
      out <- .np_plot_conmode_bootstrap_raw(object, xtrain, ytrain,
        exdat[keep, , drop = FALSE], level, levels, t0[keep], alpha, band,
        center, method, B, blocklen, .ordinary.sd)
      out$boot.err <- .npConmodeNapredictRows(omit, out$boot.err)
      if (!is.null(out$boot.all.err))
        out$boot.all.err <- lapply(out$boot.all.err, function(z)
          .npConmodeNapredictRows(omit, z))
      if (.ordinary.sd) {
        out$bootstrap.se <- .npConmodeNapredictRows(omit, out$bootstrap.se)
        out$inference$se <- out$bootstrap.se
      } else out$boot.t <- t(.npConmodeNapredictRows(omit, t(out$boot.t)))
      return(out)
    }
  }
  boot.out <- .np_plot_conmode_bootstrap_values(
    object = object,
    xtrain = xtrain,
    ytrain = ytrain,
    exdat = exdat,
    level = level,
    levels = levels,
    t0 = t0,
    B = B,
    method = method,
    blocklen = blocklen
  )
  if (.ordinary.sd)
    return(.np_plot_ordinary_boot_payload(boot.out, list(), alpha, band, center))
  if (identical(band, "pmzsd")) {
    boot.err <- matrix(NA_real_, nrow = length(t0), ncol = 3L)
    boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
    boot.err[, 1:2] <- stats::qnorm(alpha / 2, lower.tail = FALSE) * boot.sd
    boot.all.err <- NULL
  } else {
    interval.summary <- .np_plot_bootstrap_interval_summary(
      boot.t = boot.out$t,
      t0 = boot.out$t0,
      alpha = alpha,
      band.type = band
    )
    boot.err <- matrix(NA_real_, nrow = length(t0), ncol = 3L)
    boot.err[, 1:2] <- interval.summary$err
    boot.all.err <- interval.summary$all.err
  }
  if (identical(center, "bias-corrected"))
    boot.err[, 3L] <- 2 * boot.out$t0 - colMeans(boot.out$t)
  list(
    boot.err = boot.err,
    boot.all.err = boot.all.err,
    bxp = list(),
    boot.t = boot.out$t
  )
}

.np_plot_conmode_add_interval_columns <- function(dat,
                                                  se,
                                                  errors,
                                                  alpha,
                                                  band,
                                                  center = "estimate",
                                                  bootstrap_raw = NULL,
                                                  family_size = nrow(dat)) {
  payload <- .np_plot_interval_payload(
    estimate = dat$probability,
    se = se,
    plot.errors.method = errors,
    plot.errors.alpha = alpha,
    plot.errors.type = band,
    plot.errors.center = center,
    bootstrap_raw = bootstrap_raw,
    family_size = family_size
  )
  if (identical(bootstrap_raw$inference$construction, "ordinary-bootstrap-sd"))
    attr(dat,"probability.inference") <- bootstrap_raw$inference
  dat$stderr <- if (!is.null(bootstrap_raw$bootstrap.se)) as.numeric(bootstrap_raw$bootstrap.se)
    else if (identical(errors, "bootstrap") &&
                    !is.null(bootstrap_raw$boot.t)) {
    .np_plot_bootstrap_col_sds(bootstrap_raw$boot.t)
  } else {
    as.numeric(se)
  }
  dat$center <- payload$center
  dat$lower <- payload$center - payload$err[, 1L]
  dat$upper <- payload$center + payload$err[, 2L]
  if (!is.null(payload$all.err)) {
    for (nm in names(payload$all.err)) {
      dat[[paste0(nm, ".lower")]] <- payload$center - payload$all.err[[nm]][, 1L]
      dat[[paste0(nm, ".upper")]] <- payload$center + payload$all.err[[nm]][, 2L]
    }
  }
  dat
}

.np_plot_conmode_grid_data <- function(object,
                                       gradients = FALSE,
                                       level = NULL,
                                       neval = 50L,
                                       xtrim = c(0, 1),
                                       xq = NULL,
                                       errors = "none",
                                       alpha = 0.05,
                                       band = "pointwise",
                                       center = "estimate",
                                       bootstrap = "inid",
                                       B = 399L,
                                       blocklen = NULL,
                                       gaussian.draws = 9999L, .ordinary.sd = FALSE) {
  if (!isTRUE(gradients) && is.null(object$probabilities))
    stop("class probabilities are not available: fit with probabilities=TRUE or gradients=TRUE",
         call. = FALSE)
  if (isTRUE(gradients) && is.null(object$probability.gradients))
    .np_stop_missing_output(
      quote(NULL), "npconmode",
      message = "class-probability gradients/effects are not available.",
      switches = "gradients = TRUE")

  training <- .np_plot_conmode_training_data(object)
  xtrain <- training$xtrain
  ytrain <- training$ytrain
  resolved <- .np_plot_conmode_resolve_level(object, ytrain, gradients, level)
  level <- resolved$level
  lev <- resolved$levels
  neval <- .np_plot_conmode_resolve_neval(neval)
  xtrim <- .np_plot_conmode_resolve_xtrim(xtrim)

  p <- ncol(xtrain)
  xnames <- object$xnames
  if (is.null(xnames) || length(xnames) != p)
    xnames <- names(xtrain)
  xq <- .np_plot_conmode_resolve_xq(xq, p)

  rhs <- rep.int(1.0, nrow(xtrain))
  base <- .np_plot_conmode_base_row(xtrain, xq)
  proper.control <- list()
  if (!is.null(object$proper.info$tol))
    proper.control$tol <- object$proper.info$tol
  out <- vector("list", p)
  names(out) <- xnames
  ixcon <- object$bws$ixcon
  if (is.null(ixcon) || length(ixcon) != p)
    ixcon <- vapply(xtrain, is.numeric, logical(1L))
  gradient.available <- if (isTRUE(gradients)) {
    .np_plot_conmode_gradient_availability(
      bws = object$bws,
      where = "plot.conmode"
    )
  } else {
    rep.int(TRUE, p)
  }

  for (j in seq_len(p)) {
    grid <- .np_plot_conmode_grid_values(xtrain[[j]], neval = neval,
                                         xtrim = xtrim)
    exdat <- base[rep(1L, length(grid)), , drop = FALSE]
    exdat[[j]] <- .np_plot_conmode_cast_like(grid, xtrain[[j]])

    if (isTRUE(gradients)) {
      if (!gradient.available[j]) {
        vals <- rep.int(NA_real_, nrow(exdat))
      } else if (isTRUE(ixcon[j])) {
        s <- integer(sum(ixcon))
        names(s) <- xnames[ixcon]
        s[xnames[j]] <- 1L
        vals <- npcdenshat(
          bws = object$bws,
          txdat = xtrain,
          tydat = ytrain,
          exdat = exdat,
          eydat = .np_plot_conmode_level_factor(ytrain, level, nrow(exdat)),
          y = rhs,
          output = "apply",
          s = s
        )
      } else {
        frames <- npCategoricalFirstDifferenceFrames(
          exdat = exdat,
          index = j,
          where = "plot.conmode"
        )
        eval.level <- function(z) {
          if (isTRUE(object$proper.requested)) {
            probability <- .np_plot_conmode_probability_matrix(
              object, xtrain, ytrain, z, lev)$probabilities
            return(as.vector(probability[, match(level, lev)]))
          }
          as.vector(npcdenshat(
            bws = object$bws,
            txdat = xtrain,
            tydat = ytrain,
            exdat = z,
            eydat = .np_plot_conmode_level_factor(ytrain, level, nrow(z)),
            y = rhs,
            output = "apply"
          ))
        }
        vals <- eval.level(frames$upper) - eval.level(frames$lower)
      }
      out[[j]] <- data.frame(
        variable = xnames[j],
        x = exdat[[j]],
        effect = as.vector(vals),
        level = level,
        gradients = TRUE,
        view = "fixed",
        stringsAsFactors = FALSE
      )
      if (identical(errors,"asymptotic")) out[[j]] <- .np_plot_conmode_joint_columns(
        out[[j]],object,xtrain,ytrain,exdat,level,lev,
        rep(NA_real_,nrow(exdat)),alpha,band,gaussian.draws)
    } else {
      pmat <- matrix(NA_real_, nrow(exdat), length(lev),
                     dimnames = list(NULL, lev))
      for (k in seq_along(lev)) {
        pmat[, k] <- npcdenshat(
          bws = object$bws,
          txdat = xtrain,
          tydat = ytrain,
          exdat = exdat,
          eydat = .np_plot_conmode_level_factor(ytrain, lev[k], nrow(exdat)),
          y = rhs,
          output = "apply"
        )
      }
      proper.out <- .npConmodeProperProbabilities(
        pmat,
        levels = lev,
        proper = isTRUE(object$proper.requested),
        proper.control = proper.control
      )
      dat <- data.frame(
        variable = xnames[j],
        x = exdat[[j]],
        probability = proper.out$probabilities[, match(level, lev)],
        level = level,
        gradients = FALSE,
        view = "fixed",
        stringsAsFactors = FALSE
      )
      if (!identical(errors, "none")) {
        boot.raw <- NULL
        if (identical(errors, "bootstrap")) {
          boot.raw <- .np_plot_conmode_bootstrap_raw(
            object = object,
            xtrain = xtrain,
            ytrain = ytrain,
            exdat = exdat,
            level = level,
            levels = lev,
            t0 = dat$probability,
            alpha = alpha,
            band = band,
            center = center,
            method = bootstrap,
            B = B,
            blocklen = blocklen, .ordinary.sd = .ordinary.sd
          )
          se <- rep(NA_real_, nrow(exdat))
        } else {
          se <- .np_plot_conmode_probability_se(
            object = object,
            xtrain = xtrain,
            ytrain = ytrain,
            exdat = exdat,
            level = level
          )
          se[proper.out$repaired.rows] <- NA_real_
        }
        dat <- .np_plot_conmode_add_interval_columns(
          dat,
          se = se,
          errors = errors,
          alpha = alpha,
          band = band,
          center = center,
          bootstrap_raw = boot.raw
        )
        if (identical(errors, "asymptotic") && band %in% c("simultaneous", "all"))
          dat <- .np_plot_conmode_joint_columns(dat, object, xtrain, ytrain,
            exdat, level, lev, se, alpha, band, gaussian.draws)
      }
      out[[j]] <- dat
    }
    attr(out[[j]], "plot.grid") <- exdat
  }
  out
}

.np_plot_conmode_resolve_surface_vars <- function(xtrain, object, plot.vars = NULL) {
  p <- ncol(xtrain)
  xnames <- object$xnames
  if (is.null(xnames) || length(xnames) != p)
    xnames <- names(xtrain)
  ixcon <- object$bws$ixcon
  if (is.null(ixcon) || length(ixcon) != p)
    ixcon <- vapply(xtrain, is.numeric, logical(1L))
  con.names <- xnames[ixcon]
  if (is.null(plot.vars)) {
    if (length(con.names) != 2L)
      stop("surface plot.conmode payloads require exactly two continuous conditioning variables, or a length-two 'plot.vars' selection",
           call. = FALSE)
    plot.vars <- con.names
  }
  if (!is.character(plot.vars) || length(plot.vars) != 2L ||
      any(is.na(plot.vars)) || any(!nzchar(plot.vars)))
    stop("'plot.vars' must be a character vector naming exactly two conditioning variables",
         call. = FALSE)
  if (anyDuplicated(plot.vars))
    stop("'plot.vars' must name two distinct conditioning variables",
         call. = FALSE)
  if (any(!(plot.vars %in% xnames)))
    stop("'plot.vars' must name conditioning variables in the fitted conmode object",
         call. = FALSE)
  if (any(!(plot.vars %in% con.names)))
    stop("surface plot.conmode payloads currently require continuous variables in 'plot.vars'",
         call. = FALSE)
  plot.vars
}

.np_plot_conmode_surface_data <- function(object,
                                          level = NULL,
                                          neval = 50L,
                                          xtrim = c(0, 1),
                                          xq = NULL,
                                          plot.vars = NULL,
                                          errors = "none",
                                          alpha = 0.05,
                                          band = "pointwise",
                                          gaussian.draws = 9999L) {
  if (is.null(object$probabilities))
    stop("class probabilities are not available: fit with probabilities=TRUE or gradients=TRUE",
         call. = FALSE)
  training <- .np_plot_conmode_training_data(object)
  xtrain <- training$xtrain
  ytrain <- training$ytrain
  resolved <- .np_plot_conmode_resolve_level(object, ytrain, FALSE, level)
  level <- resolved$level
  lev <- resolved$levels
  neval <- .np_plot_conmode_resolve_neval(neval)
  xtrim <- .np_plot_conmode_resolve_xtrim(xtrim)

  p <- ncol(xtrain)
  xnames <- object$xnames
  if (is.null(xnames) || length(xnames) != p)
    xnames <- names(xtrain)
  xq <- .np_plot_conmode_resolve_xq(xq, p)
  plot.vars <- .np_plot_conmode_resolve_surface_vars(
    xtrain = xtrain,
    object = object,
    plot.vars = plot.vars
  )
  ivars <- match(plot.vars, xnames)

  grid1 <- .np_plot_conmode_grid_values(xtrain[[ivars[1L]]],
                                        neval = neval,
                                        xtrim = xtrim)
  grid2 <- .np_plot_conmode_grid_values(xtrain[[ivars[2L]]],
                                        neval = neval,
                                        xtrim = xtrim)
  base <- .np_plot_conmode_base_row(xtrain, xq)
  grid.index <- expand.grid(
    i1 = seq_along(grid1),
    i2 = seq_along(grid2),
    KEEP.OUT.ATTRS = FALSE
  )
  exdat <- base[rep(1L, nrow(grid.index)), , drop = FALSE]
  exdat[[ivars[1L]]] <- .np_plot_conmode_cast_like(grid1[grid.index$i1],
                                                   xtrain[[ivars[1L]]])
  exdat[[ivars[2L]]] <- .np_plot_conmode_cast_like(grid2[grid.index$i2],
                                                   xtrain[[ivars[2L]]])

  rhs <- rep.int(1.0, nrow(xtrain))
  pmat <- matrix(NA_real_, nrow(exdat), length(lev),
                 dimnames = list(NULL, lev))
  for (k in seq_along(lev)) {
    pmat[, k] <- npcdenshat(
      bws = object$bws,
      txdat = xtrain,
      tydat = ytrain,
      exdat = exdat,
      eydat = .np_plot_conmode_level_factor(ytrain, lev[k], nrow(exdat)),
      y = rhs,
      output = "apply"
    )
  }
  proper.control <- list()
  if (!is.null(object$proper.info$tol))
    proper.control$tol <- object$proper.info$tol
  proper.out <- .npConmodeProperProbabilities(
    pmat,
    levels = lev,
    proper = isTRUE(object$proper.requested),
    proper.control = proper.control
  )

  surface <- data.frame(
    variable1 = plot.vars[1L],
    variable2 = plot.vars[2L],
    grid_index1 = grid.index$i1,
    grid_index2 = grid.index$i2,
    x1 = exdat[[ivars[1L]]],
    x2 = exdat[[ivars[2L]]],
    probability = proper.out$probabilities[, match(level, lev)],
    level = level,
    view = "fixed",
    perspective = TRUE,
    stringsAsFactors = FALSE
  )
  if (!identical(errors, "none")) {
    se <- .np_plot_conmode_probability_se(
      object = object,
      xtrain = xtrain,
      ytrain = ytrain,
      exdat = exdat,
      level = level
    )
    se[proper.out$repaired.rows] <- NA_real_
    surface <- .np_plot_conmode_add_interval_columns(
      surface,
      se = se,
      errors = errors,
      alpha = alpha,
      band = band
    )
    if (identical(errors, "asymptotic") && band %in% c("simultaneous", "all"))
      surface <- .np_plot_conmode_joint_columns(surface, object, xtrain, ytrain,
        exdat, level, lev, se, alpha, band, gaussian.draws)
  }
  held.vars <- setdiff(xnames, plot.vars)
  held <- if (length(held.vars)) base[, held.vars, drop = FALSE] else data.frame()
  structure(
    list(
      surface = surface,
      grid = list(
        variables = plot.vars,
        values = setNames(list(grid1, grid2), plot.vars),
        dims = c(length(grid1), length(grid2))
      ),
      held = held,
      level = level,
      levels = lev,
      proper = proper.out$proper.info
    ),
    class = "np_conmode_surface_data"
  )
}

.np_plot_conmode_surface_matrix <- function(payload) {
  dims <- payload$grid$dims
  matrix(payload$surface$probability, nrow = dims[1L], ncol = dims[2L])
}

.np_plot_conmode_surface_intervals <- function(payload, band) {
  dims <- payload$grid$dims
  surface <- payload$surface
  if (!is.numeric(dims) || length(dims) != 2L || anyNA(dims) ||
      any(!is.finite(dims)) || any(dims < 1 | dims != floor(dims)) ||
      prod(dims) != nrow(surface))
    stop("conmode surface interval grid is incompatible with its payload", call. = FALSE)
  i <- surface$grid_index1
  j <- surface$grid_index2
  if (!is.numeric(i) || !is.numeric(j) || length(i) != nrow(surface) ||
      length(j) != nrow(surface) || anyNA(i) || anyNA(j) ||
      any(!is.finite(i)) || any(!is.finite(j)) ||
      any(i < 1 | i > dims[1L] | i != floor(i)) ||
      any(j < 1 | j > dims[2L] | j != floor(j)))
    stop("conmode surface interval indices are invalid", call. = FALSE)
  cell <- i + dims[1L] * (j - 1)
  if (anyDuplicated(cell))
    stop("conmode surface interval grid has duplicated cells", call. = FALSE)
  row.order <- order(cell)
  as.surface <- function(name) {
    values <- surface[[name]]
    if (!is.numeric(values) || length(values) != nrow(surface))
      stop("conmode surface interval column is missing or incompatible: ", name,
           call. = FALSE)
    matrix(values[row.order], nrow = dims[1L], ncol = dims[2L])
  }
  out <- list(z = as.surface("probability"),
              lower = as.surface("lower"), upper = as.surface("upper"),
              lower.all = NULL, upper.all = NULL)
  if (identical(band, "all")) {
    bands <- c("pointwise", "simultaneous", "bonferroni")
    out$lower.all <- setNames(lapply(paste0(bands, ".lower"), as.surface), bands)
    out$upper.all <- setNames(lapply(paste0(bands, ".upper"), as.surface), bands)
  }
  out
}

.np_plot_conmode_validate_zlim <- function(zlim) {
  if (is.null(zlim))
    return(NULL)
  if (!is.numeric(zlim) || length(zlim) != 2L || any(is.na(zlim)) ||
      zlim[1L] >= zlim[2L])
    stop("zlim must be a numeric length-two vector with zlim[1] < zlim[2]",
         call. = FALSE)
  zlim
}

.np_plot_conmode_surface_panel <- function(payload, dots, renderer = "base",
                                            errors = "none", band = "pointwise",
                                            alpha = 0.05, legend = TRUE) {
  vars <- payload$grid$variables
  x1 <- payload$grid$values[[1L]]
  x2 <- payload$grid$values[[2L]]
  intervals <- if (identical(errors, "none")) NULL else
    .np_plot_conmode_surface_intervals(payload, band)
  z <- if (is.null(intervals)) .np_plot_conmode_surface_matrix(payload) else intervals$z
  zlim <- .np_plot_conmode_validate_zlim(dots$zlim)
  if (is.null(zlim)) {
    zlim <- if (is.null(intervals)) c(0, 1) else
      range(c(0, 1, unlist(intervals, use.names = FALSE)), finite = TRUE)
  }

  theta <- .np_plot_scalar_default(dots$theta, 0)
  phi <- .np_plot_scalar_default(dots$phi, 20)
  main <- .np_plot_scalar_default(
    dots$main,
    paste0("Pr(Y=", payload$level, "|X=x)")
  )
  xlab <- .np_plot_scalar_default(dots$xlab, vars[1L])
  ylab <- .np_plot_scalar_default(dots$ylab, vars[2L])
  zlab <- .np_plot_scalar_default(dots$zlab, "Probability")
  border <- .np_plot_scalar_default(dots$border, .np_plot_color("surface_border"))

  if (identical(renderer, "rgl")) {
    rgl.view <- .np_plot_rgl_view_angles(theta = theta, phi = phi)
    rgl.controls <- if (is.null(intervals)) .np_plot_rgl_controls(dots) else
      .np_plot_rgl_controls(dots, legend = legend)
    return(.np_plot_render_surface_rgl(
        automatic.limits = .np_plot_rgl_automatic_limits(dots),
      xlim = dots$xlim, ylim = dots$ylim,
      x = x1,
      y = x2,
      z = z,
      xlab = xlab,
      ylab = ylab,
      zlab = zlab,
      main = main,
      theta = rgl.view$theta,
      phi = rgl.view$phi,
      col = dots$col,
      border = border,
      zlim = zlim,
      par3d.args = rgl.controls$par3d,
      view3d.args = rgl.controls$view3d,
      persp3d.args = rgl.controls$persp3d,
      grid3d.args = rgl.controls$grid3d,
      widget.args = rgl.controls$widget,
      draw.extras = if (is.null(intervals)) NULL else function() {
        .np_plot_error_surfaces_rgl(
          x = x1, y = x2, plot.errors.type = band,
          plot.errors.method = errors,
          lerr = intervals$lower, herr = intervals$upper,
          lerr.all = intervals$lower.all, herr.all = intervals$upper.all,
          surface3d.args = rgl.controls$surface3d,
          legend3d.args = rgl.controls$legend3d
        )
      }
    ))
  }

  persp.args <- list(
    x = x1,
    y = x2,
    z = z,
    theta = theta,
    phi = phi,
    ticktype = "detailed",
    xlab = xlab,
    ylab = ylab,
    zlab = zlab,
    zlim = zlim,
    main = main,
    col = grDevices::adjustcolor(
      .np_plot_persp_surface_colors(z = z, col = dots$col),
      alpha.f = .np_plot_surface_alpha("base")
    ),
    border = border
  )
  persp.args <- .np_plot_merge_user_args(
    persp.args,
    .np_plot_user_args(dots, "persp")
  )
  if (!is.null(intervals) && "sub" %in% names(dots))
    persp.args$sub <- dots$sub
  persp.args <- .np_plot_apply_limits(persp.args, dots$xlim, dots$ylim)
  persp.mat <- .np_plot_render_surface_base_frame(
    persp.args = persp.args,
    xlim = range(x1, finite = TRUE),
    ylim = range(x2, finite = TRUE),
    zlim = zlim
  )
  if (!is.null(intervals)) {
    .np_plot_draw_error_wireframes_persp(
      x = x1, y = x2, persp.mat = persp.mat, plot.errors.type = band,
      lerr = intervals$lower, herr = intervals$upper,
      lerr.all = intervals$lower.all, herr.all = intervals$upper.all,
      border = .np_plot_color("context_wire"),
      lwd = .np_plot_scalar_default(dots$lwd, graphics::par()$lwd),
      annotation = .np_plot_variability_annotation_spec(
        plot.errors.method = errors, plot.errors.type = band,
        plot.errors.alpha = alpha, plot.errors.center = "estimate",
        sub.supplied = "sub" %in% names(dots), plot.args = persp.args,
        continuous = TRUE, fixed = TRUE
      )
    )
    if (identical(band, "all"))
      .np_plot_draw_all_band_legend(
        legend = legend, x = "topright", plot.errors.method = errors,
        lerr.all = intervals$lower.all, herr.all = intervals$upper.all
      )
  }
  invisible(NULL)
}

.np_plot_conmode_panel <- function(dat,
                                   gradients = FALSE,
                                   level,
                                   plot.user.args = list(),
                                   line.user.args = list(),
                                   data_rug = FALSE,
                                   main = NULL,
                                   xlab = NULL,
                                   ylab = NULL,
                                   annotation = NULL) {
  x <- dat$x
  y <- if (isTRUE(gradients)) dat$effect else dat$probability
  y <- .np_plot_geometry_values(y)
  vname <- dat$variable[1L]
  if (is.null(main))
    main <- if (isTRUE(gradients)) {
      paste0("Effect on Pr(Y=", level, "|X=x)")
    } else {
      paste0("Pr(Y=", level, "|X=x)")
    }
  if (is.null(xlab))
    xlab <- vname
  if (is.null(ylab))
    ylab <- if (isTRUE(gradients)) {
      .np_plot_gradient_axis_label(
        target = paste0("Pr(Y=", level, "|X=x)"),
        predictor = vname,
        categorical = is.factor(x)
      )
    } else {
      "Probability"
    }

  fixed.grid <- identical(dat$view[1L], "fixed")
  if (is.factor(x) && !is.ordered(x) && !isTRUE(fixed.grid)) {
    args <- .np_plot_merge_user_args(
      list(formula = y ~ x, xlab = xlab, ylab = ylab, main = main),
      plot.user.args
    )
    do.call(graphics::boxplot, .np_plot_literal_labels(args))
    return(invisible(NULL))
  }

  xplot <- if (is.factor(x)) as.numeric(x) else x
  ord <- order(xplot)
  interval.cols <- !isTRUE(gradients) && all(c("lower", "upper") %in% names(dat))
  ylim.interval <- NULL
  if (interval.cols) {
    ylim.interval <- range(c(y, dat$lower, dat$upper), finite = TRUE)
    if (!all(is.finite(ylim.interval)))
      ylim.interval <- NULL
  }
  args <- .np_plot_merge_user_args(
    list(x = xplot[ord], y = y[ord],
         type = if (is.factor(x) && !is.ordered(x)) "p" else "l",
         xlab = xlab, ylab = ylab, main = main),
    line.user.args
  )
  if (is.null(args$ylim) && !is.null(ylim.interval))
    args$ylim <- ylim.interval
  args <- .np_plot_merge_user_args(
    args,
    plot.user.args
  )
  if (!any(is.finite(y)) && is.null(args$ylim))
    args$ylim <- c(-1, 1)
  if (is.factor(x)) {
    args$xaxt <- "n"
    do.call(graphics::plot, .np_plot_literal_labels(args))
    graphics::axis(1L, at = seq_along(levels(x)), labels = levels(x))
  } else {
    do.call(graphics::plot, .np_plot_literal_labels(args))
  }
  if (isTRUE(data_rug) && is.numeric(xplot))
    graphics::rug(xplot)
  if (interval.cols) {
    lower <- dat$lower[ord]
    upper <- dat$upper[ord]
    xord <- xplot[ord]
    good <- is.finite(xord) & is.finite(lower) & is.finite(upper)
    if (any(good)) {
      if (is.factor(x) && !is.ordered(x)) {
        graphics::segments(xord[good], lower[good], xord[good], upper[good],
                           col = .np_plot_color("interval_context"), lty = .np_plot_lty("interval"))
      } else {
        geometry <- .np_plot_interval_geometry(xord, lower, upper)
        graphics::lines(geometry$x, geometry$lower, col = .np_plot_color("interval_context"), lty = .np_plot_lty("interval"))
        graphics::lines(geometry$x, geometry$upper, col = .np_plot_color("interval_context"), lty = .np_plot_lty("interval"))
      }
      if (!is.null(annotation)) {
        annotation$plot.args$main <- args$main
        annotation$plot.args$xlab <- args$xlab
        annotation$continuous <- !is.factor(x)
        .np_plot_draw_variability_annotation(annotation)
      }
    }
  }
  invisible(NULL)
}

.np_plot_conmode <- function(object, ...,
                             gradients = FALSE,
                             level = NULL,
                             output = c("plot", "data", "plot-data"),
                             layout = TRUE,
                             legend = TRUE,
                             .plot_dots_call = NULL) {
  data.rug <- FALSE
  dot.names <- .np_plot_dot_names(.plot_dots_call)
  .np_plot_check_public_names(dot.names)
  if (any(!nzchar(dot.names)))
    stop("unnamed plot arguments are not supported for plot.conmode",
         call. = FALSE)
  interval.args <- c("errors", "interval", "band", "alpha", "gaussian.draws", "bootstrap", "B", "center",
                     "render.control",
                     "boot.control", "plot.errors.method", "plot.errors.type",
                     "plot.errors.alpha", "plot.errors.boot.method",
                     "plot.errors.boot.num", "plot.errors.boot.nonfixed",
                     "plot.errors.boot.wild", "plot.errors.boot.blocklen",
                     "plot.errors.center", "plot.errors.style",
                     "plot.errors.bar", "plot.errors.bar.num")
  surface.args <- c("renderer", "perspective", "persp", "plot.vars")
  grid.args <- c("neval", "grid.control", "view", "xtrim", "xq")
  grid.supplied <- intersect(dot.names[nzchar(dot.names)], grid.args)
  rgl.prefixed.args <- dot.names[startsWith(dot.names, "rgl.")]
  allowed <- unique(c("gradients", "level", "output", "data.rug",
                      "random.seed",
                      "layout", "legend", grid.args, surface.args,
                      interval.args, rgl.prefixed.args,
                      .np_plot_graphics_arg_names()))
  .np_plot_stop_unused_args(setdiff(dot.names[nzchar(dot.names)], allowed),
                            allowed)
  dots <- .np_plot_unique_args(list(...))
  if (identical(dots[["errors", exact = TRUE]], "score"))
    return(.np_class_score_plot(object, level, gradients, dots, match.arg(output),
                                layout, legend, dot.names))
  perspective.raw <- dots$perspective
  persp.raw <- dots$persp
  dots$perspective <- NULL
  dots$persp <- NULL
  dots <- .np_plot_normalize_public_dots(dots, context = "plot.conmode",
    allow_asymptotic_bias = .np_class_process_ok(object$bws,dot.names,
      dots[["interval",exact=TRUE]],gradients))
  family.request <- dots[[".np.interval.request", exact = TRUE]]
  dots$.np.interval.request <- NULL
  if (!is.null(perspective.raw))
    dots$perspective <- perspective.raw
  if (!is.null(persp.raw))
    dots$persp <- persp.raw
  if (!is.null(dots$plot.behavior)) {
    output <- dots$plot.behavior
    dots$plot.behavior <- NULL
  }
  if (!is.null(dots$plot.rug)) {
    data.rug <- dots$plot.rug
    dots$plot.rug <- NULL
  }
  if (!is.null(dots$plot.par.mfrow)) {
    layout <- dots$plot.par.mfrow
    dots$plot.par.mfrow <- NULL
  }
  random.seed <- if (!is.null(dots$random.seed)) dots$random.seed else 42L
  dots$random.seed <- NULL
  npValidateNonNegativeInteger(random.seed, "random.seed")
  errors <- if (is.null(dots$plot.errors.method)) "none" else
    .np_plot_scalar_match(dots$plot.errors.method,
                          c("none", "bootstrap", "asymptotic"),
                          "plot.errors.method")
  band <- if (is.null(dots$plot.errors.type)) "pointwise" else
    .np_plot_scalar_match(dots$plot.errors.type,
                          c("pmzsd", "pointwise", "bonferroni",
                            "simultaneous", "all"),
                          "plot.errors.type")
  joint.request <- identical(errors, "asymptotic") && band %in% c("simultaneous", "all")
  gaussian.draws <- if (is.null(dots$gaussian.draws)) 9999L else dots$gaussian.draws
  if (!is.null(dots$gaussian.draws) && !joint.request)
    stop("gaussian.draws requires asymptotic simultaneous or all bands", call. = FALSE)
  if (joint.request)
    gaussian.draws <- .np_plot_gaussian_integer(gaussian.draws, "gaussian.draws")
  dots$gaussian.draws <- NULL
  alpha <- if (is.null(dots$plot.errors.alpha)) 0.05 else
    dots$plot.errors.alpha
  center <- if (is.null(dots$plot.errors.center)) "estimate" else
    .np_plot_scalar_match(dots$plot.errors.center,
                          c("estimate", "bias-corrected"),
                          "plot.errors.center")
  if (!is.numeric(alpha) || length(alpha) != 1L ||
      is.na(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("plot.errors.alpha must lie in (0, 0.5)", call. = FALSE)
  bootstrap <- if (is.null(dots$plot.errors.boot.method)) "inid" else
    .np_plot_scalar_match(dots$plot.errors.boot.method,
                          c("wild", "inid", "fixed", "geom"),
                          "plot.errors.boot.method")
  B <- if (is.null(dots$plot.errors.boot.num)) 399L else
    dots$plot.errors.boot.num
  if (!is.numeric(B) || length(B) != 1L || is.na(B) || B < 1)
    stop("plot.errors.boot.num must be a positive numeric scalar",
         call. = FALSE)
  B <- as.integer(B)
  boot.blocklen <- dots$plot.errors.boot.blocklen
  process.method <- if (is.null(dots$plot.errors.boot.method)) "wild" else bootstrap
  process.law <- if (process.method=="wild") .np_plot_data_field(dots,"plot.errors.boot.wild","rademacher") else process.method
  ordinary.sd <- isTRUE(family.request[["ordinary.bootstrap.sd"]])
  strict.sd <- !ordinary.sd && identical(family.request[["interval"]], "sd")
  case.percentile <- identical(family.request[["interval"]], "percentile") &&
    identical(errors, "bootstrap") && process.method %in% c("inid", "fixed", "geom") &&
    identical(center, "bias-corrected") && !isTRUE(dots$perspective) && !isTRUE(dots$persp)
  process <- identical(center,"bias-corrected") && errors %in% c("bootstrap","asymptotic") &&
    (identical(process.method,"wild") ||
     (strict.sd && identical(errors,"bootstrap") && identical(process.method,"inid")) ||
     case.percentile) &&
    (is.null(boot.blocklen) || (case.percentile && process.method %in% c("fixed", "geom"))) &&
    (is.null(dots[["plot.errors.boot.nonfixed"]]) ||
     identical(dots[["plot.errors.boot.nonfixed"]],"exact")) &&
    .np_class_process_ok(object$bws,dot.names,family.request$interval,gradients)
  strict.percentile <- identical(family.request[["interval"]], "percentile") &&
    identical(center, "bias-corrected") && identical(errors, "bootstrap")
  if (strict.percentile && !process && !isTRUE(gradients) &&
      !identical(bootstrap, "wild"))
    .np_plot_percentile_correction_error()
  if (strict.sd && !process)
    stop("Class interval='sd' requires eligible corrected LC probabilities and Gaussian, wild or calibrated independent pairs inference.", call. = FALSE)
  if (!process && !identical(center, "estimate") && !identical(errors, "bootstrap"))
    stop("bias-corrected interval centering requires errors=\"bootstrap\"",
         call. = FALSE)
  unsupported.interval <- intersect(
    names(dots),
    c("plot.errors.style", "plot.errors.bar", "plot.errors.bar.num")
  )
  if (length(unsupported.interval))
    stop("plot.conmode probability intervals currently use simple asymptotic line/error-bar rendering; render.control/style arguments are not yet implemented",
         call. = FALSE)
  gradients <- npValidateScalarLogical(gradients, "gradients")
  if (identical(errors, "bootstrap") && isTRUE(gradients))
    stop("plot.conmode gradient/effect intervals currently require errors=\"asymptotic\"",
         call. = FALSE)
  data.rug <- npValidateScalarLogical(data.rug, "data.rug")
  renderer <- "base"
  if (!is.null(dots$renderer))
    renderer <- .np_plot_match_renderer(dots$renderer)
  perspective <- FALSE
  perspective.supplied <- !is.null(dots$perspective)
  persp.supplied <- !is.null(dots$persp)
  if (perspective.supplied)
    perspective <- npValidateScalarLogical(dots$perspective, "perspective")
  if (persp.supplied) {
    persp.value <- npValidateScalarLogical(dots$persp, "persp")
    if (perspective.supplied && !identical(perspective, persp.value))
      stop("conflicting plot.conmode arguments: 'perspective' and 'persp'",
           call. = FALSE)
    perspective <- persp.value
  }
  if (!is.null(dots$plot.vars) && !isTRUE(perspective))
    stop("'plot.vars' is only supported for fixed surface payloads with perspective=TRUE",
         call. = FALSE)
  if (!identical(renderer, "base") && !isTRUE(perspective))
    stop("renderer='rgl' is supported only for fixed surface payloads with perspective=TRUE",
         call. = FALSE)
  if (isTRUE(perspective) && isTRUE(gradients))
    stop("surface plot.conmode payloads are currently available for probabilities, not gradients",
         call. = FALSE)
  if (process && isTRUE(perspective)) {
    if (strict.sd) stop("Class interval='sd' requires one-dimensional views.", call. = FALSE)
    if (identical(errors, "asymptotic"))
      stop("Corrected Gaussian class intervals require one-dimensional views.", call. = FALSE)
    process <- FALSE
  }
  view <- dots$view
  if (is.null(view))
    view <- if (isTRUE(perspective) || length(grid.supplied)) "fixed" else "sample"
  view <- .np_plot_scalar_match(view, c("sample", "fixed"), "view")
  if (identical(view, "sample"))
    .np_plot_reject_unconstructed_grid(dots, "plot.conmode(view='sample')",
                                      "use view='fixed' for grid controls")
  if (isTRUE(perspective) && !identical(view, "fixed"))
    stop("surface plot.conmode payloads require view='fixed'",
         call. = FALSE)
  neval <- dots$neval
  if (is.null(neval))
    neval <- 50L
  xtrim <- dots$xtrim
  xq <- dots$xq
  if (!is.null(dots$grid.control)) {
    if (!inherits(dots$grid.control, "np_grid_control"))
      stop("grid.control must be created by np_grid_control()", call. = FALSE)
    if (!is.null(dots$grid.control$slices))
      stop("grid.control$slices is not yet supported for plot.conmode",
           call. = FALSE)
    if (!is.null(dots$grid.control$xtrim))
      xtrim <- dots$grid.control$xtrim
    if (!is.null(dots$grid.control$xq))
      xq <- dots$grid.control$xq
  }
  if (is.null(xtrim))
    xtrim <- c(0, 1)
  plot.par.mfrow <- .np_plot_resolve_mfrow(.np_plot_match_layout(layout))
  output <- match.arg(output)
  if (identical(output, "both"))
    output <- "plot-data"
  output <- .np_plot_scalar_match(output, c("plot", "data", "plot-data"), "output")
  if (identical(errors, "bootstrap") && isTRUE(perspective))
    stop("surface bootstrap intervals are not yet implemented for plot.conmode; use one-dimensional views or errors=\"asymptotic\"",
         call. = FALSE)
  plot.user.args <- .np_plot_apply_limits(
    .np_plot_user_args(dots, "plot"), dots$xlim, dots$ylim)
  line.user.args <- .np_plot_user_args(dots, "lines")
  if (!is.null(dots$type))
    line.user.args$type <- dots$type

  mixed <- NULL
  if (!process && !gradients && !perspective && errors == "bootstrap" &&
      center == "bias-corrected" && bootstrap == "inid" &&
      is.null(family.request[["interval"]]) && is.null(boot.blocklen) &&
      (is.null(dots[["plot.errors.boot.nonfixed"]]) ||
       identical(dots[["plot.errors.boot.nonfixed"]], "exact"))) {
    mixed <- .np_class_mixed_plan(object)
    if (!is.null(mixed)) {
      process <- TRUE
      process.method <- "inid"
      band <- unname(band)
    }
  }
  grouped <- FALSE
  if (!process && !gradients && !perspective && errors == "bootstrap" &&
      center == "bias-corrected" && bootstrap == "inid" &&
      is.null(family.request[["interval"]]) && is.null(boot.blocklen) &&
      (is.null(dots[["plot.errors.boot.nonfixed"]]) ||
       identical(dots[["plot.errors.boot.nonfixed"]], "exact")) &&
      identical(object[["regtype"]], "lc") &&
      identical(object$bws[["type"]], "fixed") && isTRUE(object$bws[["ixord"]])) {
    .np_conditional_require_replay_policy(object, "plot.conmode")
    training <- .np_plot_conmode_training_data(object)
    g <- training$xtrain[[1L]]
    grouped <- is.ordered(g) && is.factor(training$ytrain[[1L]]) &&
      !anyNA(g) && !anyNA(training$ytrain) && length(g) > 0L
    if (grouped) {
      process <- TRUE
      process.method <- "inid"
      band <- unname(band)
    }
  }
  compute <- function(process) .np_with_seed(random.seed, {
    build.errors <- if (process) "none" else errors
    frames <- if (isTRUE(perspective)) {
      .np_plot_conmode_surface_data(
        object,
        level = level,
        neval = neval,
        xtrim = xtrim,
        xq = xq,
        plot.vars = dots$plot.vars,
        errors = build.errors,
        alpha = alpha,
        band = band,
        gaussian.draws = gaussian.draws
      )
    } else if (identical(view, "fixed")) {
      .np_plot_conmode_grid_data(
        object,
        gradients = gradients,
        level = level,
        neval = neval,
        xtrim = xtrim,
        xq = xq,
        errors = build.errors,
        alpha = alpha,
        band = band,
        center = if (process) "estimate" else center,
        bootstrap = bootstrap,
        B = B,
        blocklen = boot.blocklen,
        gaussian.draws = gaussian.draws, .ordinary.sd = ordinary.sd
      )
    } else {
      .np_plot_conmode_data(
        object,
        gradients = gradients,
        level = level,
        errors = build.errors,
        alpha = alpha,
        band = band,
        center = if (process) "estimate" else center,
        bootstrap = bootstrap,
        B = B,
        blocklen = boot.blocklen,
        gaussian.draws = gaussian.draws, .ordinary.sd = ordinary.sd
      )
    }
    if (!is.null(mixed)) .np_plot_corrected_activity_run("Calibrating class scores",
      .np_class_mixed_pairs(frames, mixed, B, as.numeric(alpha), band, view)) else
    if (grouped) .np_class_group_pairs(frames, training, B, as.numeric(alpha), band) else
    if (process) .np_class_process(frames,object,view,errors,band,alpha,
      if (errors=="bootstrap") B else gaussian.draws,process.law,family.request$interval,boot.blocklen) else frames
  })

  decline <- NULL
  plot.data <- tryCatch(compute(process), np_class_unavailable = identity)
  if (inherits(plot.data, "np_class_unavailable")) {
    if (!process || !identical(errors, "bootstrap") || strict.sd || strict.percentile)
      stop(plot.data)
    decline <- conditionMessage(plot.data)
    warning("Joint class correction unavailable. ", decline,
            ". Trying ordinary probability bootstrap intervals.", call. = FALSE)
    process <- FALSE
    plot.data <- compute(FALSE)
  }
  ordinary.spread <- !process && identical(errors, "bootstrap") && identical(center, "bias-corrected")
  if (ordinary.spread) {
    if (strict.percentile) .np_plot_percentile_correction_error()
    descriptive <- .np_plot_descriptive_request(dot.names)
    .np_plot_ordinary_warning(descriptive)
  }
  plot.result <- if (!identical(output, "plot"))
    .np_plot_data_from_conmode(plot.data,
      list(errors = errors, band = band, alpha = alpha, center = center,
           bootstrap = if (process && identical(errors,"bootstrap")) process.method else bootstrap,
           B = B, gradients = gradients, view = view,
           gaussian_draws = gaussian.draws, random_seed = random.seed,
           argument_origin = list(version = 1L, supplied = .np_plot_data_supplied_names(dot.names))), gradients = gradients,
      interval.request = family.request,
      style = c(dots[intersect(names(dots), c("xlim", "ylim", "zlim", "xlab", "ylab", "zlab",
        "main", "sub", "col", "lty", "lwd", "pch", "cex",
        if (isTRUE(perspective)) c("theta", "phi", "border")))], list(legend = legend))) else NULL
  if (ordinary.spread && descriptive)
    plot.result <- .np_plot_descriptive(plot.result)
  if (!process && identical(errors, "bootstrap") &&
      bootstrap %in% c("fixed", "geom") && inherits(plot.result, "np_plot_data")) {
    # The ordinary probability drawer validates this integer before returning.
    for (i in seq_along(plot.result$inference))
      plot.result$inference[[i]]$block_length <- as.integer(boot.blocklen)
  }
  if (!is.null(decline) && inherits(plot.result,"np_plot_data"))
    for (i in seq_along(plot.result$inference))
      plot.result$inference[[i]]$conditioning <- paste("Ordinary probability bootstrap.",decline)

  if (isTRUE(perspective)) {
    if (identical(output, "data"))
      return(plot.result)
    render.out <- .np_plot_conmode_surface_panel(plot.data, dots,
                                                 renderer = renderer,
                                                 errors = errors, band = band,
                                                 alpha = alpha, legend = legend)
    if (identical(renderer, "rgl"))
      return(.np_plot_rgl_finalize(
        rgl.out = render.out,
        plot.behavior = output,
        plot.data = plot.result
      ))
    if (identical(output, "plot-data"))
      return(plot.result)
    return(invisible(NULL))
  }
  level <- plot.data[[1L]]$level[1L]

  if (identical(output, "data"))
    return(plot.result)

  plot.user.args[["sub"]] <- dots[["sub"]]

  oldpar <- NULL
  annotation.context <- .np_plot_variability_context(
    isTRUE(plot.par.mfrow) && length(plot.data) > 1L
  )
  if (isTRUE(plot.par.mfrow) && length(plot.data) > 1L) {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(oldpar), add = TRUE)
    graphics::par(mfrow = grDevices::n2mfrow(length(plot.data)))
  }

  for (i in seq_along(plot.data)) {
    .np_plot_variability_panel_begin(annotation.context)
    panel.dots <- plot.user.args
    if (!is.null(dots$main) && length(plot.data) > 1L)
      panel.dots$main <- .np_plot_conmode_panel_title(dots$main, names(plot.data)[i])
    joint.all <- process || (identical(errors, "asymptotic") &&
      (identical(band, "all") || isTRUE(gradients)) &&
      !is.null(attr(plot.data[[i]], "band.calibration", exact = TRUE)))
    panel <- if (joint.all) function(...) .np_plot_conmode_all_panel(..., legend = legend, band = band, errors = errors, corrected = process && !ordinary.sd) else
      .np_plot_conmode_panel
    panel(
      plot.data[[i]],
      gradients = gradients,
      level = level,
      plot.user.args = panel.dots,
      line.user.args = line.user.args,
      main = dots$main,
      xlab = dots$xlab,
      ylab = dots$ylab,
      data_rug = data.rug,
      annotation = .np_plot_variability_annotation_spec(
        errors, band, alpha, center,
        construction = if (ordinary.sd) "ordinary-bootstrap-sd" else if (ordinary.spread) "ordinary-spread",
        sub.supplied = "sub" %in% names(dots),
        plot.args = dots,
        context = annotation.context
      )
    )
  }

  if (identical(output, "plot-data"))
    return(plot.result)
  invisible(NULL)
}
.np_plot_singleindex <- function(object, ..., .plot_dots_call = NULL)
  .np_plot_from_slot(object, "bws", ...,
                     .plot_dots_call = .plot_dots_call,
                     .plot_context = "plot.singleindex")
.np_plot_smoothcoefficient <- function(object, ..., .plot_dots_call = NULL) {
  obj.bws <- .np_plot_restore_bandwidth_from_call(
    object = object,
    bws = object$bws,
    caller_env = parent.frame(2L)
  )
  .np_plot_validate_public_dots(
    .plot_dots_call,
    method = .np_plot_compat_dispatch,
    bws = obj.bws,
    context = "plot.smoothcoefficient"
  )
  dots <- list(...)
  structural.bands <- .np_plot_structural_request(obj.bws, dots)
  dots <- .np_plot_normalize_public_dots(dots, context = "plot.smoothcoefficient",
    allow_asymptotic_bias = structural.bands, structural.bands = structural.bands)

  if (is.null(dots$xdat) && is.null(dots$ydat) && is.null(dots$zdat) &&
      isTRUE(object$trainiseval) &&
      !is.null(object$eval) &&
      !is.null(object$mean) &&
      !is.null(object$resid) &&
      length(object$mean) == length(object$resid) &&
      all(is.finite(object$mean)) &&
      all(is.finite(object$resid))) {
    if (is.list(object$eval) && !is.null(object$eval$exdat)) {
      dots$xdat <- object$eval$exdat
      if (!is.null(object$eval$ezdat))
        dots$zdat <- object$eval$ezdat
    } else {
      dots$xdat <- object$eval
    }
    dots$ydat <- .np_plot_reconstruct_response(object, obj.bws,
                                                 "plot.smoothcoefficient")
  }

  do.call(.np_plot_call_method,
          .np_plot_literal_labels(c(list(method = .np_plot_compat_dispatch, .np.public.names = names(.plot_dots_call), bws = obj.bws), dots)))
}
.np_plot_plregression <- function(object, ..., .plot_dots_call = NULL) {
  obj.bws <- .np_plot_restore_bandwidth_from_call(
    object = object,
    bws = .np_plreg_bws(object, where = "plot.plregression"),
    caller_env = parent.frame(2L)
  )
  .np_plot_validate_public_dots(
    .plot_dots_call,
    method = .np_plot_compat_dispatch,
    bws = obj.bws,
    context = "plot.plregression"
  )
  dots <- list(...)
  structural.bands <- .np_plot_structural_request(obj.bws, dots)
  dots <- .np_plot_normalize_public_dots(dots, context = "plot.plregression",
    allow_asymptotic_bias = structural.bands, structural.bands = structural.bands)

  if (is.null(dots$xdat) && is.null(dots$ydat) && is.null(dots$zdat) &&
      isTRUE(object$trainiseval) &&
      !is.null(object$evalx) &&
      !is.null(object$evalz) &&
      !is.null(object$mean) &&
      !is.null(object$resid) &&
      NROW(object$evalx) == NROW(object$evalz) &&
      NROW(object$evalx) == length(object$mean) &&
      length(object$mean) == length(object$resid) &&
      all(is.finite(object$mean)) &&
      all(is.finite(object$resid))) {
    dots$xdat <- object$evalx
    dots$ydat <- .np_plot_reconstruct_response(object, obj.bws,
                                                 "plot.plregression")
    dots$zdat <- object$evalz
  }

  if (is.null(dots$xdat) && is.null(dots$ydat) && is.null(dots$zdat)) {
    training <- .np_plot_plreg_training_data(obj.bws)
    if (!is.null(training$xdat) &&
        !is.null(training$ydat) &&
        !is.null(training$zdat)) {
      dots$xdat <- training$xdat
      dots$ydat <- training$ydat
      dots$zdat <- training$zdat
    }
  }

  do.call(.np_plot_call_method,
          .np_plot_literal_labels(c(list(method = .np_plot_compat_dispatch, .np.public.names = names(.plot_dots_call),
                 bws = obj.bws,
                 where = "plot.plregression()"),
            dots)))
}

.np_plot_bandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_bandwidth_engine, bws = bws, ..., where = "plot.bandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.bandwidth")
}
.np_plot_rbandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_rbandwidth_engine, bws = bws, ..., where = "plot.rbandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.rbandwidth")
}
.np_plot_dbandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_dbandwidth_engine, bws = bws, ..., where = "plot.dbandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.dbandwidth")
}
.np_plot_conbandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_conbandwidth_engine, bws = bws, ..., where = "plot.conbandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.conbandwidth")
}
.np_plot_condbandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_condbandwidth_engine, bws = bws, ..., where = "plot.condbandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.condbandwidth")
}
.np_plot_plbandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_plbandwidth_engine, bws = bws, ..., where = "plot.plbandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.plbandwidth")
}
.np_plot_sibandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_sibandwidth_engine, bws = bws, ..., where = "plot.sibandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.sibandwidth")
}
.np_plot_scbandwidth <- function(bws, ...) {
  .np_plot_call_method(.np_plot_scbandwidth_engine, bws = bws, ..., where = "plot.scbandwidth()",
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.scbandwidth")
}

plot.bandwidth <- function(x, ...) .np_plot_bandwidth(x, ...)
plot.rbandwidth <- function(x, ...) .np_plot_rbandwidth(x, ...)
plot.dbandwidth <- function(x, ...) .np_plot_dbandwidth(x, ...)
plot.conbandwidth <- function(x, ...) .np_plot_conbandwidth(x, ...)
plot.condbandwidth <- function(x, ...) .np_plot_condbandwidth(x, ...)
plot.plbandwidth <- function(x, ...) .np_plot_plbandwidth(x, ...)
plot.sibandwidth <- function(x, ...) .np_plot_sibandwidth(x, ...)
plot.scbandwidth <- function(x, ...) .np_plot_scbandwidth(x, ...)

plot.npregression <- function(x, ..., shape = NULL, band.target = "unrestricted")
  .np_plot_npregression(x, ..., shape = shape, band.target = band.target,
                        .plot_dots_call = match.call(expand.dots = FALSE)$...)
plot.npdensity <- function(x, ..., shape = NULL) {
  if (!is.null(shape) || !is.null(x[["shape", exact = TRUE]]))
    return(.np_shape_plot(x, ..., shape = shape))
  .np_plot_npdensity(x, ...,
                     .plot_dots_call = match.call(expand.dots = FALSE)$...)
}
plot.condensity <- function(x, ..., shape = NULL) {
  if (!is.null(shape)) {
    if (!inherits(shape, "npcdensshape") || !identical(x, shape$unrestricted))
      stop("shape must come from this unrestricted conditional density fit", call. = FALSE)
    return(plot(shape, ...))
  }
  .np_plot_condensity(x, ..., .plot_dots_call = match.call(expand.dots = FALSE)$...)
}
plot.condistribution <- function(x, ...)
  .np_plot_condistribution(x, ...,
                           .plot_dots_call = match.call(expand.dots = FALSE)$...)
plot.npdistribution <- function(x, ...)
  .np_plot_npdistribution(x, ...,
                          .plot_dots_call = match.call(expand.dots = FALSE)$...)
plot.qregression <- function(x, ..., shape = NULL) {
  if (!is.null(shape)) return(.np_quantile_shape_plot(x, shape, ...))
  .np_plot_qregression(x, ...,
                       .plot_dots_call = match.call(expand.dots = FALSE)$...)
}
plot.conmode <- function(x, ...)
  .np_plot_conmode(x, ...,
                   .plot_dots_call = match.call(expand.dots = FALSE)$...)
plot.singleindex <- function(x, ..., shape = NULL) {
  if (!is.null(shape) || !is.null(x[["shape", exact = TRUE]]))
    return(.np_shape_plot(x, ..., shape = shape))
  .np_plot_singleindex(x, ...,
                       .plot_dots_call = match.call(expand.dots = FALSE)$...)
}
plot.smoothcoefficient <- function(x, ..., shape = NULL) {
  if (!is.null(shape) || !is.null(x[["shape", exact = TRUE]]))
    return(.np_shape_plot(x, ..., shape = shape))
  .np_plot_smoothcoefficient(x, ...,
                             .plot_dots_call = match.call(expand.dots = FALSE)$...)
}
plot.plregression <- function(x, ..., shape = NULL) {
  if (!is.null(shape) || !is.null(x[["shape", exact = TRUE]]))
    return(.np_shape_plot(x, ..., shape = shape))
  .np_plot_plregression(x, ...,
                        .plot_dots_call = match.call(expand.dots = FALSE)$...)
}
