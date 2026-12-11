.np_iv_asymptotic_bands <- function(object, spec, supplied, graphics, output) {
  if (!is.null(object[["iv.shape.display"]]))
    stop("IV asymptotic standard errors require an unrestricted fit", call. = FALSE)
  if (any(c("bootstrap", "interval", "B", "boot.control", "wild") %in% names(supplied)))
    stop("Bootstrap controls require bootstrap errors", call. = FALSE)
  for (key in intersect(names(supplied), c("band", "alpha", "center", "gaussian.draws")))
    if (length(supplied[[key]]) != 1L || anyNA(supplied[[key]]))
      stop(key, " must specify one value", call. = FALSE)
  req <- .np_plot_data_request(supplied)
  req$band <- if (is.null(supplied$band)) "pointwise" else
    match.arg(supplied$band, c("pointwise", "simultaneous", "bonferroni", "all"))
  req$center <- match.arg(req$center, c("estimate", "bias-corrected"))
  if (!is.numeric(req$alpha) || !is.finite(req$alpha) || req$alpha <= 0 || req$alpha >= 1)
    stop("alpha must lie strictly between zero and one", call. = FALSE)
  joint <- req$band %in% c("simultaneous", "all")
  if (!joint && "gaussian.draws" %in% names(supplied))
    stop("gaussian.draws requires simultaneous or all asymptotic bands", call. = FALSE)
  draws <- .np_iv_validate_integer(req$gaussian_draws, "gaussian.draws", 2L)
  s <- .np_iv_tuning(object, "npregiv")
  calc <- .np_iv_if_prepare(s)
  at <- spec$curve.args$x
  site <- spec$sites
  coordinate <- 1L
  partial <- as.integer(spec$gradients)
  if (!is.null(site)) {
    ord <- order(site$z[[site$variable]])
    points <- .np_iv_plot_columns(site$z, site$x)[ord,,drop=FALSE]
    coordinate <- site$variable
    if (spec$gradients) partial <- site$partial
    raw <- calc(points, partial)
  } else if (isTRUE(spec$evaluated)) {
    points <- as.data.frame(at)
    raw <- calc(points, partial)
  } else {
    z <- as.data.frame(s$design$z)
    raw <- calc(z, partial, training = TRUE)
    ord <- order(z[[1L]])
    raw <- list(value = raw$value[ord], scores = raw$scores[ord,,drop = FALSE])
    points <- z[ord,,drop=FALSE]
  }
  if (!.np_iv_if_match(raw$value, spec$curve.args$y))
    stop("The influence calculation could not reproduce this displayed IV target", call. = FALSE)
  corrected <- identical(req$center, "bias-corrected")
  pilot <- NULL
  center <- raw
  if (corrected) {
    pilot <- list(z = .np_iv_plot_dictionary_spec(.np_iv_plot_columns(s$design$z, s$design$x), c(-.4,.4)),
                  w = .np_iv_plot_dictionary_spec(.np_iv_plot_columns(s$design$w, s$design$x), seq(-.72,.72,length.out=4L)))
    center <- .np_iv_if_correct(s, points, if (spec$gradients) coordinate else 0L, pilot, raw, calc, object$phi)
  }
  # A duplicate coordinate contributes only once to the finite comparison
  # family if it has the same center and influence row.
  distinct <- !duplicated(at)
  lookup <- match(at, at[distinct])
  if (any(!distinct) && !isTRUE(all.equal(unname(center$scores),
      unname(center$scores[which(distinct)[lookup],,drop=FALSE]), tolerance=1e-10)))
    stop("The same IV plot coordinate has distinct case contributions", call. = FALSE)
  process <- list(center = center$value[distinct], rows = center$scores[distinct,,drop = FALSE],
                  residual = rep(1, length(s$response)))
  seed <- if ("random.seed" %in% names(supplied)) supplied[["random.seed"]] else 42L
  run <- function() .np_plot_structural_gaussian(process, req$alpha, req$band, draws)
  limits <- if (joint) .np_with_seed(seed, run()) else run()
  saved <- .np_plot_data_from_iv(spec, spec$variable)
  target <- saved$targets
  target$inference_id <- "iv_asymptotic"
  panel <- saved$panels[[1L]]
  panel$values <- .np_plot_data_values(raw$value, target$target_id,
    if (corrected) center$value else rep(NA_real_, length(at)), limits$se[lookup])
  panel$intervals <- .np_plot_data_intervals(lapply(limits$bands, function(x) x[lookup,,drop=FALSE]),
    target$target_id, req$alpha)
  defaults <- list(xlab = spec$variable, ylab = spec$curve.args$ylab, main = "")
  panel$display <- list(kind = "curve", columns = 1L, graphics_defaults = defaults,
    graphics = utils::modifyList(defaults, graphics[setdiff(names(graphics), "legend")]),
    legend = if ("legend" %in% names(graphics)) graphics$legend else TRUE,
    caption = .np_plot_saved_band_caption("asymptotic", req$band, NULL, "sub" %in% names(graphics)),
    overlay = if (spec$overlay) list(grid = data.frame(z = spec$overlay.x), value = spec$overlay.y),
    points_args = spec$overlay.args, rug = if (spec$rug) data.frame(z = spec$rug.x))
  req$bootstrap <- req$interval <- req$B <- NULL
  req$gradients <- spec$gradients
  req$argument_origin <- list(version=1L, supplied=req$supplied)
  if (!joint) req$gaussian_draws <- NULL else req["random_seed"] <- list(seed)
  owner <- list(center = req$center, errors = "asymptotic", tuning = s$path,
    construction = "Complete-case covariance for the fitted regularized IV curve",
    target = if (spec$gradients) "reported slope" else "level",
    sampling = "independent observations, fixed tuning and evaluation sites",
    pilot_coordinates = pilot, settings = limits$settings, sites = at,
    critical = limits$settings$critical)
  out <- .np_plot_data("npregiv", req, list(panel_1=panel), target, list(iv_asymptotic=owner))
  if (output != "data") plot(out)
  if (output == "plot") invisible(NULL) else out
}
