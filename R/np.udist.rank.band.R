# Equal-local-level limits for iid continuous observations. At an observed
# value both limits use its rank. Between observations use neighboring ranks.
.np_udist_rank_limits <- function(knots, at) {
  below <- findInterval(at, knots$x, left.open = TRUE)
  through <- findInterval(at, knots$x)
  list(lower = c(0, knots$lower)[through + 1L],
       upper = c(knots$upper, 1)[below + 1L])
}

.np_udist_rank_plot <- function(bws, dots, supplied) {
  if (bws$ndim != 1L || bws$ncon != 1L)
    stop("errors='rank' requires one continuous variable sampled independently", call. = FALSE)
  if (!is.null(dots$band) && !identical(dots$band, "simultaneous"))
    stop("the rank band covers the CDF simultaneously", call. = FALSE)
  if (!is.null(dots$center) && !identical(dots$center, "estimate"))
    stop("the rank band has no smoothing-bias correction or kernel center", call. = FALSE)
  unsupported <- intersect(names(dots), c("interval", "bootstrap", "B", "boot.control",
    "bias.control", "random.seed", "gaussian.draws"))
  if (length(unsupported))
    stop("the rank band does not use ", paste(unsupported, collapse = ", "), call. = FALSE)
  alpha <- if (is.null(dots$alpha)) .05 else dots$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("rank-band alpha must be a finite number between zero and 0.5", call. = FALSE)
  output <- if (is.null(dots$output)) "plot" else
    .np_plot_scalar_match(dots$output, c("plot", "plot-data", "data"), "output")
  rug <- if (is.null(dots$data.rug)) FALSE else .np_plot_match_flag(dots$data.rug, "data.rug")
  render <- dots$render.control
  if (!is.null(render) && !inherits(render, "np_render_control"))
    stop("render.control must be created by np_render_control()", call. = FALSE)
  if (identical(dots$renderer, "rgl"))
    stop("a scalar CDF rank band uses the base renderer", call. = FALSE)

  # The numerical crossing-probability dependency enters an Rcpp RNG scope.
  # Protect the caller on first namespace load, on success and on refusal.
  rng <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(rng), add = TRUE)
  if (!requireNamespace("qqconf", quietly = TRUE))
    stop("install the optional qqconf package to use errors='rank'", call. = FALSE)

  # Reuse the ordinary data-only route, including its reconstruction of the
  # actual training rows. Its observation payload is independent of rendering.
  args <- dots
  args[c("band", "alpha", "center", "render.control")] <- NULL
  args$errors <- "none"
  args$output <- "data"
  args$data.rug <- TRUE
  saved <- do.call(plot, .np_plot_literal_labels(c(list(x = bws), args)))
  p <- saved$panels[[1L]]
  obs <- sort(p$display$rug[[1L]])
  if (!length(obs) || any(!is.finite(obs)) || anyDuplicated(obs))
    stop("the iid continuous CDF rank band requires finite, untied observations", call. = FALSE)
  if (!rug) p$display$rug <- NULL
  bounds <- qqconf::get_bounds_two_sided(alpha, length(obs), method = "search")
  knots <- list(x = obs, lower = bounds$lower_bound, upper = bounds$upper_bound)
  achieved <- qqconf::get_level_from_bounds_two_sided(knots$lower, knots$upper)
  if (!is.finite(achieved) || abs(achieved - alpha) > 1e-7 * alpha)
    stop("the rank-band crossing probability could not be certified at the requested alpha", call. = FALSE)
  lim <- .np_udist_rank_limits(knots, p$grid[[1L]])
  p$intervals <- data.frame(row_id = p$values$row_id, target_id = p$values$target_id,
    band = "simultaneous", alpha = as.double(alpha), lower = lim$lower, upper = lim$upper,
    family_id = "family_1", status = "available", stringsAsFactors = FALSE)
  p$display$rank_knots <- knots
  if (!is.null(render)) {
    p$display$interval_style$style <- render$style
    p$display$interval_style$bar <- render$bar
    if (!is.null(render$bar_num)) p$display$interval_style$bar_num <- render$bar_num
  }
  label <- sprintf("%g%% simultaneous rank band for the population CDF", 100*(1-alpha))
  p$display$graphics_defaults$sub <- label
  p$display$graphics$sub <- if (is.null(dots$sub)) label else dots$sub
  limits <- range(p$values$estimate, lim$lower, lim$upper, finite = TRUE)
  p$display$graphics_defaults$ylim <- limits
  if (is.null(dots$ylim)) p$display$graphics$ylim <- limits
  saved$panels[[1L]] <- p
  saved$request[c("bootstrap", "B", "gaussian_draws", "random_seed")] <- NULL
  saved$request$errors <- "rank"
  saved$request$band <- "simultaneous"
  saved$request$alpha <- alpha
  saved$request$supplied <- .np_plot_data_supplied_names(supplied)
  saved$request$argument_origin <- list(version = 1L, supplied = saved$request$supplied)
  meta <- saved$inference[[1L]]
  meta$errors <- "rank"
  meta$center <- "order statistics"
  meta$construction <- "equal-local-level CDF rank band"
  meta$reference_law <- "joint iid uniform order statistics"
  meta$scope <- "population CDF over the real line"
  meta$alpha <- alpha
  meta$calibration_details <- list(sample_size = length(obs), local_level = bounds$local_level,
    crossing_probability = achieved)
  meta$components$simultaneous <- list(interval = "equal-local-level rank",
    calibration = "two-sided order-statistic crossing probability",
    endpoint_construction = "beta order-statistic limits extended by monotonicity",
    studentization = NULL)
  saved$inference[[1L]] <- meta
  saved$coverage_families$family_1 <- list(event = "the entire population CDF is covered",
    scope = meta$scope, members = data.frame(panel_id = names(saved$panels)[1L],
      row_id = p$values$row_id, target_id = p$values$target_id))
  .np_plot_data_validate(saved)
  if (output != "data")
    plot(saved, layout = if (is.null(dots$layout)) "auto" else dots$layout)
  if (output == "plot") return(invisible(NULL))
  saved
}
