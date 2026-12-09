# Uniform order statistics are the arrival times of a rate-n Poisson process
# conditional on N(1)=n. The two halves of the equal-local-level rectangle
# are reflections. Evolve the allowed counts up to 1/2, then join the halves.
.np_udist_rank_crossing <- function(lower, alpha) {
  n <- length(lower)
  upper <- 1 - rev(lower)
  left <- lower[lower <= .5]
  right <- upper[upper <= .5]
  time <- c(left, right, .5)
  change <- c(rep.int(1L, length(left)), rep.int(-1L, length(right)), 0L)
  sequence <- order(time, -change)
  increments <- n * diff(c(0, time[sequence]))
  change <- change[sequence]

  normalizer <- stats::dpois(n, n)
  # A union bound controls the error from truncating Poisson increments,
  # including the final conditioning. This is below the calibration tolerance.
  log.tail <- log(.Machine$double.eps) + log(alpha) + log(normalizer) - log(length(increments))
  last <- stats::qpois(log.tail, max(increments), lower.tail = FALSE, log.p = TRUE)
  if (!is.finite(last)) stop("rank-band crossing probability is numerically unresolved", call. = FALSE)
  last <- min(n, last)
  jumps <- 0:last
  padding <- numeric(last)
  width <- 1L + max(cumsum(change))
  offsets <- as.vector(outer(last:0, seq_len(width), "+"))
  mass <- 1
  for (first in seq.int(1L, length(change), by = 256L)) {
    block <- seq.int(first, min(first + 255L, length(change)))
    kernel <- matrix(stats::dpois(rep(jumps, times = length(block)),
                                  rep(increments[block], each = length(jumps))),
                     nrow = length(jumps))
    for (j in seq_along(block)) {
      m <- length(mass)
      # Columns contain the predecessor counts for each admissible arrival
      # count. Convolve only within the active band, with zero mass to its left.
      if (m == 1L) {
        mass <- mass * kernel[1L, j]
      } else {
        positions <- offsets[seq_len(length(jumps) * m)]
        predecessors <- matrix(c(padding, mass)[positions], nrow = length(jumps))
        mass <- drop(crossprod(kernel[, j], predecessors))
      }
      event <- change[block[j]]
      if (event == 1L) mass <- c(mass, 0)
      if (event == -1L) mass <- mass[-1L]
    }
  }
  min.count <- length(right)
  opposite <- n - 2 * min.count + 2 - seq_along(mass)
  keep <- opposite >= 1 & opposite <= length(mass)
  1 - sum(mass[keep] * mass[opposite[keep]]) / normalizer
}

.np_udist_rank_bounds <- function(n, alpha) {
  # This solver computes crossing as one minus the interior probability.
  if (n > 1L && 1 - alpha == 1)
    stop("the requested rank-band confidence level rounds to one in double precision", call. = FALSE)
  ranks <- seq_len(n)
  knots <- function(eta) stats::qbeta(eta/2, ranks, rev(ranks))
  if (n == 1L) {
    local <- achieved <- alpha
  } else {
    residual <- function(eta) .np_udist_rank_crossing(knots(eta), alpha) - alpha
    # Zero local tail mass has zero crossing probability. A single rank
    # alone crosses with probability alpha at the other bracket endpoint.
    upper <- residual(alpha)
    if (!is.finite(upper) || upper < 0)
      stop("the rank-band crossing probability is numerically unresolved at the requested alpha", call. = FALSE)
    root <- stats::uniroot(residual, c(0, alpha), f.lower = -alpha, f.upper = upper, tol = 1e-12 * alpha)
    local <- root$root
    achieved <- alpha + root$f.root
    if (!is.finite(achieved) || abs(achieved - alpha) > 1e-7 * alpha)
      stop("the rank-band crossing probability could not be certified at the requested alpha", call. = FALSE)
  }
  lower <- knots(local)
  list(lower = lower, upper = 1 - rev(lower), local_level = local, crossing = achieved)
}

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

  # The nested plot and its refusal paths share the public RNG guard.
  rng <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(rng), add = TRUE)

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
  bounds <- .np_udist_rank_bounds(length(obs), alpha)
  knots <- list(x = obs, lower = bounds$lower, upper = bounds$upper)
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
    crossing_probability = bounds$crossing)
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
