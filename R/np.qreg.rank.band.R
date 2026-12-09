# Invert two binomial tails in each group. Allocating alpha over the
# distinct displayed groups gives simultaneous coverage conditional on counts.
.np_qreg_median_rank_limits <- function(group, y, at, alpha) {
  labels <- unique(as.character(at))
  if (!is.ordered(group) || !is.ordered(at) || !length(labels) || anyNA(labels) ||
      length(group) != length(y) || anyNA(group) || any(!is.finite(y)))
    stop("ordered median ranks require paired, finite training responses and ordered groups", call. = FALSE)
  rows <- factor(as.character(group), levels = labels)
  samples <- split(y, rows, drop = FALSE)
  n <- lengths(samples)
  k <- as.integer(stats::qbinom(alpha / (2 * length(labels)), n, .5))
  lower <- rep.int(-Inf, length(k))
  upper <- rep.int(Inf, length(k))
  for (j in which(k > 0L)) {
    ranks <- c(k[j], n[j] + 1L - k[j])
    sample <- sort.int(samples[[j]], partial = unique(ranks))
    lower[j] <- sample[ranks[1L]]
    upper[j] <- sample[ranks[2L]]
  }
  data.frame(group = labels, count = unname(n), rank = k, lower = lower,
             upper = upper, stringsAsFactors = FALSE)
}

.np_qreg_rank_plot <- function(object, dots, supplied) {
  fitted <- inherits(object, "qregression")
  bws <- if (fitted) object$bws else object
  if (bws$xndim != 1L || bws$xnord != 1L || bws$yndim != 1L || bws$yncon != 1L)
    stop("conditional median ranks require one ordered predictor and a continuous response", call. = FALSE)
  tau <- dots[["tau", exact = TRUE]]
  if (is.null(tau)) tau <- if (fitted) object$tau else .5
  if (!is.numeric(tau) || length(tau) != 1L || !isTRUE(tau == .5) ||
      (!is.null(dots$quantreg) && !isTRUE(dots$quantreg)) ||
      (!is.null(dots$gradients) && .np_plot_match_flag(dots$gradients, "gradients")))
    stop("conditional median ranks are available only for median levels (tau=0.5)", call. = FALSE)
  if (!is.null(dots$band) && !identical(dots$band, "simultaneous"))
    stop("conditional median ranks cover the displayed groups simultaneously", call. = FALSE)
  if (!is.null(dots$center) && !identical(dots$center, "estimate"))
    stop("conditional median ranks use observed responses and have no smoothing-bias correction", call. = FALSE)
  unused <- intersect(names(dots), c("interval", "bootstrap", "B", "boot.control",
    "bias.control", "random.seed", "gaussian.draws"))
  if (length(unused))
    stop("the median rank band does not use ", paste(unused, collapse = ", "), call. = FALSE)
  alpha <- if (is.null(dots$alpha)) .05 else dots$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("rank-band alpha must be a finite number between zero and 0.5", call. = FALSE)
  if (identical(dots$renderer, "rgl") ||
      (!is.null(dots$factor.boxplot) && .np_plot_match_flag(dots$factor.boxplot, "factor.boxplot")))
    stop("conditional median ranks use a base plot of limits at the ordered levels", call. = FALSE)
  output <- if (is.null(dots$output)) "plot" else
    .np_plot_scalar_match(dots$output, c("plot", "plot-data", "data"), "output")
  overlay <- if (is.null(dots$data.overlay)) fitted else .np_plot_match_flag(dots$data.overlay, "data.overlay")
  rng <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(rng), add = TRUE)

  # The ordinary plot owns the fitted curve, the displayed grid and the
  # matched training rows (including formula subsetting and NA handling).
  args <- dots
  render <- dots[["render.control", exact = TRUE]]
  if (!is.null(render) && !inherits(render, "np_render_control"))
    stop("render.control must be created by np_render_control()", call. = FALSE)
  args[c("alpha", "band", "center", "render.control")] <- NULL
  args$errors <- "none"
  args$output <- "data"
  args$data.overlay <- TRUE
  saved <- do.call(plot, .np_plot_literal_labels(c(list(x = object), args)))
  if (!identical(saved$family, "npqreg") || length(saved$panels) != 1L || nrow(saved$targets) != 1L ||
      !identical(saved$targets$quantity, "quantile") || !isTRUE(saved$targets$tau == .5))
    stop("conditional median ranks require one ordered panel and one median target", call. = FALSE)
  p <- saved$panels[[1L]]
  obs <- p$display$overlay
  at <- p$grid[[1L]]
  ranks <- .np_qreg_median_rank_limits(obs$grid[[1L]], obs$value, at, alpha)
  tab <- ranks[match(as.character(at), ranks$group), , drop = FALSE]
  if (!overlay) p$display$overlay <- NULL
  if (!is.null(render)) {
    p$display$interval_style$style <- render$style
    p$display$interval_style$bar <- render$bar
    if (!is.null(render$bar_num)) p$display$interval_style$bar_num <- render$bar_num
  }
  p$intervals <- .np_plot_data_intervals(list(simultaneous = cbind(tab$lower, tab$upper)),
    saved$targets$target_id, alpha, family_id = "family_1",
    status = ifelse(tab$rank > 0L, "available", "unbounded"))
  label <- sprintf("%g%% simultaneous order-statistic limits for group medians", 100 * (1-alpha))
  unbounded <- sum(ranks$rank == 0L)
  if (unbounded)
    label <- sprintf("%g%% simultaneous median rank limits (%d of %d unbounded)",
                     100 * (1-alpha), unbounded, nrow(ranks))
  p$display$graphics_defaults$sub <- label
  p$display$graphics$sub <- if (is.null(dots$sub)) label else dots$sub
  limits <- .np_plot_data_limits(c(p$values$estimate, tab$lower, tab$upper, if (overlay) obs$value))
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
  meta$center <- "within-group order statistics"
  meta$construction <- "binomial sign-test inversion for group medians"
  meta$reference_law <- "binomial sign counts conditional on group sample sizes"
  meta$scope <- "population medians at the displayed ordered levels"
  meta$alpha <- alpha
  meta$calibration_details <- list(groups = ranks, per_group_alpha = alpha/nrow(ranks))
  meta$components$simultaneous <- list(interval = "order statistics",
    calibration = "two-sided binomial tails with Bonferroni across displayed groups",
    endpoint_construction = "within-group response order statistics", studentization = NULL)
  saved$inference[[1L]] <- meta
  saved$coverage_families$family_1 <- list(event = "all displayed population medians are covered",
    scope = meta$scope, members = data.frame(panel_id = names(saved$panels)[1L],
      row_id = p$values$row_id, target_id = p$values$target_id))
  .np_plot_data_validate(saved)
  if (output != "data") plot(saved, layout = if (is.null(dots$layout)) "auto" else dots$layout)
  if (output == "plot") return(invisible(NULL))
  saved
}
