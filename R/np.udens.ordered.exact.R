# Independent draws from one fixed, finite outcome support. Counts for
# different outcomes share a denominator, so no product allocation applies.
.np_mass_exact_plot <- function(object, dots) {
  dots <- .np_plot_unique_args(dots)
  graphics.names <- c("main", "sub", "xlab", "ylab", "xlim", "ylim", "col",
                      "lty", "lwd", "pch", "cex", "type")
  allowed <- c("errors", "support", "center", "alpha", "band", "output",
               "layout", "legend", graphics.names)
  if (length(names(dots)) != length(dots) || any(!nzchar(names(dots))))
    stop("name all arguments to the ordered mass band", call. = FALSE)
  .np_plot_stop_unused_args(setdiff(names(dots), allowed), allowed)
  if ("center" %in% names(dots) && !identical(dots$center, "bias-corrected"))
    stop("exact-binomial intervals use the empirical mass as the bias-corrected center", call. = FALSE)
  band <- if (is.null(dots$band)) "pointwise" else
    .np_plot_scalar_match(dots$band, c("pointwise", "simultaneous", "bonferroni", "all"), "band")
  output <- if (is.null(dots$output)) "plot" else
    .np_plot_scalar_match(dots$output, c("plot", "plot-data", "data"), "output")
  alpha <- if (is.null(dots$alpha)) .05 else dots$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("alpha must lie in (0, 0.5)", call. = FALSE)

  if (!isTRUE(object[["trainiseval"]]))
    stop("exact-binomial mass intervals require a training fit without external evaluation data", call. = FALSE)
  x <- object[["eval"]]
  if (!is.data.frame(x) || ncol(x) != 1L || !is.ordered(x[[1L]]) || anyNA(x[[1L]]) ||
      !nrow(x) || !isTRUE(nrow(x) == object[["ntrain"]]))
    stop("exact-binomial mass intervals require one ordered factor on the training rows", call. = FALSE)
  y <- x[[1L]]
  support <- dots[["support"]]
  if (!is.character(support) || !is.null(dim(support)) || length(support) < 2L ||
      anyNA(support) || !identical(unname(support), levels(y)))
    stop("supply the prespecified support as a character vector matching all ordered factor levels in order, including unused levels", call. = FALSE)

  support <- levels(y)
  n <- nrow(x)
  k <- length(support)
  counts <- tabulate(as.integer(y), k)
  grid <- x[rep.int(1L, k), , drop = FALSE]
  grid[[1L]] <- ordered(support, levels = support)
  # The training fit already contains every observed marker. Evaluate only
  # absent categories, using the same kernel operator as ordinary plots.
  index <- match(seq_len(k), as.integer(y))
  curve <- object[["dens"]][index]
  empty <- which(is.na(index))
  if (length(empty)) {
    observed <- which(counts > 0L)
    donors <- grid[observed, , drop = FALSE]
    kb <- .np_make_kbandwidth_unconditional(object[["bws"]], x)
    # Compress repeated outcomes and bound each tile, also when most of
    # the prespecified categories are empty. Respect native pooling rules.
    for (first in seq.int(1L, length(empty), by = 32L)) {
      rows <- empty[seq.int(first, min(length(empty), first + 31L))]
      queries <- grid[rows, , drop = FALSE]
      weights <- .np_plot_density_matrix(kb, donors, queries, "normal")
      weights <- .np_plot_density_factor_weights(weights, kb, donors, queries, "normal")
      curve[rows] <- drop(weights %*% (counts[observed] / n))
    }
  }
  if (length(curve) != k || any(!is.finite(curve)))
    stop("fitted probabilities are unavailable on the declared support", call. = FALSE)

  distinct <- unique(counts)
  invert <- function(a) {
    tab <- t(vapply(distinct, lookup, numeric(2L), size = n, alpha = a))
    tab[match(counts, distinct), , drop = FALSE]
  }
  allocation <- c(pointwise = alpha, simultaneous = alpha / k, bonferroni = alpha / k)
  if (band != "all") allocation <- allocation[band]
  if (any(allocation == 0))
    stop("the per-category error probability is too small to represent", call. = FALSE)
  lookup <- if (length(allocation) == 1L) .np_cdf_binomial_limits else
    .np_count_inverter(allocation)
  if (band != "pointwise") joint <- invert(alpha / k)
  bands <- lapply(names(allocation), function(s) if (s == "pointwise") invert(alpha) else joint)
  names(bands) <- names(allocation)

  method <- "Probability-ordered binomial inversion"
  components <- lapply(names(allocation), function(s)
    list(interval = "exact-binomial", endpoint_construction = method, studentization = NULL,
         calibration = if (s == "pointwise") "single category" else "Bonferroni over all declared categories",
         coordinate_alpha = allocation[[s]]))
  names(components) <- names(allocation)
  request <- list(errors = "exact-binomial", interval = "exact-binomial", center = "bias-corrected",
    band = band, alpha = alpha, support = support, gradients = FALSE,
    argument_origin = list(version = 1L, supplied = .np_plot_data_supplied_names(names(dots))))
  meta <- list(errors = request$errors, center = request$center, construction = method,
    reference_law = "binomial category counts from independent observations",
    correction = "empirical probability mass on the prespecified support",
    correction_uncertainty = "Count inversion includes sampling variation in the empirical probability mass.",
    components = components,
    calibration_details = data.frame(category = support, size = n, success = counts))
  label <- "Probability mass"
  defaults <- list(xlab = names(x)[1L], ylab = label, main = label)
  style <- dots[intersect(names(dots), graphics.names)]
  display <- list(kind = "curve", coordinates = "eval_1", style = style, graphics_defaults = defaults,
    graphics = utils::modifyList(defaults, style), legend = if ("legend" %in% names(dots)) dots$legend else TRUE,
    caption = list(band = band, construction = method))
  target <- .np_plot_data_target("target_1", "density", label, variable = names(x)[1L], inference_id = "inference_1")
  values <- .np_plot_data_values(curve, "target_1", bias_corrected = counts / n)
  intervals <- .np_plot_data_intervals(bands, "target_1", alpha, "family_1")
  panel <- .np_plot_data_panel(grid, "X", values, intervals, display)
  saved <- .np_plot_data("npudens", request, list(panel_1 = panel), target,
    list(inference_1 = meta), list(family_1 = list(scope = "all declared outcome categories")))
  if (output != "data") plot(saved, layout = if (is.null(dots$layout)) "auto" else dots$layout)
  if (output == "plot") return(invisible(NULL))
  saved
}
