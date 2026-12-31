# One prespecified ordered outcome. A cumulative count is binomial even
# though the vector of counts is dependent. Only the predictor groups are
# independent conditional on their sizes. The last ordinate equals one.
.np_ordered_cdf_counts <- function(object, support, conditional) {
  if (!isTRUE(object[["trainiseval"]]))
    stop("ordered CDF limits require the original training fit", call. = FALSE)
  y <- as.data.frame(object[[if (conditional) "yeval" else "eval"]])
  if (ncol(y) != 1L || !is.ordered(y[[1L]]) || anyNA(y) ||
      !isTRUE(nrow(y) == object[["ntrain"]]) || !nrow(y))
    stop("ordered CDF limits require one ordered response on the training rows", call. = FALSE)
  if (!is.character(support) || !is.null(dim(support)) || length(support) < 2L ||
      anyNA(support) || !identical(levels(y[[1L]]), unname(support)))
    stop("supply the complete prespecified support in factor order, including unused response levels",
         call. = FALSE)
  support <- levels(y[[1L]])
  k <- length(support)
  if (conditional) {
    x <- as.data.frame(object[["xeval"]])
    if (nrow(x) != nrow(y) || ncol(x) != 1L || !is.ordered(x[[1L]]) || anyNA(x) ||
        !identical(object[["bws"]][["regtype"]], "lc") || nlevels(x[[1L]]) < 2L)
      stop("ordered conditional CDF limits require an LC fit with one ordered predictor", call. = FALSE)
    group <- as.integer(x[[1L]])
    g <- nlevels(x[[1L]])
    grid <- x[match(seq_len(g), group), , drop = FALSE]
  } else {
    g <- 1L
    group <- rep.int(1L, nrow(y))
    grid <- y[rep.int(1L, k), , drop = FALSE]
    grid[[1L]] <- ordered(support, levels = support)
  }
  rownames(grid) <- NULL
  size <- tabulate(group, g)
  if (any(size == 0L))
    stop("every declared predictor group needs observations", call. = FALSE)
  if (as.double(g) * k > .Machine$integer.max)
    stop("too many cells in the requested CDF table", call. = FALSE)
  cell <- group + g * (as.integer(y[[1L]]) - 1L)
  counts <- matrix(tabulate(cell, g * k), g, k)
  for (j in 2:k) counts[, j] <- counts[, j - 1L] + counts[, j]

  # Look up observed markers directly. Evaluate only missing combinations,
  # in bounded batches, retaining the fitted bandwidth and normalization.
  at <- match(seq_len(g * k), cell)
  curve <- object[[if (conditional) "condist" else "dist"]]
  if (length(curve) != nrow(y)) stop("missing fitted CDF values", call. = FALSE)
  curve <- curve[at]
  empty <- which(is.na(at))
  if (length(empty)) {
    for (first in seq.int(1L, length(empty), by = 32L)) {
      ix <- empty[seq.int(first, min(first + 31L, length(empty)))]
      ey <- y[rep.int(1L, length(ix)), , drop = FALSE]
      ey[[1L]] <- ordered(support[(ix - 1L) %/% g + 1L], levels = support)
      if (conditional) {
        args <- .np_conditional_replay_proper(object, list(bws = object[["bws"]], xdat = x, ydat = y,
          exdat = grid[(ix - 1L) %% g + 1L, , drop = FALSE], eydat = ey, cdf = TRUE, se = FALSE))
        curve[ix] <- do.call(.np_plot_conditional_eval, args)[["condist"]]
      } else {
        curve[ix] <- .np_plot_unconditional_eval(y, ey, object[["bws"]], cdf = TRUE)[["dist"]]
      }
    }
  }
  if (any(!is.finite(curve))) stop("incomplete CDF marker grid", call. = FALSE)
  list(size = size, counts = counts, curve = curve, grid = grid, response = names(y)[1L])
}

.np_ordered_cdf_limits <- function(counts, size, alpha, joint, invert = .np_cdf_binomial_limits) {
  k <- ncol(counts)
  ans <- matrix(1, nrow(counts) * k, 2L)
  for (i in seq_along(size)) {
    total <- counts[i, -k]
    distinct <- unique(total)
    tab <- t(vapply(distinct, invert, numeric(2L),
                    size = size[i], alpha = alpha))
    z <- tab[match(total, distinct), , drop = FALSE]
    # Monotone closure preserves precisely the same joint coverage event.
    # Never borrow this information for individual pointwise limits.
    if (joint) {
      z[, 1L] <- cummax(z[, 1L])
      z[, 2L] <- rev(cummin(rev(z[, 2L])))
    }
    ans[i + (seq_len(k - 1L) - 1L) * length(size), ] <- z
  }
  ans
}

.np_ordered_cdf_plot <- function(object, dots, conditional) {
  dots <- .np_plot_unique_args(dots)
  graphics.names <- c("main", "sub", "xlab", "ylab", "xlim", "ylim", "col",
                      "lty", "lwd", "pch", "cex", "type")
  allowed <- c("errors", "support", "center", "alpha", "band", "output", "gradients",
               "layout", "legend", graphics.names)
  if (length(names(dots)) != length(dots) || any(!nzchar(names(dots))))
    stop("name all arguments to the ordered CDF band", call. = FALSE)
  .np_plot_stop_unused_args(setdiff(names(dots), allowed), allowed)
  if ("center" %in% names(dots) && !identical(dots$center, "bias-corrected"))
    stop("ordered CDF intervals use the empirical CDF as the bias-corrected center", call. = FALSE)
  if ("gradients" %in% names(dots) && npValidateScalarLogical(dots$gradients, "gradients"))
    stop("ordered CDF limits are for levels", call. = FALSE)
  band <- if (is.null(dots$band)) "pointwise" else
    .np_plot_scalar_match(dots$band, c("pointwise", "simultaneous", "bonferroni", "all"), "band")
  output <- if (is.null(dots$output)) "plot" else
    .np_plot_scalar_match(dots$output, c("plot", "plot-data", "data"), "output")
  alpha <- if (is.null(dots[["alpha"]])) .05 else unname(dots[["alpha"]])
  if (!is.numeric(alpha) || !is.null(dim(alpha)) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("alpha must lie in (0, 0.5)", call. = FALSE)
  z <- .np_ordered_cdf_counts(object, dots[["support"]], conditional)
  support <- unname(dots[["support"]])
  k <- length(support)
  g <- length(z$size)
  rates <- c(pointwise = alpha, simultaneous = -expm1(log1p(-alpha) / g) / (k - 1L),
             bonferroni = alpha / (g * (k - 1L)))
  if (band != "all") rates <- rates[band]
  if (any(rates <= 0)) stop("per-cell error probability is too small", call. = FALSE)
  method <- "Probability-ordered binomial inversion"
  allocation <- c(pointwise = "one cumulative probability",
    simultaneous = if (conditional) "product over groups, Bonferroni over nonterminal thresholds" else
      "Bonferroni over nonterminal thresholds",
    bonferroni = "Bonferroni over all nonterminal cells")
  limits <- components <- vector("list", length(rates))
  names(limits) <- names(components) <- names(rates)
  invert <- if (length(rates) == 1L && !anyDuplicated(z$size))
    .np_cdf_binomial_limits else .np_count_inverter(rates)
  for (s in names(rates)) {
    limits[[s]] <- if (s == "bonferroni" && g == 1L && band == "all") limits[["simultaneous"]] else
      .np_ordered_cdf_limits(z$counts, z$size, rates[[s]], s != "pointwise", invert)
    components[[s]] <- list(interval = "exact-binomial", calibration = allocation[[s]],
      endpoint_construction = method, studentization = NULL, coordinate_alpha = rates[[s]], terminal_alpha = 0)
  }
  request <- list(errors = "exact-binomial", interval = "exact-binomial", center = "bias-corrected",
    band = band, alpha = alpha, support = support, gradients = FALSE,
    argument_origin = list(version = 1L, supplied = .np_plot_data_supplied_names(names(dots))))
  n <- if (conditional) k else 1L
  panels <- targets <- inference <- vector("list", n)
  style <- dots[intersect(names(dots), graphics.names)]
  for (j in seq_len(n)) {
    ix <- if (conditional) (j - 1L) * g + seq_len(g) else seq_len(k)
    id <- paste0("target_", j)
    owner <- paste0("inference_", j)
    label <- if (conditional) paste0("Pr(", z$response, " <= ", support[j], " | ", names(z$grid)[1L], ")") else
      "Cumulative probability"
    defaults <- list(xlab = names(z$grid)[1L], ylab = "Cumulative probability", main = label)
    display <- list(kind = "curve", coordinates = "eval_1", style = style, graphics_defaults = defaults,
      graphics = utils::modifyList(defaults, style), legend = if ("legend" %in% names(dots)) dots$legend else TRUE,
      caption = list(band = band, construction = method))
    targets[[j]] <- .np_plot_data_target(id, if (conditional) "conditional_cdf" else "cdf", label,
      variable = names(z$grid)[1L], inference_id = owner)
    values <- .np_plot_data_values(z$curve[ix], id, bias_corrected = z$counts[ix] / z$size)
    bands <- lapply(limits, function(v) v[ix, , drop = FALSE])
    panels[[j]] <- .np_plot_data_panel(z$grid, "X", values, .np_plot_data_intervals(bands, id, alpha, "family_1"), display)
    inference[[j]] <- list(errors = request$errors, center = request$center, construction = method,
      reference_law = if (conditional) "independent groups conditional on group sizes" else "independent observations",
      conditioning = if (conditional) "Fixed support, group order and sizes. Limits can be conservative." else
        "Fixed ordered support and sample size. Limits can be conservative.",
      correction = "empirical CDF on the prespecified ordered support",
      correction_uncertainty = "Count inversion includes sampling variation in the empirical CDF.",
      components = components, threshold = if (conditional) support[j] else support,
      calibration_details = data.frame(coordinate = z$grid[[1L]], size = z$size,
        success = z$counts[ix], known = if (conditional) j == k else seq_len(k) == k))
  }
  names(inference) <- paste0("inference_", seq_len(n))
  names(panels) <- paste0("panel_", seq_len(n))
  saved <- .np_plot_data(if (conditional) "npcdist" else "npudist", request, panels,
    do.call(rbind, targets), inference, list(family_1 = list(scope = "union of all supplied plot slices")))
  if (output != "data") plot(saved, layout = if (is.null(dots$layout)) "auto" else dots$layout)
  if (output == "plot") return(invisible(NULL))
  saved
}
