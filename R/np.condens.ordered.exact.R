# Conditional on group sizes, disjoint groups have independent multinomial
# rows. Within a row, use a union bound or the binary complement identity.
.np_conditional_mass_limits <- function(counts, size, alpha, invert = .np_cdf_binomial_limits) {
  k <- ncol(counts)
  index <- if (k == 2L) 1L else seq_len(k)
  limits <- lapply(index, function(j)
    t(vapply(seq_along(size), function(i)
      invert(counts[i, j], size[i], alpha), numeric(2L))))
  if (k == 2L) limits[[2L]] <- 1 - limits[[1L]][, 2:1, drop = FALSE]
  limits
}

.np_conditional_mass_plot <- function(object, dots) {
  dots <- .np_plot_unique_args(dots)
  graphics.names <- c("main", "sub", "xlab", "ylab", "xlim", "ylim", "col",
                      "lty", "lwd", "pch", "cex", "type")
  allowed <- c("errors", "support", "center", "alpha", "band", "gradients",
               "output", "layout", "legend", graphics.names)
  if (length(names(dots)) != length(dots) || any(!nzchar(names(dots))))
    stop("name all arguments to the conditional mass band", call. = FALSE)
  .np_plot_stop_unused_args(setdiff(names(dots), allowed), allowed)
  if ("center" %in% names(dots) && !identical(dots$center, "bias-corrected"))
    stop("exact-binomial intervals use the within-group proportion as the bias-corrected center", call. = FALSE)
  if ("gradients" %in% names(dots) && npValidateScalarLogical(dots$gradients, "gradients"))
    stop("exact-binomial intervals cover conditional mass levels only", call. = FALSE)
  band <- if (is.null(dots$band)) "pointwise" else
    .np_plot_scalar_match(dots$band, c("pointwise", "simultaneous", "bonferroni", "all"), "band")
  output <- if (is.null(dots$output)) "plot" else
    .np_plot_scalar_match(dots$output, c("plot", "plot-data", "data"), "output")
  alpha <- if (is.null(dots$alpha)) .05 else dots$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("alpha must lie in (0, 0.5)", call. = FALSE)

  bw <- object[["bws"]]
  if (!isTRUE(object[["trainiseval"]]) || !identical(bw[["regtype"]], "lc"))
    stop("exact-binomial conditional masses require a local-constant training fit", call. = FALSE)
  x <- as.data.frame(object[["xeval"]])
  y <- as.data.frame(object[["yeval"]])
  if (ncol(x) != 1L || ncol(y) != 1L || !is.ordered(x[[1L]]) || !is.ordered(y[[1L]]) ||
      !isTRUE(nrow(x) == object[["ntrain"]]) || nrow(y) != nrow(x) || anyNA(x) || anyNA(y))
    stop("conditional masses require one ordered predictor and one ordered response on paired training rows", call. = FALSE)
  support <- dots[["support"]]
  if (!is.character(support) || !is.null(dim(support)) || length(support) < 2L ||
      anyNA(support) || !identical(unname(support), levels(y[[1L]])))
    stop("supply the prespecified support as all ordered response labels in order, including unused levels", call. = FALSE)
  support <- levels(y[[1L]])
  groups <- levels(x[[1L]])
  g <- length(groups)
  k <- length(support)
  group <- as.integer(x[[1L]])
  size <- tabulate(group, g)
  if (g < 2L || any(size == 0L))
    stop("every declared predictor group needs observations and at least two groups are required", call. = FALSE)
  if (as.double(g) * k > .Machine$integer.max)
    stop("the requested group by response table is too large", call. = FALSE)
  cell <- group + g * (as.integer(y[[1L]]) - 1L)
  counts <- matrix(tabulate(cell, g * k), g, k)
  grid <- x[match(seq_len(g), group), , drop = FALSE]

  # Retain the fitted markers. Only missing cells need kernel evaluation,
  # in bounded batches from the retained data, with no new bandwidth search.
  rows <- match(seq_len(g * k), cell)
  curve <- object[["condens"]][rows]
  empty <- which(is.na(rows))
  if (length(empty)) {
    for (first in seq.int(1L, length(empty), by = 32L)) {
      idx <- empty[seq.int(first, min(length(empty), first + 31L))]
      ex <- grid[(idx - 1L) %% g + 1L, , drop = FALSE]
      ey <- y[rep.int(1L, length(idx)), , drop = FALSE]
      ey[[1L]] <- ordered(support[(idx - 1L) %/% g + 1L], levels = support)
      args <- .np_conditional_replay_proper(object, list(
        bws = bw, xdat = x, ydat = y, exdat = ex, eydat = ey, se = FALSE))
      curve[idx] <- do.call(.np_plot_conditional_eval, args)[["condens"]]
    }
  }
  if (length(curve) != g * k || any(!is.finite(curve)))
    stop("fitted masses are unavailable on the declared support", call. = FALSE)

  jnt <- if (k == 2L) 1L else k
  error <- c(pointwise = alpha, simultaneous = -expm1(log1p(-alpha) / g) / jnt,
             bonferroni = alpha / (g * jnt))
  if (band != "all") error <- error[band]
  if (any(error == 0))
    stop("the per-cell error probability is too small to represent", call. = FALSE)
  invert <- .np_count_inverter(error)
  limits <- lapply(error, function(a) .np_conditional_mass_limits(counts, size, a, invert))
  method <- "Probability-ordered binomial inversion"
  within <- if (k == 2L) "binary complements" else "Bonferroni over response labels"
  allocation <- c(pointwise = "single group and response label",
    simultaneous = paste("product across independent groups,", within),
    bonferroni = paste("Bonferroni across groups,", within))
  components <- lapply(names(error), function(s)
    list(interval = "exact-binomial", calibration = allocation[[s]], endpoint_construction = method,
         studentization = NULL, coordinate_alpha = error[[s]]))
  names(components) <- names(error)
  request <- list(errors = "exact-binomial", interval = "exact-binomial", center = "bias-corrected",
    band = band, alpha = alpha, support = support, gradients = FALSE,
    argument_origin = list(version = 1L, supplied = .np_plot_data_supplied_names(names(dots))))
  panels <- targets <- inference <- vector("list", k)
  style <- dots[intersect(names(dots), graphics.names)]
  for (j in seq_len(k)) {
    id <- paste0("target_", j)
    owner <- paste0("inference_", j)
    label <- paste0("Pr(", names(y)[1L], " = ", support[j], " | ", names(x)[1L], ")")
    defaults <- list(xlab = names(x)[1L], ylab = "Conditional probability", main = label)
    display <- list(kind = "curve", coordinates = "eval_1", style = style, graphics_defaults = defaults,
      graphics = utils::modifyList(defaults, style), legend = if ("legend" %in% names(dots)) dots$legend else TRUE,
      caption = list(band = band, construction = method))
    targets[[j]] <- .np_plot_data_target(id, "conditional_density", label, variable = names(x)[1L], inference_id = owner)
    values <- .np_plot_data_values(curve[(j - 1L) * g + seq_len(g)], id, bias_corrected = counts[, j] / size)
    bands <- lapply(limits, function(a) a[[j]])
    panels[[j]] <- .np_plot_data_panel(grid, "X", values, .np_plot_data_intervals(bands, id, alpha, "family_1"), display)
    inference[[j]] <- list(errors = request$errors, center = request$center, construction = method,
      reference_law = "independent multinomial groups conditional on observed group sizes",
      correction = "empirical within-group mass",
      correction_uncertainty = "Count inversion includes sampling variation in the within-group proportion.",
      components = components, category = support[j],
      calibration_details = data.frame(group = groups, size = size, success = counts[, j]))
  }
  names(inference) <- paste0("inference_", seq_len(k))
  names(panels) <- paste0("panel_", seq_len(k))
  saved <- .np_plot_data("npcdens", request, panels, do.call(rbind, targets), inference,
    list(family_1 = list(scope = "union of all supplied plot slices")))
  if (output != "data") plot(saved, layout = if (is.null(dots$layout)) "auto" else dots$layout)
  if (output == "plot") return(invisible(NULL))
  saved
}
