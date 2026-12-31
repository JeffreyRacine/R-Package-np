# Invert the hull of probability-ordered acceptance regions at adjacent knots.
# Across a cell use the hull of the two endpoint acceptance sets. The mass of
# fixed contiguous counts has its minimum at an endpoint of the cell.
.np_cdf_binomial_limits <- function(success, size, alpha) {
  knots <- (0:2048) / 2048
  p <- knots[-c(1L, length(knots))]
  mode <- pmin(size, floor((size + 1) * p))
  cutoff <- stats::dbinom(success, size, p, log = TRUE) - log1p(-2e-13)
  pvalue <- rep(1, length(p))
  away <- stats::dbinom(mode, size, p, log = TRUE) > cutoff
  # Reflect upper observations. Locate the opposite-tail cutoff by bisection,
  # without allocating an array proportional to the number of possible counts.
  for (reflect in c(FALSE, TRUE)) {
    index <- which(away & (if (reflect) success > mode else success < mode))
    if (!length(index)) next
    prob <- if (reflect) 1 - p[index] else p[index]
    count <- if (reflect) size - success else success
    left <- if (reflect) size - mode[index] else mode[index]
    right <- rep(size + 1, length(index))
    while (any(right - left > 1)) {
      mid <- floor((left + right) / 2)
      in.tail <- stats::dbinom(mid, size, prob, log = TRUE) <= cutoff[index]
      right[in.tail] <- mid[in.tail]
      left[!in.tail] <- mid[!in.tail]
    }
    pvalue[index] <- stats::pbinom(count, size, prob) +
      stats::pbinom(right - 1, size, prob, lower.tail = FALSE)
  }
  endpoints <- function(alpha) {
    side <- c(as.integer(success > 0), ifelse(pvalue >= alpha - 1e-14, 0, sign(success - mode)),
              -as.integer(success < size))
    cells <- which(side[-1L] * side[-length(side)] <= 0)
    c(knots[min(cells)], knots[max(cells) + 1L])
  }
  if (length(alpha) == 1L) endpoints(alpha) else lapply(alpha, endpoints)
}

# For a fixed count and size the knot probabilities are identical
# across all requested bands. Keep only the resulting endpoint pairs.
.np_count_inverter <- function(rates) {
  if (!isTRUE(getOption("np.categorical.compress", TRUE)))
    return(.np_cdf_binomial_limits)
  rates <- unique(unname(rates))
  cache <- new.env(parent = emptyenv())
  function(success, size, alpha) {
    # Counts are nonnegative integers. Whole keys as environment
    # names would intern new symbols for the entire R session.
    # Only intern short blocks, with a distinct tag for a leaf.
    key <- sprintf("%.0f/%.0f", as.double(size), as.double(success))
    node <- cache
    while (nchar(key) > 3L) {
      block <- substr(key, 1L, 3L)
      child <- node[[block]]
      if (is.null(child)) {
        child <- new.env(parent = emptyenv(), size = 7L)
        node[[block]] <- child
      }
      node <- child
      key <- substring(key, 4L)
    }
    key <- paste0("=", key)
    z <- node[[key]]
    if (is.null(z)) {
      z <- .np_cdf_binomial_limits(success, size, rates)
      node[[key]] <- z
    }
    if (length(rates) == 1L) z else z[[match(alpha, rates)]]
  }
}

.np_cdf_exact_plot <- function(object, dots, project = FALSE) {
  dots <- .np_plot_unique_args(dots)
  graphics.names <- c("main", "sub", "xlab", "ylab", "xlim", "ylim", "col", "lty", "lwd", "pch", "cex", "type")
  allowed <- c("errors", "thresholds", "center", "alpha", "band", "gradients", "output", "layout", "legend", graphics.names)
  if (length(names(dots)) != length(dots) || any(!nzchar(names(dots))))
    stop("name all arguments to the ordered CDF band", call. = FALSE)
  .np_plot_stop_unused_args(setdiff(names(dots), allowed), allowed)
  threshold <- dots[["thresholds"]]
  if (!is.numeric(threshold) || !is.null(dim(threshold)) || !length(threshold) ||
      any(!is.finite(threshold)) || anyDuplicated(threshold))
    stop("supply distinct finite numeric thresholds chosen independently of the responses", call. = FALSE)
  if ("center" %in% names(dots) && !identical(dots$center, "bias-corrected"))
    stop("exact-binomial intervals use the within-group bias-corrected center", call. = FALSE)
  if ("gradients" %in% names(dots) && npValidateScalarLogical(dots$gradients, "gradients"))
    stop("exact-binomial intervals apply to CDF levels at fixed thresholds", call. = FALSE)
  band <- if (is.null(dots$band)) "pointwise" else
    .np_plot_scalar_match(dots$band, c("pointwise", "simultaneous", "bonferroni", "all"), "band")
  output <- if (is.null(dots$output)) "plot" else
    .np_plot_scalar_match(dots$output, c("plot", "plot-data", "data"), "output")
  alpha <- if (is.null(dots$alpha)) .05 else dots$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("alpha must lie in (0, 0.5)", call. = FALSE)
  bw <- object[["bws"]]
  if (!identical(bw[["regtype"]], "lc"))
    stop("ordered exact-binomial intervals require a local-constant fit", call. = FALSE)
  if (isTRUE(object[["trainiseval"]])) {
    x <- as.data.frame(object[["xeval"]])
    y <- as.data.frame(object[["yeval"]])
  } else {
    if (is.null(bw[[".np.native.training"]]) && is.null(bw[[".np.formula.training"]]))
      stop("the original training pairs must be retained in an external-evaluation fit", call. = FALSE)
    x <- as.data.frame(.np_eval_bws_call_arg(bw, "xdat"))
    y <- as.data.frame(.np_eval_bws_call_arg(bw, "ydat"))
    keep <- stats::complete.cases(x, y)
    x <- x[keep, , drop = FALSE]
    y <- y[keep, , drop = FALSE]
  }
  if (ncol(x) != 1L || !is.ordered(x[[1L]]) || ncol(y) != 1L || !is.numeric(y[[1L]]) ||
      nrow(x) != nrow(y) || nrow(x) != object[["ntrain"]] || anyNA(x) || any(!is.finite(y[[1L]])))
    stop("ordered CDF bands require paired training data with one ordered predictor and one numeric response", call. = FALSE)
  group <- x[[1L]]
  size <- tabulate(as.integer(group), nlevels(group))
  if (any(size == 0L)) stop("every declared ordered level needs observations", call. = FALSE)
  K <- length(size)
  J <- length(threshold)
  error <- c(pointwise = alpha, simultaneous = -expm1(log1p(-alpha / J) / K),
             bonferroni = alpha / (as.double(K) * J))
  if (band != "all") error <- error[band]
  grid <- x[match(levels(group), as.character(group)), , drop = FALSE]
  ex <- grid[rep(seq_len(K), J), , drop = FALSE]
  ey <- y[rep(1L, nrow(ex)), , drop = FALSE]
  ey[[1L]] <- rep(threshold, each = K)
  # A projected contrast only needs the two fitted marker values.
  # Leave the existing level evaluation and its execution owner unchanged.
  if (project) {
    fit.args <- .np_conditional_replay_proper(object, list(bws = bw, xdat = x, ydat = y,
      exdat = ex, eydat = ey, cdf = TRUE, se = FALSE))
    fitted.cdf <- do.call(.np_plot_conditional_eval, fit.args)[["condist"]]
  } else {
    fit.args <- .np_conditional_replay_proper(object, list(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey))
    fitted.cdf <- stats::fitted(do.call(npcdist, fit.args))
  }
  if (length(fitted.cdf) != nrow(ex) || any(!is.finite(fitted.cdf)))
    stop("the fitted CDF is unavailable on the ordered threshold grid", call. = FALSE)

  method <- "Probability-ordered binomial inversion"
  allocation <- c(pointwise = "single group and threshold",
    simultaneous = "product across independent groups, Bonferroni across fixed thresholds",
    bonferroni = "Bonferroni across all group and threshold pairs")
  components <- lapply(names(error), function(s)
    list(interval = "exact-binomial", calibration = allocation[[s]], endpoint_construction = method,
         studentization = NULL, coordinate_alpha = error[[s]]))
  names(components) <- names(error)
  request <- list(errors = "exact-binomial", interval = "exact-binomial", center = "bias-corrected",
    band = band, alpha = alpha, thresholds = threshold, gradients = FALSE,
    argument_origin = list(version = 1L, supplied = .np_plot_data_supplied_names(names(dots))))
  panels <- targets <- inference <- vector("list", J)
  style <- dots[intersect(names(dots), graphics.names)]
  labels <- as.character(threshold)
  if (anyDuplicated(labels)) labels <- sprintf("%.17g", threshold)
  invert <- .np_count_inverter(error)
  for (j in seq_along(threshold)) {
    success <- tabulate(as.integer(group[y[[1L]] <= threshold[j]]), K)
    bands <- lapply(error, function(a) t(vapply(seq_len(K), function(i)
      invert(success[i], size[i], a), numeric(2L))))
    id <- paste0("target_", j)
    owner <- paste0("inference_", j)
    label <- paste0("Pr(Y <= ", labels[j], ")")
    defaults <- list(xlab = names(x)[1L], ylab = label, main = label)
    display <- list(kind = "curve", coordinates = "eval_1", style = style, graphics_defaults = defaults,
      graphics = utils::modifyList(defaults, style), legend = if ("legend" %in% names(dots)) dots$legend else TRUE,
      caption = list(band = band, construction = method))
    targets[[j]] <- .np_plot_data_target(id, "conditional_cdf", label, variable = names(x)[1L], inference_id = owner)
    values <- .np_plot_data_values(fitted.cdf[(j - 1) * K + seq_len(K)], id, bias_corrected = success / size)
    panels[[j]] <- .np_plot_data_panel(grid, "X", values, .np_plot_data_intervals(bands, id, alpha, "family_1"), display)
    inference[[j]] <- list(errors = "exact-binomial", center = request$center, construction = method,
      reference_law = "independent binomial counts conditional on observed group sizes",
      correction = "empirical within-group CDF", correction_uncertainty = "Count inversion includes sampling variation in the within-group empirical CDF.",
      components = components, threshold = threshold[j], calibration_details = data.frame(group = levels(group), size, success))
  }
  names(inference) <- paste0("inference_", seq_len(J))
  names(panels) <- paste0("panel_", seq_len(J))
  family <- list(scope = "union of all supplied plot slices")
  saved <- .np_plot_data("npcdist", request, panels, do.call(rbind, targets), inference, list(family_1 = family))
  if (output != "data") plot(saved, layout = if (is.null(dots$layout)) "auto" else dots$layout)
  if (output == "plot") return(invisible(NULL))
  saved
}
