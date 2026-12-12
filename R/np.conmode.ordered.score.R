# Conditional on group sizes, counts for one prespecified response label in
# distinct predictor groups are independent binomials. Adjacent differences
# share a group, so their family uses Bonferroni allocation.
.np_class_score_limits <- function(success, size, alpha, scope, contrast) {
  p <- success / size
  k <- length(p) - as.integer(contrast)
  tail <- switch(scope, pointwise = alpha / 2, bonferroni = alpha / (2 * k),
    simultaneous = if (contrast) alpha / (2 * k) else -expm1(log1p(-alpha) / k) / 2)
  z <- stats::qnorm(tail, lower.tail = FALSE)
  h <- z^2 / size
  mid <- (p + h / 2) / (1 + h)
  radius <- z * sqrt((p * (1 - p) + h / 4) / size) / (1 + h)
  lo <- pmax(0, mid - radius)
  hi <- pmin(1, mid + radius)
  lo[success == 0] <- 0
  hi[success == size] <- 1
  if (!contrast) return(cbind(lo, hi))
  down <- p - lo
  up <- hi - p
  i <- seq_len(k)
  cbind(diff(p) - sqrt(down[i + 1L]^2 + up[i]^2),
        diff(p) + sqrt(up[i + 1L]^2 + down[i]^2))
}

.np_class_score_plot <- function(object, level, gradients, dots, output, layout, legend, supplied) {
  graphics.names <- c("main", "sub", "xlab", "ylab", "xlim", "ylim", "col", "lty", "lwd", "pch", "cex", "type")
  allowed <- c("errors", "band", "alpha", "center", "view", graphics.names)
  unused <- setdiff(names(dots), allowed)
  if (length(unused))
    stop("ordered class score intervals do not use ", paste(unused, collapse = ", "), call. = FALSE)
  if (!is.null(dots$view) && !identical(dots$view, "fixed"))
    stop("ordered class score intervals use the full ordered grid (view='fixed')", call. = FALSE)
  if (!is.null(dots$center) && !identical(dots$center, "bias-corrected"))
    stop("ordered class score intervals use the saturated bias-corrected center", call. = FALSE)
  gradients <- npValidateScalarLogical(gradients, "gradients")
  alpha <- if (is.null(dots$alpha)) .05 else dots$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("score interval alpha must lie in (0, 0.5)", call. = FALSE)
  band <- if (is.null(dots$band)) "pointwise" else
    .np_plot_scalar_match(dots$band, c("pointwise", "simultaneous", "bonferroni", "all"), "band")
  if (!identical(object[["regtype"]], "lc"))
    stop("ordered class score intervals require a local-constant fit", call. = FALSE)
  train <- .np_plot_conmode_training_data(object)
  x <- train$xtrain
  y <- train$ytrain
  if (ncol(x) != 1L || !is.ordered(x[[1L]]) || ncol(y) != 1L || !is.factor(y[[1L]]) ||
      nrow(x) != nrow(y) || anyNA(x) || anyNA(y))
    stop("ordered class scores require paired training data with one ordered predictor and a categorical response", call. = FALSE)
  y <- y[[1L]]
  if (!is.character(level) || length(level) != 1L || is.na(level) || !level %in% levels(y))
    stop("specify one response label by name using level", call. = FALSE)
  g <- x[[1L]]
  groups <- levels(g)
  size <- tabulate(as.integer(g), length(groups))
  if (length(size) < 2L || any(size == 0L))
    stop("ordered class scores require observations in every declared predictor group", call. = FALSE)
  success <- tabulate(as.integer(g[y == level]), length(size))
  prob <- success / size

  # Keep the original fitted curve. External-evaluation objects can omit some
  # groups. Evaluate only those missing ordinates with the retained bandwidth.
  stored <- object[["probabilities"]]
  at <- as.data.frame(object[["xeval"]])[[1L]]
  if (!is.matrix(stored) || nrow(stored) != length(at) || !level %in% colnames(stored) ||
      any(!is.finite(stored)) || any(stored < 0 | stored > 1) || any(abs(rowSums(stored) - 1) > 1e-10))
    stop("ordered class scores require retained normalized probabilities (fit with probabilities=TRUE)", call. = FALSE)
  grid <- x[match(groups, as.character(g)), , drop = FALSE]
  pos <- match(groups, as.character(at))
  curve <- stored[pos, level]
  missing <- is.na(pos)
  if (any(missing)) {
    extra <- .np_plot_conmode_probability_matrix(object, x, train$ytrain,
      grid[missing, , drop = FALSE], levels(y))$probabilities
    if (any(!is.finite(extra)) || any(extra < 0 | extra > 1) || any(abs(rowSums(extra) - 1) > 1e-10))
      stop("the fitted probabilities are unavailable on the full ordered grid", call. = FALSE)
    curve[missing] <- extra[, level]
  }
  method <- if (gradients) "Newcombe score difference" else "Wilson score"
  if (gradients) {
    grid <- grid[-1L, , drop = FALSE]
    curve <- diff(curve)
    prob <- diff(prob)
  }
  variable <- names(x)[1L]
  label <- sprintf("Pr(Y = %s)", level)
  axis <- if (gradients) paste("Adjacent change in", label) else label
  style <- dots[intersect(names(dots), graphics.names)]
  defaults <- list(xlab = variable, ylab = axis, main = axis)
  display <- list(kind = "curve", coordinates = "eval_1", style = style,
    graphics_defaults = defaults, graphics = utils::modifyList(defaults, style),
    legend = legend, caption = list(band = band, construction = method))
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  scopes <- stats::setNames(scopes, scopes)
  bands <- lapply(scopes, function(s) .np_class_score_limits(success, size, alpha, s, gradients))
  components <- lapply(scopes, function(s) {
    allocation <- if (s == "pointwise") "marginal score inversion" else
      if (!gradients && s == "simultaneous") "product allocation over independent groups" else
        "Bonferroni allocation over the named-class family"
    list(interval = "score", calibration = allocation, endpoint_construction = method, studentization = NULL)
  })
  request <- list(errors = "score", center = "bias-corrected", band = band, alpha = alpha,
    interval = "score", gradients = gradients, view = "fixed",
    argument_origin = list(version = 1L, supplied = .np_plot_data_supplied_names(supplied)))
  meta <- list(errors = "score", center = request$center, construction = method,
    correction = "saturated within-group class frequencies",
    reference_law = "independent binomial counts conditional on observed group sizes",
    correction_uncertainty = "Score inversion accounts for sampling variation in the observed group proportions.",
    components = components, calibration_details = data.frame(group = groups, size, success))
  if (gradients) meta$contrast <- .np_plot_data_contrast(grid, 1L)
  target <- .np_plot_data_target("target_1", if (gradients) "probability_contrast" else "class_probability",
    label = axis, variable = variable, level = level, inference_id = "inference_1")
  values <- .np_plot_data_values(curve, "target_1", bias_corrected = prob)
  intervals <- .np_plot_data_intervals(bands, "target_1", alpha, "family_1")
  panel <- .np_plot_data_panel(grid, "X", values, intervals, display)
  family <- list(scope = paste("one prespecified class,", if (gradients) "all adjacent differences" else "all ordered levels"))
  saved <- .np_plot_data("npconmode", request, list(panel_1 = panel), target,
    list(inference_1 = meta), list(family_1 = family))
  if (output != "data") plot(saved, layout = layout)
  if (output == "plot") return(invisible(NULL))
  saved
}

.np_ordered_count_legend <- function(legend, style, intervals, ribbon, target, law) {
  scopes <- intersect(c("pointwise", "simultaneous", "bonferroni"), unique(intervals$band))
  labels <- if (identical(law, "exact-binomial"))
    c(pointwise = "Pointwise exact", simultaneous = "Simultaneous exact", bonferroni = "Bonferroni exact")[scopes]
  else .np_plot_all_band_legend_labels("score")[scopes]
  corrected <- if (identical(target, "mass")) "Empirical mass" else
    if (identical(law, "exact-binomial") && target %in% c("adjacent difference", "marginal CDF"))
      paste("Empirical", target) else paste("Within-group", target)
  labels <- c(paste("Fitted", target), corrected, unname(labels))
  colors <- if (length(scopes) > 1L) unname(.np_plot_all_band_colors()[scopes]) else "black"
  col <- .np_plot_data_field(style, "col", graphics::par("col"))[1L]
  pch <- .np_plot_data_field(style, "pch", .np_plot_pch("factor_estimate"))[1L]
  key <- list(x = "topleft", legend = labels, col = c(col, graphics::par("col"), colors),
    pch = c(pch, .np_plot_pch("bias_center"), rep(NA_integer_, length(scopes))),
    lty = c(0, 0, rep(.np_plot_lty("interval"), length(scopes))),
    lwd = .np_plot_lwd("band_all_1d"), cex = .np_plot_cex("legend"), bty = "n")
  key <- .np_plot_legend_args(key, legend, "legend")
  swatch <- if (!is.null(key) && !is.null(ribbon) && "simultaneous" %in% scopes &&
      length(key$legend) == length(labels)) 2L + match("simultaneous", scopes)
  .np_plot_keyed_legend(key, swatch, ribbon)
}
