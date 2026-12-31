# Ordered contrasts always run from the earlier level to the next one
# in the declared order. Store both coordinates even when labels collide.
.np_plot_adjacent_grid <- function(grid) {
  if (!is.data.frame(grid) || ncol(grid) != 1L || !is.ordered(grid[[1L]]) ||
      !identical(as.character(grid[[1L]]), levels(grid[[1L]])) || nrow(grid) < 2L)
    stop("adjacent changes require every predictor level in factor order", call. = FALSE)
  g <- levels(grid[[1L]])
  edge <- data.frame(from = g[-length(g)], to = g[-1L], stringsAsFactors = FALSE)
  lab <- make.unique(paste(edge$from, "to", edge$to))
  list(grid = data.frame(change = ordered(lab, levels = lab)), edge = edge)
}

.np_plot_adjacent_bounds <- function(lower, upper) {
  last <- length(lower)
  cbind(lower[-1L] - upper[-last], upper[-1L] - lower[-last])
}

.np_plot_adjacent_args <- function(dots) {
  dots <- .np_plot_unique_args(dots)
  if (!identical(dots[["contrast"]], "adjacent"))
    stop('use contrast="adjacent" for successive ordered differences', call. = FALSE)
  output <- if (is.null(dots[["output"]])) "plot" else
    .np_plot_scalar_match(dots[["output"]], c("plot", "plot-data", "data"), "output")
  if (!is.null(dim(dots[["alpha"]])))
    stop("alpha must be a single number", call. = FALSE)
  if (is.numeric(dots[["alpha"]]) && length(dots[["alpha"]]) == 1L)
    dots[["alpha"]] <- unname(dots[["alpha"]])
  dots[["contrast"]] <- NULL
  dots[["output"]] <- "data"
  list(args = dots, output = output)
}

.np_plot_adjacent_return <- function(saved, output, layout) {
  if (output != "data") plot(saved, layout = if (is.null(layout)) "auto" else layout)
  if (output == "plot") return(invisible(NULL))
  saved
}

.np_plot_adjacent_display <- function(display, title, variable, method, ylab = "Adjacent difference") {
  defaults <- list(main = title, xlab = paste(variable, "change"), ylab = ylab)
  display$graphics_defaults <- defaults
  display$graphics <- utils::modifyList(defaults, display$style)
  display$caption$construction <- method
  display
}

# A projection of a joint rectangle protects every adjacent contrast.
# For one difference only, cover BOTH constituent probabilities with
# product coverage 1-alpha. The two groups are conditionally independent.
.np_plot_adjacent_counts <- function(object, dots, provider) {
  call <- .np_plot_adjacent_args(dots)
  parent <- provider(object, call$args)
  request <- parent$request
  request$argument_origin$supplied <- .np_plot_data_supplied_names(names(dots))
  request$contrast <- "adjacent"
  rate <- -expm1(log1p(-request$alpha) / 2)
  if (rate <= 0) stop("per-group error probability is too small", call. = FALSE)
  coord <- .np_plot_adjacent_grid(parent$panels[[1L]]$grid)
  panels <- parent$panels
  targets <- parent$targets
  inference <- parent$inference
  method <- "Projected exact binomial"
  invert <- .np_count_inverter(rate)
  for (j in seq_along(panels)) {
    p <- panels[[j]]
    rec <- inference[[j]]
    tab <- rec$calibration_details
    id <- targets$target_id[j]
    rows <- seq_len(nrow(p$grid))
    if (!identical(p$grid, parent$panels[[1L]]$grid) ||
        !identical(names(inference)[j], targets$inference_id[j]) ||
        !identical(p$values$row_id, rows) || !all(p$values$target_id == id) ||
        !identical(as.character(tab[[1L]]), as.character(p$grid[[1L]])) ||
        !all(p$values$bias_corrected == tab$success / tab$size))
      stop("inconsistent ordered group coordinates", call. = FALSE)
    limits <- list()
    for (s in names(rec$components)) {
      info <- rec$components[[s]]
      if (s == "pointwise") {
        v <- t(vapply(seq_along(tab$size), function(i) {
          if (isTRUE(tab[["known"]][i])) return(c(1, 1))
          invert(tab$success[i], tab$size[i], rate)
        }, numeric(2L)))
        limits[[s]] <- .np_plot_adjacent_bounds(v[, 1L], v[, 2L])
        info$coordinate_alpha <- rate
        info$calibration <- "product over the two adjacent groups"
      } else {
        v <- p$intervals[p$intervals$band == s, , drop = FALSE]
        # Every non-marginal component must come from one joint family
        # covering all groups and response panels in the original request.
        family <- unique(v$family_id)
        if (!identical(v$row_id, rows) || !all(v$target_id == id) ||
            length(family) != 1L || is.na(family) ||
            nrow(parent$coverage_families[[family]]$members) != length(rows) * length(panels))
          stop("inconsistent joint count limits", call. = FALSE)
        limits[[s]] <- .np_plot_adjacent_bounds(v$lower, v$upper)
      }
      info$endpoint_construction <- method
      rec$components[[s]] <- info
    }
    rec$construction <- method
    rec$correction <- paste("Adjacent difference of", rec$correction)
    rec$correction_uncertainty <- "Joint count inversion includes both empirical proportions before differencing."
    rec$conditioning <- if (is.null(request[["thresholds"]]))
      "Prespecified support, group order and sizes. Projection can be conservative." else
      "Thresholds chosen independently of responses. Group sizes fixed. Projection can be conservative."
    rec$transitions <- coord$edge
    inference[[j]] <- rec
    targets$quantity[j] <- paste0(targets$quantity[j], "_difference")
    targets$label[j] <- paste("Change in", targets$label[j])
    display <- .np_plot_adjacent_display(p$display, targets$label[j], targets$variable[j], method)
    values <- .np_plot_data_values(diff(p$values$estimate), id, diff(p$values$bias_corrected))
    panels[[j]] <- .np_plot_data_panel(coord$grid, "X", values,
      .np_plot_data_intervals(limits, id, request$alpha, "family_1"), display)
  }
  saved <- .np_plot_data(parent$family, request, panels, targets, inference,
    list(family_1 = list(scope = "union of all supplied plot slices")))
  .np_plot_adjacent_return(saved, call$output, dots[["layout"]])
}

.np_plot_conditional_cdf_counts <- function(object, dots) {
  if ("support" %in% names(dots)) .np_ordered_cdf_plot(object, dots, TRUE) else
    .np_cdf_exact_plot(object, dots, project = TRUE)
}
