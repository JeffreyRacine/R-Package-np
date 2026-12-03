# With delta, scale and final bandwidth held fixed, the last location-scale
# step is a regression on the retained shifted response.
nplsqreghat <- function(bws, exdat = NULL, y = NULL, output = c("matrix", "apply")) {
  output <- match.arg(output)
  omit <- NULL
  if (inherits(bws, "lsqregression")) {
    if (is.null(exdat)) {
      if (isTRUE(bws$trainiseval)) omit <- bws$bws[["omit", exact = TRUE]] else {
        exdat <- bws$xeval
        omit <- bws[["eval.omit", exact = TRUE]]
      }
    }
    bws <- bws$bws
  }
  if (!inherits(bws, "lsqregressionbandwidth") || length(bws$tau) != 1L)
    stop("nplsqreghat requires a scalar-tau location-scale fit or bandwidth", call. = FALSE)
  if (output == "matrix" && !is.null(y))
    stop("supply y only with output = 'apply'", call. = FALSE)
  if (output == "apply" && is.null(y)) y <- bws$qdat
  if (is.null(exdat)) {
    value <- npreghat(bws$reg.bws, txdat = bws$xdat, y = y, output = output)
  } else {
    prepared <- .nplsqreg_prepare_eval_data(exdat)
    if (length(prepared$omit)) omit <- prepared$omit
    value <- npreghat(bws$reg.bws, txdat = bws$xdat, exdat = prepared$exdat, y = y, output = output)
  }
  .nplsqreg_napredict_eval(omit, value)
}

npshape.qregression <- npshape.lsqregression <- function(object, constraint = NULL,
    lower = NULL, upper = NULL, at = c("sample+grid", "sample", "grid"),
    grid = NULL, ngrid = NULL, target = NULL, ..., distance = c("weights", "fits"),
    bounds = NULL, mode = NULL) {
  shapes <- .np_shape_names(constraint)
  at <- match.arg(at)
  distance <- match.arg(distance)
  if (length(object$tau) != 1L)
    stop("fit one tau before imposing a quantile shape", call. = FALSE)
  envelope <- !is.null(lower) || !is.null(upper) || !is.null(bounds)
  if (length(list(...)) || !is.null(target) || !is.null(mode) || (!length(shapes) && !envelope) ||
      !all(shapes %in% c("nondecreasing", "nonincreasing", "convex", "concave")))
    stop("quantile shapes support named monotonicity and curvature restrictions and ordered envelopes", call. = FALSE)
  if (envelope && !is.ordered(toFrame(object$xeval)[[1L]]))
    stop("quantile shapes support named monotonicity and curvature restrictions on the level for continuous predictors", call. = FALSE)
  if (inherits(object, "lsqregression")) {
    child <- npshape(object$fit, constraint = constraint, at = at, grid = grid,
                     ngrid = ngrid, distance = distance, lower = lower, upper = upper, bounds = bounds)
    return(.np_quantile_shape_object(object, child$shape$nodes$x,
      child$shape$weights, shapes, child = child))
  }
  if (distance != "weights") stop("inverse-CDF quantile shapes require distance = 'weights'", call. = FALSE)
  state <- .np_quantile_inverse_state(object)
  if ((!is.null(grid) && !is.null(ngrid)) || (at == "sample" && (!is.null(grid) || !is.null(ngrid))))
    stop("choose one grid specification and a grid-enabled 'at'", call. = FALSE)
  if (at != "sample" && is.null(grid)) {
    grid <- .np_shape_grid(object, list(sample = state$x, ordinal = state$ordinal), ngrid)
    if (at == "sample+grid" && is.null(state$ordinal)) grid <- .np_shape_snap_generated(grid, state$x)
  }
  parts <- list()
  if (at != "grid") parts$sample <- state$x
  if (at != "sample") parts$grid <- .np_shape_ranks(grid, state$ordinal)
  nodes <- sort(unique(unlist(parts, use.names = FALSE)))
  if (!is.null(state$ordinal)) {
    state <- .np_quantile_envelopes(state, parts, lower, upper, bounds)
  }
  .np_quantile_inverse_fit(object, state, shapes, nodes)
}

.np_quantile_shape_object <- function(parent, nodes, weights, shapes, child = NULL,
                                      inverse = NULL, certificate = NULL) {
  structure(list(unrestricted = parent, tau = parent$tau, nodes = nodes,
    weights = weights, constraint = shapes, child = child, inverse = inverse,
    certificate = certificate), class = "npquantileshape")
}

.np_quantile_shape_refine <- function(object, grid, lower, upper, bounds) {
  supplied <- !is.null(lower) || !is.null(upper) || !is.null(bounds)
  ordinal <- if (!is.null(object$child)) object$child$shape$ordinal else object$inverse$ordinal
  if (supplied && is.null(ordinal))
    stop("quantile refinement accepts additional predictor coordinates", call. = FALSE)
  ranks <- .np_shape_ranks(grid, ordinal)
  if (!supplied && all(ranks %in% object$nodes)) return(object)
  if (!is.null(object$child)) {
    child <- npshaperefine(object$child, grid, lower, upper, bounds)
    return(.np_quantile_shape_object(object$unrestricted, child$shape$nodes$x,
      child$shape$weights, object$constraint, child = child))
  }
  state <- object$inverse
  if (!is.null(ordinal)) {
    if (is.null(state$parts)) state$parts <- list(grid = object$nodes)
    if (length(object$constraint) && !all(ranks %in% object$nodes))
      state$prior.grids <- c(state$prior.grids, list(object$nodes))
    state <- .np_quantile_envelopes(state, list(grid = ranks), lower, upper, bounds)
  }
  .np_quantile_inverse_fit(object$unrestricted, state, object$constraint,
                           sort(unique(c(object$nodes, ranks))), object$weights)
}

weights.npquantileshape <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "weights.npquantileshape")
  object$weights
}

.np_quantile_shape_values <- function(object, exdat) {
  e <- toFrame(exdat)
  ordinal <- if (!is.null(object$child)) object$child$shape$ordinal else object$inverse$ordinal
  if (ncol(e) != 1L || (is.null(ordinal) && !is.numeric(e[[1L]])))
    stop("quantile shape evaluation requires one numeric predictor", call. = FALSE)
  if (!is.null(object$child)) return(as.double(predict(object$child, exdat = e)))
  .np_quantile_inverse_predict(object$inverse, .np_shape_ranks(e[[1L]], ordinal), object$weights)
}

fitted.npquantileshape <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "fitted.npquantileshape")
  parent <- object$unrestricted
  value <- fitted(parent)
  if (all(object$weights == 1)) return(value)
  e <- toFrame(parent$xeval)
  keep <- stats::complete.cases(e)
  fitted.rows <- which(!is.na(value))
  eval.rows <- which(keep)
  if (length(fitted.rows) != length(eval.rows))
    stop("retained quantile evaluation rows do not align", call. = FALSE)
  value[fitted.rows] <- .np_quantile_shape_values(object, e[eval.rows, , drop = FALSE])
  attr(value, "npqreg.clamp") <- NULL
  value
}
quantile.npquantileshape <- function(x, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "quantile.npquantileshape")
  fitted(x)
}

residuals.npquantileshape <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "residuals.npquantileshape")
  parent <- object$unrestricted
  if (is.null(object$child) || !isTRUE(parent$residuals))
    stop("quantile shape residuals require an nplsqreg fit with residuals = TRUE", call. = FALSE)
  if (all(object$weights == 1)) return(residuals(parent))
  b <- parent$bws
  .nplsqreg_napredict_eval(b[["omit", exact = TRUE]],
    as.double(b$ydat) - .np_quantile_shape_values(object, b$xdat))
}

predict.npquantileshape <- function(object, newdata = NULL, ..., exdat = NULL, se.fit = FALSE) {
  if (length(list(...)) || !identical(se.fit, FALSE))
    stop("quantile shape prediction supplies the constrained level at the fitted tau", call. = FALSE)
  if (is.null(newdata) && is.null(exdat)) return(fitted(object))
  parent <- object$unrestricted
  if (!is.null(exdat)) {
    prepared <- .nplsqreg_prepare_eval_data(exdat)
  } else if (is.null(parent$bws$formula)) {
    prepared <- .nplsqreg_prepare_eval_data(.np_native_newdata_parts(
      newdata, list(exdat = parent$bws$xnames), "predict.npquantileshape")$exdat)
  } else if (!is.null(object$child)) {
    prepared <- .nplsqreg_predict_formula_newdata_to_exdat(parent, newdata)
  } else {
    tt <- .np_formula_conditional_rhs_terms(parent$bws)
    npValidateNewdataFormula(newdata, tt, include.response = FALSE)
    mf <- .np_formula_model_frame(tt, data = newdata)
    prepared <- list(exdat = mf[, parent$bws$variableNames[["terms"]], drop = FALSE],
                     omit = attr(mf, "na.action"))
  }
  value <- if (!nrow(prepared$exdat)) numeric() else if (all(object$weights == 1))
    as.double(predict(parent, exdat = prepared$exdat)) else
    .np_quantile_shape_values(object, prepared$exdat)
  .nplsqreg_napredict_eval(prepared$omit, value)
}

print.npquantileshape <- function(x, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "print.npquantileshape")
  cat("Shape-constrained conditional quantile at tau =", x$tau, "\n",
      if (length(x$constraint)) paste(x$constraint, collapse = ", ") else "Bounds", "on", length(x$nodes),
      "distinct predictor coordinates\n")
  invisible(x)
}
summary.npquantileshape <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "summary.npquantileshape")
  print(object)
}
se.npquantileshape <- function(x, ...) stop("constrained quantile standard errors are unavailable", call. = FALSE)
gradients.npquantileshape <- function(x, ..., gradient.order = 1L) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "gradients.npquantileshape")
  ordinal <- if (!is.null(x$child)) x$child$shape$ordinal else x$inverse$ordinal
  if (is.null(ordinal)) stop("quantile shape fits supply the level only", call. = FALSE)
  if (!is.numeric(gradient.order) || length(gradient.order) != 1L ||
      !is.null(dim(gradient.order)) || !gradient.order %in% seq_len(length(ordinal) - 1L))
    stop("choose a positive difference order below the number of levels", call. = FALSE)
  e <- toFrame(x$unrestricted$xeval)
  level <- function(at) {
    grid <- .np_shape_frame(.np_shape_labels(at, ordinal), names(e))
    as.double(predict(x, exdat = grid))
  }
  result <- fitted(x$unrestricted)
  keep <- !is.na(result)
  at <- e[[1L]][stats::complete.cases(e)]
  if (sum(keep) != length(at)) stop("retained quantile evaluation rows do not align", call. = FALSE)
  if (length(at)) result[keep] <- .np_shape_effect(at, level, ordinal, gradient.order)
  attr(result, "npqreg.clamp") <- NULL
  result
}

plot.npquantileshape <- function(x, ..., shape = NULL) {
  if (!is.null(shape)) stop("a quantile shape plot already has a constrained fit", call. = FALSE)
  .np_quantile_shape_plot(x$unrestricted, x, ...)
}

.np_quantile_shape_plot <- function(parent, shape, ..., band.target = "unrestricted") {
  if (!inherits(shape, "npquantileshape") || !identical(parent, shape$unrestricted))
    stop("shape must come from this unrestricted fit", call. = FALSE)
  dots <- .np_plot_unique_args(list(...))
  if (!identical(band.target, "unrestricted") || isTRUE(dots$gradients) ||
      isTRUE(dots[["gradient", exact = TRUE]]) || !is.null(dots$gradient.order) ||
      (!is.null(dots$tau) && !identical(as.double(dots$tau), as.double(shape$tau))) ||
      any(c("txdat", "tydat", "xdat", "ydat", "bws", "data") %in% names(dots)))
    stop("quantile shape plots compare levels at the fitted tau with unrestricted intervals", call. = FALSE)
  output <- if (is.null(dots$output)) "plot" else match.arg(dots$output, c("plot", "data", "plot-data"))
  dots$output <- "data"
  value <- do.call(plot, .np_plot_literal_labels(c(list(x = parent), dots)))
  for (i in seq_along(value$panels)) {
    p <- value$panels[[i]]
    coord <- p$grid[[1L]][p$values$row_id]
    overlay <- if (all(shape$weights == 1)) p$values$estimate else
      .np_quantile_shape_values(shape, .np_shape_frame(coord, parent$bws$xnames[1L]))
    value$panels[[i]]$display$shape <- list(estimate = as.double(overlay),
      legend = if ("legend" %in% names(dots)) dots[["legend"]] else TRUE, interval_owner = "unrestricted")
  }
  value$request$argument_origin <- list(version = 1L,
    supplied = .np_plot_data_supplied_names(setdiff(names(match.call())[-1L], c("parent", "shape"))))
  if (output != "data") {
    rendered <- .np_shape_render_plot(value, dots)
    if (output == "plot") return(invisible(rendered))
  }
  value
}
