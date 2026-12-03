# A fixed-X local-constant density is a mixture of response kernels.
# Normalize the predictor weights once; the projection tilts that one slice.
.np_shape_slice_state <- function(object, target, x = NULL, ...) {
  .np_reject_unused_dots(list(...), "npshape")
  if (!is.null(target) && !identical(target, "density"))
    stop("npcdens supports target='density'", call. = FALSE)
  b <- object$bws
  if (length(b$xnames) != 1L || length(b$ynames) != 1L || !(b$yncon == 1L || b$ynord == 1L) ||
      !identical(b$type, "fixed") || (b$yncon == 1L &&
      (!identical(b$cykertype, "gaussian") || b$cykerorder != 2L || !identical(b$cykerbound, "none"))) ||
      !.np_condens_is_already_proper_by_design(b) || isTRUE(object$proper.applied))
    stop("conditional density shape requires one predictor, one continuous response or a normalized ordered response kernel, fixed bandwidths, a nonnegative local-constant predictor kernel and an unbounded second-order Gaussian response kernel", call. = FALSE)
  .np_conditional_require_replay_policy(object, "npshape")
  if (is.null(b[[".np.native.training", exact = TRUE]]) &&
      is.null(b[[".np.formula.training", exact = TRUE]]))
    stop("refit npcdens to retain the training sample for a shape slice", call. = FALSE)
  tx <- toFrame(.np_eval_bws_call_arg(b, "xdat"))
  ty <- toFrame(.np_eval_bws_call_arg(b, "ydat"))
  keep <- complete.cases(tx, ty)
  tx <- tx[keep,,drop = FALSE]; ty <- ty[keep,,drop = FALSE]
  if (nrow(tx) != object$ntrain || any(!is.finite(ty[[1L]])))
    stop("cannot reconstruct the finite retained conditional sample", call. = FALSE)
  names(tx) <- b$xnames; names(ty) <- b$ynames
  train <- tx[[1L]]
  if (is.null(x)) {
    # Ordered predictors retain their factor coding; the requested default
    # for categorical conditioning is the mode for both types of factor.
    x <- uocquantile(if (is.ordered(train)) factor(train, ordered = FALSE) else train, .5)
  }
  if (length(x) != 1L || !is.null(dim(x)) || anyNA(x))
    stop("x must be one nonmissing conditioning value", call. = FALSE)
  if (is.factor(train)) {
    if (!(is.factor(x) || is.character(x)) || !(as.character(x) %in% levels(train)))
      stop("x must identify a fitted predictor level", call. = FALSE)
    x <- factor(as.character(x), levels = levels(train), ordered = is.ordered(train))
  } else if (!is.numeric(x) || !is.finite(x)) stop("x must be a finite numeric conditioning value", call. = FALSE)
  ex <- .np_shape_frame(unname(x), b$xnames)
  kbw <- .npcdhat_make_xkbw(b, tx)
  k <- as.double(.np_conditional_literal_density_matrix(kbw, tx, ex, "normal"))
  total <- sum(sort(k, method = "radix", na.last = TRUE))
  if (length(k) != nrow(tx) || !is.finite(total) || total <= 0 || any(k < 0))
    stop("undefined conditional mass at the requested x", call. = FALSE)
  ordinal <- .np_shape_ordinal(ty[[1L]])
  list(version = 3L, ordinal = ordinal, family = "npcdens", target = "density", x = ty,
       sample = if (is.null(ordinal)) as.double(ty[[1L]]) else .np_shape_ranks(ty[[1L]], ordinal), conditioning = ex, conditioning.mass = k / total,
       response.kernel = .npcdhat_make_ybw(b, ty), response.bandwidth = as.double(.np_physical_bandwidth(b, "y")))
}

.np_shape_slice_rows <- function(s, at, order = 0L) {
  ey <- .np_shape_frame(.np_shape_labels(at, s$ordinal), names(s$x))
  if (order) {
    K <- .np_udenshat_derivative_rows(s$response.kernel, s$x, ey, NULL, "matrix", order)
    return(sweep(K, 2L, length(s$sample) * s$conditioning.mass, "*"))
  }
  K <- .np_conditional_literal_density_matrix(s$response.kernel, s$x, ey, "normal")
  sweep(K, 2L, s$conditioning.mass, "*")
}

.np_shape_slice_values <- function(s, at, w, order = 0L) {
  if (!length(at)) return(numeric())
  if (!is.null(s$ordinal)) {
    if (order > 0L) return(.np_shape_effect(at, function(x) .np_shape_slice_values(s, x, w), s$ordinal, order))
    nodes <- unique(at)
    value <- numeric(length(nodes))
    block <- max(1L, floor(65536 / length(w)))
    for (first in seq.int(1L, length(nodes), by = block)) {
      rows <- seq.int(first, min(length(nodes), first + block - 1L))
      value[rows] <- drop(.np_shape_slice_rows(s, nodes[rows]) %*% unname(w))
    }
    return(value[match(at, nodes)])
  }
  mass <- unname(w) * s$conditioning.mass
  if (order)
    return(.np_udenshat_derivative_rows(s$response.kernel, s$x, .np_shape_frame(.np_shape_labels(at, s$ordinal), names(s$x)),
              matrix(length(mass) * mass), "apply", order))
  h <- s$response.bandwidth
  value <- numeric(length(at))
  block <- max(1L, floor(65536 / length(mass)))
  for (first in seq.int(1L, length(at), by = block)) {
    rows <- seq.int(first, min(length(at), first + block - 1L))
    delta <- outer(at[rows], s$sample, "-")
    value[rows] <- drop(dnorm(delta, sd = h) %*% mass)
  }
  value
}

# The optimizer works in p, with sum(alpha * p) = 1. An observation
# with alpha = 0 contributes nothing; p = 1 minimizes its penalty exactly.
.np_shape_slice_project <- function(M, target, neq, labels, B, mass, g, polish) {
  keep <- mass > 0
  n <- length(mass)
  rows <- c(seq_len(nrow(M)-n), nrow(M)-n+which(keep))
  M <- M[rows,keep,drop = FALSE]; target <- target[rows]; labels <- labels[rows]
  if (!is.null(B)) B <- B[,keep,drop = FALSE]
  alpha <- mass[keep]
  if (!is.null(g$probability)) {
    g$probability <- g$probability[, keep, drop = FALSE]
    result <- .np_shape_log_solve(g, M, target, neq, labels, B, mass = alpha)
  } else if (!is.null(g) && length(unique(g$u[keep])) > 1L) {
    g$u <- g$u[keep]
    g$logk <- g$logk[,keep,drop = FALSE]
    g$logk <- g$logk - apply(g$logk, 1L, max)
    result <- .np_shape_log_solve(g, M, target, neq, labels, B, mass = alpha)
  } else {
    margin <- numeric(length(target))
    if (is.numeric(polish)) {
      ix <- match(labels, names(polish))
      apply <- !is.na(ix) & seq_along(ix) > neq
      margin[apply] <- polish[ix[apply]]
    }
    result <- .np_shape_linear_projection(M, target, neq, B, TRUE, margin, mass = alpha)
    if (is.null(result)) stop("could not certify a feasible conditional density projection", call. = FALSE)
    if (!is.null(g)) result$certificate <- list(method = "one response centre", regions = 1L,
      lower = result$lower, upper = result$upper, tolerance = result$tolerance)
  }
  w <- rep(1, n); w[keep] <- result$weights; result$weights <- w
  result
}

# Keep nonnegativity rows last for the active-face recovery in the linear
# projection. A failed numerical solve can prune a region only with a verified
# separator over the correct simplex, transformed to uniform-mass coordinates.
.np_shape_slice_relax <- function(M, target, neq, B, mass, extra, rhs) {
  n <- length(mass)
  base <- seq_len(nrow(M)-n); positive <- nrow(M)-n+seq_len(n)
  rows <- rbind(M[base,,drop = FALSE], extra, M[positive,,drop = FALSE])
  b <- c(target[base], rhs, target[positive])
  .np_shape_project(rows, b, neq, rep("conditional density constraint", nrow(rows)),
                    B, TRUE, dual = TRUE, mass = mass)
}

# For two distinct response centres, feasible right-hand mass lies outside
# open intervals of log odds. Minimize the original convex distance on each
# surviving interval. Donors tied in Y can have different predictor weights.
.np_shape_slice_two <- function(g, M, target, neq, B, mass) {
  u <- sort(unique(g$u)); right <- g$u == u[2L]
  gap <- diff(u); intervals <- matrix(c(-Inf, Inf), ncol = 2L)
  threshold <- 2 * sqrt(1 + .np_shape_relative)
  if (gap > threshold) {
    shift <- g$logk[,which(right)[1L]] - g$logk[,which(!right)[1L]]
    if (any(!is.finite(shift))) stop("conditional log odds exceed the numerical range", call. = FALSE)
    radius <- 2 * acosh(gap/threshold)
    centres <- sort(-shift)
    lower <- centres-radius; upper <- centres+radius
    left <- -Inf; intervals <- matrix(numeric(),0L,2L)
    for (j in seq_along(lower)) {
      if (left <= lower[j]) intervals <- rbind(intervals, c(left,lower[j]))
      left <- max(left,upper[j])
    }
    intervals <- rbind(intervals,c(left,Inf))
  }
  best <- Inf; lower.bound <- Inf; winner <- NULL
  r <- mass*right; l <- mass*(!right)
  for (j in seq_len(nrow(intervals))) {
    a <- intervals[j,1L]; b <- intervals[j,2L]
    rows <- matrix(numeric(),0L,length(mass)); rhs <- numeric()
    if (is.finite(a)) {
      rows <- rbind(rows,if (a <= 0) r else -l)
      rhs <- c(rhs, if (a <= 0) stats::plogis(a) else -stats::plogis(-a))
    }
    if (is.finite(b)) {
      rows <- rbind(rows,if (b <= 0) -r else l)
      rhs <- c(rhs, if (b <= 0) -stats::plogis(b) else stats::plogis(-b))
    }
    sol <- tryCatch(.np_shape_slice_relax(M,target,neq,B,mass,rows,rhs),np_shape_empty_region=function(e) NULL)
    if (is.null(sol)) next
    lower.bound <- min(lower.bound, sol$lower)
    if (sol$value < best) { best <- sol$value; winner <- sol$weights }
  }
  if (is.null(winner)) stop("conditional log-concavity is infeasible on the requested nodes", call. = FALSE)
  tol <- 1e-12+1e-8*best
  if (best-lower.bound > tol) stop("conditional log-concavity optimum could not be certified", call. = FALSE)
  list(weights=winner,certificate=list(method="conditional two-centre intervals",regions=nrow(intervals),
       lower=lower.bound,upper=best,tolerance=tol))
}

weights.npcdensshape <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "weights.npcdensshape")
  object$shape$weights
}
fitted.npcdensshape <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "fitted.npcdensshape")
  object$shape$nodes$fitted
}

predict.npcdensshape <- function(object, newdata, eydat, ..., s = 0L, se.fit = FALSE) {
  .np_reject_unused_dots(list(...), "predict.npcdensshape")
  if (isTRUE(se.fit)) stop("conditional slice prediction supplies point estimates", call. = FALSE)
  state <- object$shape
  y <- if (!missing(eydat)) eydat else if (!missing(newdata)) newdata else state$nodes$x
  if (is.data.frame(y)) {
    nm <- names(state$x)
    if (ncol(y) != 1L || !identical(names(y), nm)) stop("supply the fitted response column for this fixed-x slice", call. = FALSE)
    y <- y[[1L]]
  }
  if (!is.null(state$ordinal) && (!missing(eydat) || !missing(newdata))) {
    missing.level <- is.na(y)
    ranks <- rep(NA_real_, length(y))
    if (any(!missing.level)) ranks[!missing.level] <- .np_shape_ranks(y[!missing.level], state$ordinal)
    y <- ranks
  }
  if (!is.numeric(y) || !is.null(dim(y)) || any(is.infinite(y)) ||
      !is.numeric(s) || length(s) != 1L || !is.null(dim(s)) || !is.finite(s) || s != floor(s) || s < 0 ||
      s > (if (is.null(state$ordinal)) 2L else length(state$ordinal) - 1L))
    stop("supply valid response coordinates and a supported derivative or difference order", call. = FALSE)
  value <- rep(NA_real_, length(y)); keep <- !is.na(y)
  value[keep] <- .np_shape_slice_values(state, y[keep], state$weights, s)
  value
}

gradients.npcdensshape <- function(x, ...) predict(x, ..., s = 1L)
se.npcdensshape <- function(x) stop("standard errors for the constrained conditional slice are unavailable", call. = FALSE)
print.npcdensshape <- function(x, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "print.npcdensshape")
  s <- x$shape
  cat("Conditional density at ", names(s$conditioning), " = ", as.character(s$conditioning[[1L]]), "\n", sep = "")
  .np_shape_print(s)
  invisible(x)
}
summary.npcdensshape <- function(object, ...) { print(object, ...); invisible(object) }

plot.npcdensshape <- function(x, ..., xlab = names(x$shape$x), ylab = NULL, main = NULL,
                              xlim = NULL, neval = 50L, legend = TRUE, gradients = FALSE,
                              output = c("plot", "data", "plot-data"), errors = "none",
                              band.target = "unrestricted", data.rug = FALSE) {
  s <- x$shape
  output <- match.arg(output)
  if (!identical(errors, "none") || !identical(band.target, "unrestricted"))
    stop("conditional shape-slice plots currently support point estimates", call. = FALSE)
  if (!is.numeric(neval) || length(neval) != 1L || !is.finite(neval) || neval < 2 ||
      neval > .Machine$integer.max || neval != floor(neval))
    stop("neval must be an integer of at least two", call. = FALSE)
  if (!is.null(xlim) && (!is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim))))
    stop("xlim must contain two finite response coordinates", call. = FALSE)
  domain <- range(s$sample, s$nodes$x)
  at <- if (is.null(s$ordinal)) seq(domain[1L], domain[2L], length.out = neval) else seq_along(s$ordinal)
  order <- as.integer(isTRUE(gradients))
  base <- .np_shape_slice_values(s, at, rep(1,length(s$weights)), order)
  constrained <- if (all(s$weights == 1)) base else .np_shape_slice_values(s, at, s$weights, order)
  condition.title <- paste(names(s$conditioning), "=", as.character(s$conditioning[[1L]]))
  if (is.null(main)) main <- condition.title
  coordinate <- names(s$x)[1L]
  label <- if (order) .np_plot_gradient_axis_label("Conditional Density", coordinate) else "Conditional Density"
  if (!is.null(s$ordinal)) label <- if (order) "Adjacent change in conditional probability" else "Conditional probability"
  if (is.null(xlab)) xlab <- coordinate
  if (is.null(ylab)) ylab <- label
  dots <- .np_plot_unique_args(list(...))
  if ("data.overlay" %in% names(dots) && .np_plot_match_flag(dots$data.overlay, "data.overlay"))
    stop("data.overlay=TRUE is unavailable for a conditional density slice", call. = FALSE)
  if (length(intersect(names(dots), c("band", "center", "bootstrap", "asymptotic", "gradient.order", "grid.control"))))
    stop("unsupported inference or grid option for a fixed-x conditional shape slice", call. = FALSE)
  # Axis titles may contain plotmath. The statistical target always has a text label.
  style <- c(list(xlab = xlab, ylab = ylab, main = main,
                  xlim = if (is.null(xlim)) domain else xlim), dots)
  style[c("layout", "renderer", "data.overlay")] <- NULL
  display <- list(kind = "curve", style = style,
                  graphics_defaults = list(xlab = coordinate, ylab = label, main = condition.title),
                  graphics = style[intersect(names(style), c("xlab", "ylab", "main", "sub", "xlim", "ylim"))],
                  shape = list(estimate = constrained, legend = legend, interval_owner = "unrestricted"))
  if (isTRUE(data.rug)) display$rug <- list(s$sample)
  panel <- .np_plot_data_panel(.np_shape_frame(.np_shape_labels(at, s$ordinal), names(s$x)), "Y",
    .np_plot_data_values(base, "target_1"), .np_plot_data_empty_intervals(), display)
  target <- .np_plot_data_target("target_1", if (order) "derivative" else "conditional_density",
    label, variable=coordinate, order=if (order) order else NA_integer_)
  result <- .np_plot_data("npcdens", list(errors="none", gradients=isTRUE(gradients),
      conditioning=s$conditioning, argument_origin=list(version=1L,
        supplied=.np_plot_data_supplied_names(setdiff(names(match.call())[-1L], "x")))),
      list(panel_1=panel), target)
  if (output != "data") {
    rendered <- .np_shape_render_plot(result, dots)
    if (output == "plot") return(invisible(rendered))
  }
  result
}
