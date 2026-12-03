.np_quantile_inverse_state <- function(object) {
  b <- object$bws
  if (!identical(b$type, "fixed") || !identical(b$regtype, "lc") ||
      (b$xncon == 1L && (!identical(b$cxkertype, "gaussian") ||
       !isTRUE(b$cxkerorder == 2) || !identical(b$cxkerbound, "none"))) ||
      !identical(b$cykertype, "gaussian") || !isTRUE(b$cykerorder == 2) ||
      !identical(b$cykerbound, "none") ||
      length(b$xnames) != 1L || length(b$ynames) != 1L ||
      !(isTRUE(b$xncon == 1L) || isTRUE(b$xnord == 1L)) || !isTRUE(b$yncon == 1L))
    stop("inverse-CDF shapes require fixed, unbounded, second-order Gaussian local-constant smoothing with one continuous or ordered predictor and a continuous response", call. = FALSE)
  if (is.null(b[[".np.native.training", exact = TRUE]]) &&
      is.null(b[[".np.formula.training", exact = TRUE]]))
    stop("refit npqreg to retain the training sample for shape restrictions", call. = FALSE)
  x <- toFrame(.np_eval_bws_call_arg(b, "xdat"))
  y <- toFrame(.np_eval_bws_call_arg(b, "ydat"))[[1L]]
  keep <- stats::complete.cases(x, y)
  x <- x[keep, , drop = FALSE]
  y <- y[keep]
  if (nrow(x) != object$ntrain || length(y) != nrow(x) ||
      any(!is.finite(x[[1L]])) || any(!is.finite(y)) || diff(range(y)) <= 0)
    stop("quantile shape inversion requires a finite retained sample with varying response", call. = FALSE)
  ordinal <- .np_shape_ordinal(x[[1L]])
  list(x = if (is.null(ordinal)) as.double(x[[1L]]) else .np_shape_ranks(x[[1L]], ordinal),
       ordinal = ordinal, xframe = if (!is.null(ordinal)) x,
       xkernel = if (!is.null(ordinal)) .npcdhat_make_xkbw(b, x), y = as.double(y), hx = .npcdhat_physical_bandwidth(b, "x"),
       # The selected native integrated Gaussian uses erf(0.7071067810 * z).
       hy = .npcdhat_physical_bandwidth(b, "y") / (sqrt(2) * 0.7071067810), tau = object$tau, row.names = row.names(x))
}

# Each column is one conditional mixture. The weights being optimized are
# common to every column; conditional normalization cancels in the score.
.np_quantile_inverse_rows <- function(s, kernel, w, jacobian = FALSE) {
  weighted <- kernel * w
  mass <- colSums(weighted)
  if (any(!is.finite(mass) | mass <= 0))
    stop("the tilted conditional distribution has zero mass at an evaluation point", call. = FALSE)
  span <- diff(range(s$y))
  shift <- s$hy * stats::qnorm(s$tau)
  lower <- rep.int(min(s$y) + shift, ncol(kernel))
  upper <- rep.int(max(s$y) + shift, ncol(kernel))
  q <- lower + (upper - lower)/2
  for (i in seq_len(100L)) {
    z <- -outer(s$y, q, "-") / s$hy
    score <- stats::pnorm(z) - s$tau
    residual <- colSums(weighted * score)
    density <- colSums(weighted * stats::dnorm(z)) / s$hy
    step <- residual / density
    solved <- is.finite(step) & abs(residual) <= 1e-11 * mass &
      abs(step) <= 32 * .Machine$double.eps * pmax(span, s$hy, abs(q))
    if (all(solved)) break
    if (i == 100L) stop("tilted quantile inversion did not converge", call. = FALSE)
    lo <- residual < 0
    lower[lo] <- q[lo]
    upper[!lo] <- q[!lo]
    next.q <- q - step
    bisect <- !is.finite(next.q) | next.q <= lower | next.q >= upper
    next.q[bisect] <- lower[bisect] + (upper[bisect] - lower[bisect])/2
    q[!solved] <- next.q[!solved]
  }
  if (any(!is.finite(density) | density <= 0))
    stop("tilted quantile has no regular positive density", call. = FALSE)
  list(q = q, jac = if (jacobian) -t(kernel * score) / density)
}

.np_quantile_regular <- function(q, s) {
  if (any(!is.finite(q) | q <= min(s$y) | q >= max(s$y)))
    stop("quantile shape requires an interior inverse on the observed response range", call. = FALSE)
  q
}

.np_quantile_shape_kernel <- function(s, x) {
  if (is.null(s$ordinal)) return(.np_conditional_gaussian_x_weights(s$x, x, s$hx))
  e <- .np_shape_frame(.np_shape_labels(x, s$ordinal), names(s$xframe))
  t(.np_conditional_literal_density_matrix(s$xkernel, s$xframe, e, "normal"))
}

.np_quantile_inverse_predict <- function(s, x, weights) {
  if (!length(x)) return(numeric())
  if (any(!is.finite(x))) stop("quantile evaluation coordinates must be finite", call. = FALSE)
  # Prediction reuses the fitted masses and requires no n by n solve.
  capacity <- floor(min(16 * 1024^2, .np_shape_byte_limit()) / (80 * length(weights)))
  if (capacity < 1) stop("quantile prediction exceeds the dense shape memory limit", call. = FALSE)
  index <- if (!is.null(s$ordinal) && anyDuplicated(x)) match(x, unique(x))
  if (length(index)) x <- unique(x)
  result <- numeric(length(x))
  for (start in seq(1, length(x), by = capacity)) {
    ids <- seq.int(start, min(length(x), start + capacity - 1))
    kernel <- .np_quantile_shape_kernel(s, x[ids])
    result[ids] <- .np_quantile_inverse_rows(s, kernel, weights)$q
  }
  .np_quantile_regular(if (length(index)) result[index] else result, s)
}

# Apply exactly the same divided-difference operator to levels and Jacobian
# columns. Predictor and response are scaled before comparing the slacks.
.np_quantile_differences <- function(values, x, shapes) {
  delta <- diff(as.matrix(values))
  curvature <- if (any(shapes %in% c("convex", "concave"))) diff(delta / diff(x))
  do.call(rbind, lapply(shapes, switch, nondecreasing = delta, nonincreasing = -delta,
                       convex = curvature, concave = -curvature))
}

# Store realized bounds only. Refinement uses the same source and intersection
# rules as regression, including verification of resupplied functions.
.np_quantile_envelopes <- function(s, parts, lower, upper, bounds) {
  lower <- .np_shape_label_bound(lower, s$ordinal)
  upper <- .np_shape_label_bound(upper, s$ordinal)
  realized <- .np_shape_coordinator({
    specs <- .np_shape_bound_records(bounds, NULL, list(family = "npqreg", ordinal = s$ordinal))
    if (is.null(s$parts))
      list(bounds = list(lower = .np_shape_bounds(lower, parts, "lower"),
                         upper = .np_shape_bounds(upper, parts, "upper")),
           records = lapply(specs, .np_shape_realize, parts = parts))
    else list(bounds = .np_shape_extend_bounds(s, parts, lower, upper),
              records = .np_shape_extend_records(s$records, specs, parts))
  })
  s$parts <- c(s$parts, parts)
  s$bounds <- realized$bounds
  s$records <- realized$records
  s
}

.np_quantile_bands <- function(s) {
  if (is.null(s$parts)) return(list())
  orders <- unique(c(0L, vapply(s$records, "[[", integer(1L), "s")))
  bands <- lapply(orders, function(order) {
    initial <- if (!order) s$bounds else list(lower = list(), upper = list())
    env <- .np_shape_envelope(s$parts, .np_shape_collect(s$records, order, initial), order, s$ordinal)
    i <- is.finite(env$lower) | is.finite(env$upper)
    list(s = order, env = env[i, , drop = FALSE])
  })
  Filter(function(d) nrow(d$env) > 0L, bands)
}

# Apply one linear map to both levels and implicit derivatives. Only levels
# carry the affine endpoint offsets. Subtract in response units before scaling.
.np_quantile_restrictions <- function(values, nodes, shapes, spec, jacobian = FALSE) {
  values <- as.matrix(values)
  rows <- list()
  if (length(shapes)) {
    v <- if (jacobian) values else values - spec$origin
    v <- v / spec$scale
    for (grid in spec$grids)
      rows[[length(rows) + 1L]] <- .np_quantile_differences(v[grid$index, , drop = FALSE],
                                                            grid$x, shapes)
  }
  for (d in spec$bands) {
    v <- if (d$s) .np_shape_difference_rows(values, nodes, d$env$x, d$s) else
      values[match(d$env$x, nodes), , drop = FALSE]
    for (side in c("lower", "upper")) {
      b <- d$env[[side]]
      i <- which(is.finite(b))
      if (!length(i)) next
      gap <- v[i, , drop = FALSE]
      if (!jacobian) gap <- gap - b[i]
      rows[[length(rows) + 1L]] <- (if (side == "lower") gap else -gap) / spec$scale
    }
  }
  do.call(rbind, rows)
}

.np_quantile_inverse_fit <- function(parent, s, shapes, nodes, initial = NULL) {
  n <- length(s$x)
  selected <- nodes
  bands <- .np_quantile_bands(s)
  if (!length(shapes) && !length(bands))
    stop("no applicable ordered quantile bounds at the selected levels", call. = FALSE)
  nodes <- sort(unique(c(nodes, unlist(lapply(bands, function(d)
    .np_shape_stencil(d$env$x, d$s))))))
  m <- length(nodes)
  minimum <- if (any(shapes %in% c("convex", "concave"))) 3L else 2L
  if (length(shapes) && length(selected) < minimum)
    stop("too few distinct predictor coordinates for this shape", call. = FALSE)
  # Retain the actual comparisons at each refinement. The numerical
  # feasibility allowance on two short intervals need not hold on their union.
  grids <- if (length(shapes)) lapply(c(s$prior.grids, list(selected)), function(x)
    list(index = match(x, nodes), x = (x - x[1L]) / diff(range(x))))
  spec <- list(grids = grids, bands = bands, origin = min(s$y), scale = diff(range(s$y)))
  if (8 * (10 * as.double(m) * n + 8 * as.double(n)^2 +
           4 * (length(shapes) * length(grids) + 2 * length(bands)) * as.double(m) * as.double(n + m)) > .np_shape_byte_limit())
    stop("quantile optimization exceeds the dense shape memory limit", call. = FALSE)
  public <- as.double(predict(parent, exdat = .np_shape_frame(.np_shape_labels(nodes, s$ordinal), parent$bws$xnames)))
  .np_quantile_regular(public, s)
  # Ordered kernel rows are collective in npRmpi. Finish the evaluation
  # on all ranks before the coordinator enters the nonlinear optimizer.
  ordered.kernel <- if (!is.null(s$ordinal)) .np_quantile_shape_kernel(s, nodes)
  result <- .np_shape_coordinator({
    out <- .np_quantile_inverse_solve(s, shapes, nodes, initial, public, parent$fit.controls, ordered.kernel, spec)
    # Replay the reported levels in their original response and predictor units,
    # including when the optimizer used the reflected response.
    levels <- if (all(out$weights == 1)) public else if (is.null(ordered.kernel))
      .np_quantile_inverse_predict(s, nodes, out$weights) else
      .np_quantile_regular(.np_quantile_inverse_rows(s, ordered.kernel, out$weights)$q, s)
    out$certificate$min.slack <- min(.np_quantile_restrictions(levels, nodes, shapes, spec))
    if (out$certificate$min.slack < -out$certificate$tolerance)
      stop("reported quantile levels failed the shape check", call. = FALSE)
    out
  })
  .np_quantile_shape_object(parent, selected, setNames(result$weights, s$row.names),
    shapes, inverse = s, certificate = result$certificate)
}

.np_quantile_inverse_solve <- function(s, shapes, nodes, initial, public, controls, kernel, spec) {
  # Use the same numerical problem for a convex quantile and its reflected
  # concave dual: Q_tau(Y | x) = -Q_(1-tau)(-Y | x) at regular roots.
  if (!length(spec$bands) && "convex" %in% shapes && !("concave" %in% shapes) && (1 - s$tau) < 1) {
    dual <- c(convex = "concave", nondecreasing = "nonincreasing",
              nonincreasing = "nondecreasing")
    shapes <- unname(dual[shapes])
    s$y <- -s$y
    s$tau <- 1 - s$tau
    public <- -public
    spec$origin <- min(s$y)
  }
  k <- if (is.null(kernel)) .np_quantile_shape_kernel(s, nodes) else kernel
  scale <- diff(range(s$y))
  n <- length(s$x)
  unit <- rep.int(1, n)
  progress <- NULL
  last <- NULL
  cached <- NULL
  evaluate <- function(w) {
    if (!identical(w, last)) {
      if (!is.null(progress)) .np_progress_activity_step(progress, detail = "re-inverting the tilted distribution")
      r <- .np_quantile_inverse_rows(s, k, w, TRUE)
      cached <<- list(q = r$q, slack = as.double(.np_quantile_restrictions(r$q, nodes, shapes, spec)),
                      jac = .np_quantile_restrictions(r$jac, nodes, shapes, spec, TRUE))
      last <<- w
    }
    cached
  }
  baseline <- evaluate(unit)
  .np_quantile_regular(baseline$q, s)
  if (is.null(controls) || length(public) != length(nodes) || any(!is.finite(public)) ||
      any(abs(public - baseline$q) > controls$tol * scale + controls$small +
            64 * .Machine$double.eps * pmax(abs(public), scale)))
    stop("unit-weight inversion does not reproduce the fitted quantile within its inversion tolerance", call. = FALSE)
  tolerance <- 1e-8
  if (min(baseline$slack) >= -tolerance) {
    slack <- min(.np_quantile_restrictions(public, nodes, shapes, spec))
    if (slack < -tolerance)
      stop("refit npqreg with tighter tol and small to certify the unrestricted curve", call. = FALSE)
    return(list(weights = unit, certificate = list(tolerance = tolerance, stationarity = 0)))
  }
  if (!requireNamespace("nloptr", quietly = TRUE))
    stop("binding inverse-CDF quantile shapes require the suggested package 'nloptr'", call. = FALSE)
  progress <- .np_progress_activity_begin(NULL, "Shape constraints", "reweighting the conditional distribution")
  completed <- FALSE
  on.exit(.np_progress_activity_end(progress, completed), add = TRUE)
  # Add the most violated omitted inequality at each solve. Closely spaced
  # curvature constraints can have nearly parallel gradients. They need not
  # all enter the SQP subproblem, but every inequality enters the final check.
  w <- if (is.null(initial)) unit else unname(initial)
  r <- evaluate(w)
  selected <- which.min(r$slack)
  repeat {
    ans <- nloptr::nloptr(x0 = w, lb = numeric(n),
      eval_f = function(w) list(objective = sum((w - 1)^2)/2, gradient = w - 1),
      eval_g_eq = function(w) list(constraints = sum(w) - n, jacobian = matrix(1, 1L, n)),
      eval_g_ineq = function(w) {
        r <- evaluate(w)
        list(constraints = -r$slack[selected], jacobian = -r$jac[selected, , drop = FALSE])
      }, opts = list(algorithm = "NLOPT_LD_SLSQP", xtol_rel = 1e-12,
                     ftol_abs = 0, maxeval = 1000L,
                     tol_constraints_ineq = rep(1e-10, length(selected)), tol_constraints_eq = 1e-11))
    w <- as.double(ans$solution)
    r <- evaluate(w)
    worst <- which.min(r$slack)
    if (!ans$status %in% 1:4 || r$slack[worst] >= -tolerance || worst %in% selected) break
    selected <- c(selected, worst)
  }
  .np_quantile_regular(r$q, s)
  if (!ans$status %in% 1:4 || any(!is.finite(w) | w < 0) ||
      abs(sum(w) - n) > tolerance || min(r$slack) < -tolerance)
    stop("could not certify a feasible local inverse-CDF shape solution (solver status ",
         ans$status, ")", call. = FALSE)
  # Independently project the steepest descent direction onto the linearized
  # feasible directions at binding constraints, including zero-mass donors.
  identity <- diag(n)
  for (iteration in seq_len(9L)) {
    active <- r$jac[r$slack <= tolerance, , drop = FALSE]
    bounds <- which(w <= tolerance)
    cone <- rbind(rep.int(1, n), active, identity[bounds, , drop = FALSE])
    direction <- quadprog::solve.QP(identity, 1 - w, t(cone), numeric(nrow(cone)), meq = 1L)$solution
    stationarity <- sqrt(sum(direction^2)) / max(1, sqrt(sum((1 - w)^2)))
    if (is.finite(stationarity) && stationarity <= 1e-5) break
    if (iteration == 9L || !is.finite(stationarity))
      stop("inverse-CDF shape solution failed its local stationarity check", call. = FALSE)
    # A numerical optimizer can resolve the levels before it resolves
    # the weights. Polish the quadratic objective on the linearized feasible
    # set, then re-invert and check the actual constraints after each step.
    rows <- rbind(rep.int(1, n), r$jac, identity)
    rhs <- c(n - sum(w), -r$slack, -w)
    correction <- quadprog::solve.QP(identity, 1 - w, t(rows), rhs, meq = 1L)$solution
    w <- w + correction
    r <- evaluate(w)
    .np_quantile_regular(r$q, s)
    if (any(w < 0) || abs(sum(w) - n) > tolerance || min(r$slack) < -tolerance)
      stop("could not certify the polished inverse-CDF shape solution", call. = FALSE)
  }
  completed <- TRUE
  list(weights = w, certificate = list(tolerance = tolerance, stationarity = stationarity))
}
