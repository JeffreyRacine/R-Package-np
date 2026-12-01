.np_quantile_inverse_state <- function(object) {
  b <- object$bws
  if (!identical(b$type, "fixed") || !identical(b$regtype, "lc") ||
      !identical(b$cxkertype, "gaussian") || !identical(b$cykertype, "gaussian") ||
      !isTRUE(b$cxkerorder == 2) || !isTRUE(b$cykerorder == 2) ||
      !identical(b$cxkerbound, "none") || !identical(b$cykerbound, "none") ||
      length(b$xnames) != 1L || length(b$ynames) != 1L ||
      !isTRUE(b$xncon == 1L) || !isTRUE(b$yncon == 1L))
    stop("inverse-CDF shapes require fixed, unbounded, second-order Gaussian local-constant smoothing in one continuous predictor and response", call. = FALSE)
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
  list(x = as.double(x[[1L]]), y = as.double(y), hx = .npcdhat_physical_bandwidth(b, "x"),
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

.np_quantile_inverse_predict <- function(s, x, weights) {
  if (!length(x)) return(numeric())
  if (any(!is.finite(x))) stop("quantile evaluation coordinates must be finite", call. = FALSE)
  # Prediction reuses the fitted masses and requires no n by n solve.
  capacity <- floor(min(16 * 1024^2, .np_shape_byte_limit()) / (80 * length(weights)))
  if (capacity < 1) stop("quantile prediction exceeds the dense shape memory limit", call. = FALSE)
  result <- numeric(length(x))
  for (start in seq(1, length(x), by = capacity)) {
    ids <- seq.int(start, min(length(x), start + capacity - 1))
    kernel <- .np_conditional_gaussian_x_weights(s$x, x[ids], s$hx)
    result[ids] <- .np_quantile_inverse_rows(s, kernel, weights)$q
  }
  .np_quantile_regular(result, s)
}

# Apply exactly the same divided-difference operator to levels and Jacobian
# columns. Predictor and response are scaled before comparing the slacks.
.np_quantile_differences <- function(values, x, shapes) {
  delta <- diff(as.matrix(values))
  curvature <- if (any(shapes %in% c("convex", "concave"))) diff(delta / diff(x))
  do.call(rbind, lapply(shapes, switch, nondecreasing = delta, nonincreasing = -delta,
                       convex = curvature, concave = -curvature))
}

.np_quantile_inverse_fit <- function(parent, s, shapes, nodes, initial = NULL) {
  n <- length(s$x)
  m <- length(nodes)
  minimum <- if (any(shapes %in% c("convex", "concave"))) 3L else 2L
  if (m < minimum)
    stop("too few distinct predictor coordinates for this shape", call. = FALSE)
  if (8 * (10 * as.double(m) * n + 8 * as.double(n)^2 +
           4 * length(shapes) * m * as.double(n + m)) > .np_shape_byte_limit())
    stop("quantile optimization exceeds the dense shape memory limit", call. = FALSE)
  public <- as.double(predict(parent, exdat = .np_shape_frame(nodes, parent$bws$xnames)))
  .np_quantile_regular(public, s)
  result <- .np_shape_coordinator({
    out <- .np_quantile_inverse_solve(s, shapes, nodes, initial, public, parent$fit.controls)
    # Replay the reported levels in their original response and predictor units,
    # including when the optimizer used the reflected response.
    levels <- if (all(out$weights == 1)) public else .np_quantile_inverse_predict(s, nodes, out$weights)
    normalized <- (levels - min(s$y)) / diff(range(s$y))
    x <- (nodes - nodes[1L]) / diff(range(nodes))
    out$certificate$min.slack <- min(.np_quantile_differences(normalized, x, shapes))
    if (out$certificate$min.slack < -out$certificate$tolerance)
      stop("reported quantile levels failed the shape check", call. = FALSE)
    out
  })
  .np_quantile_shape_object(parent, nodes, setNames(result$weights, s$row.names),
    shapes, inverse = s, certificate = result$certificate)
}

.np_quantile_inverse_solve <- function(s, shapes, nodes, initial, public, controls) {
  # Use the same numerical problem for a convex quantile and its reflected
  # concave dual: Q_tau(Y | x) = -Q_(1-tau)(-Y | x) at regular roots.
  if ("convex" %in% shapes && !("concave" %in% shapes) && (1 - s$tau) < 1) {
    dual <- c(convex = "concave", nondecreasing = "nonincreasing",
              nonincreasing = "nondecreasing")
    shapes <- unname(dual[shapes])
    s$y <- -s$y
    s$tau <- 1 - s$tau
    public <- -public
  }
  k <- .np_conditional_gaussian_x_weights(s$x, nodes, s$hx)
  x <- (nodes - nodes[1L]) / diff(range(nodes))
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
      cached <<- list(q = r$q, slack = as.double(.np_quantile_differences((r$q - min(s$y)) / scale, x, shapes)),
                      jac = .np_quantile_differences(r$jac / scale, x, shapes))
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
    slack <- min(.np_quantile_differences((public - min(s$y)) / scale, x, shapes))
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
