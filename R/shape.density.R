# Signed first differences on a grid containing the specified peak.
.np_shape_mode_sign <- function(x, mode) ifelse(x[-1L] <= mode, 1, -1)

# With u_i = (X_i - origin)/h and posterior component probabilities
# proportional to w_i K_h(x-X_i), h^2 (log f_w)'' = Var(u | x) - 1.
# Kernel log ratios remove the common tail exponent before exponentiation.
.np_shape_log_geometry <- function(sample, x, h) {
  h <- as.double(h)
  if (length(h) != 1L || !is.finite(h) || h <= 0)
    stop("log-concavity requires a finite positive bandwidth", call. = FALSE)
  origin <- min(sample) / 2 + max(sample) / 2
  u <- (sample - origin) / h
  t <- (x - origin) / h
  if (any(!is.finite(t)) || any(!is.finite(u^2)))
    stop("log-curvature exceeds the numerical coordinate range", call. = FALSE)
  logk <- matrix(0, length(x), length(u))
  limits <- range(u)
  for (i in seq_along(x)) {
    pivot <- if (t[i] <= limits[1L]) limits[1L] else if (t[i] >= limits[2L]) limits[2L] else
      u[which.min(abs(t[i] - u))]
    logk[i, ] <- (u - pivot) * (t[i] - (u + pivot) / 2)
    logk[i, ] <- logk[i, ] - max(logk[i, ])
  }
  if (anyNA(logk) || any(logk == Inf))
    stop("Gaussian log-kernel ratios could not be certified", call. = FALSE)
  list(x = x, u = u, logk = logk)
}

.np_shape_log_moments <- function(g, w) {
  use <- which(w > 0)
  u <- g$u[use]
  logp <- sweep(g$logk[, use, drop = FALSE], 2L, log(w[use]), "+")
  peak <- apply(logp, 1L, max)
  if (any(!is.finite(peak)))
    stop("weighted log-curvature exceeds the numerical range", call. = FALSE)
  p <- exp(logp - peak)
  p <- p / rowSums(p)
  mean <- drop(p %*% u)
  deviation <- sweep(matrix(u, nrow(p), length(u), byrow = TRUE), 1L, mean)
  list(mean = mean, variance = rowSums(p * deviation^2))
}

.np_shape_log_diagnostics <- function(g, w) {
  v <- .np_shape_log_moments(g, w)$variance
  data.frame(type = "log-concave", x = g$x, slack = 1 - v, tolerance =  .np_shape_relative, roundoff = 128*.Machine$double.eps)
}

# Convexity of each distance gives a supporting plane at w. Subtract the
# constraint multipliers and minimize the residual linear function over the
# simplex. This is a lower bound even for numerically imperfect multipliers.
.np_shape_log_bound <- function(w, M, target, y, B, mass = NULL) {
  delta <- w - 1
  gradient <- delta
  if (!is.null(B))
    gradient <- drop(crossprod(B, B %*% delta)) + sqrt(.Machine$double.eps) * delta
  value <- .np_shape_loss(w, B)
  residual <- gradient - drop(crossprod(M, y))
  correction <- sum(y * (target - drop(M %*% w))) +
    (if (is.null(mass)) length(w) * min(residual) else min(residual / mass)) - sum(residual * w)
  component <- abs(gradient) + drop(crossprod(abs(M), abs(y)))
  scale <- abs(value) + sum(abs(y * target)) +
    (if (is.null(mass)) length(w) * max(component) else max(component / mass))
  rounding <- 8 * .Machine$double.eps * max(dim(M)) * scale
  lower <- value + correction - rounding
  if (!is.finite(lower)) lower <- 0  # every admissible distance is nonnegative
  list(weights = w, value = value, lower = max(0, lower))
}

# For a posterior mean in [a,b], m^2 <= (a+b)m-ab. Thus the exact
# variance restriction implies E[(u-a)(u-b)] <= 1. All three relaxation
# rows become linear in the original weights after multiplying by sum(w K).
.np_shape_log_rows <- function(g, k, region) {
  idx <- which(region[, 1L] > min(g$u) | region[, 2L] < max(g$u))
  C <- matrix(0, 3L * length(idx), length(g$u))
  for (j in seq_along(idx)) {
    i <- idx[j]
    left <- g$u - region[i, 1L]
    right <- region[i, 2L] - g$u
    C[3L * j - 2:0, ] <- rbind(left, right, (1 + .np_shape_relative) + left * right) *
      rep(k[i, ], each = 3L)
  }
  if (nrow(C)) {
    scale <- apply(abs(C), 1L, max)
    C <- C / ifelse(scale > 0, scale, 1)
  }
  C
}

# With two distinct centres the single mixing proportion identifies the whole
# curve. Equal multipliers within each tied group minimize the weight penalty.
# Work in log odds to resolve mixtures very close to either simplex vertex.
.np_shape_log_two <- function(g, M, target, neq, B) {
  right <- g$u == max(g$u)
  n <- length(right)
  n.right <- sum(right)
  left.value <- n * rowMeans(M[, !right, drop = FALSE])
  right.value <- n * rowMeans(M[, right, drop = FALSE])
  lo <- -Inf
  hi <- Inf
  empty <- function()
    stop(structure(simpleError("joint log-concavity restrictions are numerically infeasible on the supplied nodes"),
                   class = c("np_shape_empty_region", "error", "condition")))
  for (i in seq_along(target)) {
    target.i <- target[i]
    a <- left.value[i]
    b <- right.value[i]
    tol <- 32 * .Machine$double.eps * max(abs(a), abs(b), abs(target.i), .Machine$double.xmin)
    if (abs(a - target.i) <= tol) a <- target.i
    if (abs(b - target.i) <= tol) b <- target.i
    fixed <- i <= neq
    if (a == b) {
      if (target.i > a || (fixed && target.i != a)) empty()
      next
    }
    if (target.i > max(a, b) || (fixed && target.i < min(a, b))) empty()
    if (!fixed && target.i <= min(a, b)) next
    odds <- log(abs(target.i - a)) - log(abs(b - target.i))
    if (fixed || b > a) lo <- max(lo, odds)
    if (fixed || b < a) hi <- min(hi, odds)
  }
  # Equalities and Gaussian log odds can reach a common endpoint through
  # different floating-point expressions. Preserve isolated feasible points.
  touching <- function(a, b)
    is.finite(a) & is.finite(b) & abs(a - b) <= 64 * .Machine$double.eps * pmax(1, abs(a), abs(b))
  if (lo > hi) {
    if (!touching(lo, hi)) empty()
    lo <- hi <- lo / 2 + hi / 2
  }
  gap <- diff(range(g$u))
  # For posterior right mass q the standardized variance is gap^2 q(1-q).
  # Each node excludes one OPEN interval in the prior log odds.
  left.ends <- right.ends <- numeric()
  if (gap > 2*sqrt(1 + .np_shape_relative)) {
    shift <- g$logk[, which(right)[1L]] - g$logk[, which(!right)[1L]]
    if (any(!is.finite(shift)))
      stop("log-odds range could not be certified for the two-centre mixture", call. = FALSE)
    radius <- 2 * acosh(gap / (2*sqrt(1 + .np_shape_relative)))
    idx <- order(-shift)
    left.ends <- -shift[idx] - radius
    right.ends <- -shift[idx] + radius
  }
  initial <- log(n.right) - log(n - n.right)
  # A closest feasible point is the original mass or an interval endpoint.
  # Merging strictly overlapping holes preserves isolated feasible endpoints.
  starts <- ends <- numeric(length(left.ends))
  j <- 0L
  for (i in seq_along(left.ends)) {
    if (j && left.ends[i] < ends[j] && !touching(left.ends[i], ends[j])) {
      ends[j] <- max(ends[j], right.ends[i])
    } else {
      j <- j + 1L
      starts[j] <- left.ends[i]
      ends[j] <- right.ends[i]
    }
  }
  lower <- pmax(lo, c(-Inf, ends[seq_len(j)]))
  upper <- pmin(hi, c(starts[seq_len(j)], Inf))
  contact <- lower > upper & touching(lower, upper)
  lower[contact] <- upper[contact] <- lower[contact] / 2 + upper[contact] / 2
  ok <- lower <= upper
  if (!any(ok)) empty()
  odds <- pmin(upper[ok], pmax(lower[ok], initial))
  # The loss is proportional to the squared mass displacement. Compare on
  # the probability scale, then use both logistic tails to build the weights.
  costs <- abs(stats::plogis(odds) - n.right / n)
  winner <- odds[which.min(costs)]
  w <- ifelse(right, n * stats::plogis(winner) / n.right, n * stats::plogis(-winner) / (n - n.right))
  value <- .np_shape_loss(w, B)
  list(weights = w, certificate = list(method = "two-centre intervals", regions = sum(ok),
       lower = value, upper = value, tolerance = 0))
}

.np_shape_loss <- function(w, B) {
  delta <- w - 1
  if (is.null(B)) return(sum(delta^2) / 2)
  (sum((B %*% delta)^2) + sqrt(.Machine$double.eps) * sum(delta^2)) / 2
}

.np_shape_log_solve <- function(g, M, target, neq, labels, B, mass = NULL, limit = getOption("np.shape.log.max.nodes", 4096L)) {
  if (!is.numeric(limit) || length(limit) != 1L || !is.finite(limit) ||
      limit < 1 || limit > .Machine$integer.max || limit != floor(limit))
    stop("np.shape.log.max.nodes must be a positive integer", call. = FALSE)
  if (!is.null(g$probability)) {
    A <- g$probability
    occupied <- which(rowSums(A) > 0)
    if (any(diff(occupied) > 1L))
      return(.np_shape_mass_blocks(A, occupied, M, target, neq, labels, B, mass, limit))
    root <- cbind(rep(0, nrow(A) - 2L), rep(1, nrow(A) - 2L))
    return(.np_shape_log_search(M, target, neq, labels, B, mass, limit, root,
      function(region) .np_shape_mass_rows(A, region),
      function(w, region) .np_shape_mass_split(drop(A %*% w), region),
      "ordered probability subdivision", tangent = function(w) .np_shape_mass_tangent(A, w)))
  }
  u <- sort(unique(g$u))
  if (length(u) == 2L) {
    if (!is.null(mass)) return(.np_shape_slice_two(g, M, target, neq, B, mass))
    return(.np_shape_log_two(g, M, target, neq, B))
  }
  if (!is.null(mass)) {
    g$logk <- sweep(g$logk, 2L, log(mass), "+")
    g$logk <- g$logk - apply(g$logk, 1L, max)
  }
  k <- exp(g$logk)
  if (any(k < .Machine$double.xmin))
    stop("relative kernel weights underflow in the log-concavity search; joint optimality could not be certified",
         call. = FALSE)
  m <- length(g$x)
  root <- cbind(rep(min(u), m), rep(max(u), m))
  split <- function(w, region) {
    moments <- .np_shape_log_moments(g, w)
    i <- which.max(moments$variance)
    if (moments$variance[i] <= 1 + .np_shape_relative) return(NULL)
    # Between adjacent donors a,b, E[(u-a)(u-b)] >= 0. If a gap
    # exceeds two bandwidths, exclude the analytically impossible means.
    center <- moments$mean[i]
    j <- findInterval(center, u)
    middle <- mean(region[i, ])
    cut <- rep(middle, 2L)
    if (j > 0L && j < length(u)) {
      gap <- u[j + 1L] - u[j]
      if (gap > 2*sqrt(1 + .np_shape_relative)) {
        threshold <- 2*sqrt(1 + .np_shape_relative)
        offset <- 2*(1 + .np_shape_relative) / (gap + sqrt(gap - threshold) * sqrt(gap + threshold))
        hole <- c(u[j] + offset, u[j + 1L] - offset)
        if (hole[1L] < center && center < hole[2L]) cut <- hole
      }
    }
    list(i = i, cut = cut)
  }
  .np_shape_log_search(M, target, neq, labels, B, mass, limit, root,
    function(region) .np_shape_log_rows(g, k, region), split,
    "posterior mean subdivision", g$u)
}

.np_shape_log_search <- function(M, target, neq, labels, B, mass, limit, root,
                                 relaxation, split, method, centers = NULL, tangent = NULL) {
  project <- function(extra) {
    nr <- nrow(extra)
    tryCatch(if (!is.null(mass)) .np_shape_slice_relax(M, target, neq, B, mass, extra, numeric(nr)) else
      .np_shape_project(rbind(M, extra), c(target, numeric(nr)), neq,
                        c(labels, rep("log-concavity relaxation", nr)), B, TRUE, dual = TRUE),
      error = identity)
  }
  # Store only the changed interval per child. Siblings share their prior path.
  queue <- list(list(path = NULL, lower = 0))
  unresolved <- Inf
  visited <- 0L
  best <- bound <- Inf
  best.w <- NULL
  tolerance <- function(value) 1e-12 + 1e-8 * value
  # Each single-centre Gaussian is log-concave everywhere. Feasible vertices
  # provide upper bounds while the relaxations certify the selected optimum.
  for (center in sort(unique(centers))) {
    take <- centers == center
    w <- if (is.null(mass)) length(take) * take / sum(take) else take / sum(mass[take])
    residual <- drop(M %*% w) - target
    if (all(residual >= 0) && all(residual[seq_len(neq)] == 0)) {
      value <- .np_shape_loss(w, B)
      if (value < best) {
        best <- value
        best.w <- w
      }
    }
  }
  progress <- .np_progress_begin("Density log-concavity search")
  on.exit(if (!is.null(progress)) .np_progress_abort(progress), add = TRUE)
  while (length(queue)) {
    if (visited >= limit)
      stop("log-concavity search limit reached; joint optimality could not be certified (np.shape.log.max.nodes)",
           call. = FALSE)
    visited <- visited + 1L
    if (progress$enabled)
      progress <- .np_progress_step(progress, detail = sprintf("region %d, %d pending", visited, length(queue)))
    top <- which.min(vapply(queue, "[[", numeric(1L), "lower"))
    box <- queue[[top]]
    queue[[top]] <- NULL
    if (is.finite(best) && box$lower >= best - tolerance(best)) {
      bound <- min(bound, box$lower)
      next
    }
    region <- root
    path <- box$path
    while (!is.null(path)) {
      i <- path$node
      region[i, 1L] <- max(region[i, 1L], path$lo)
      region[i, 2L] <- min(region[i, 2L], path$hi)
      path <- path$parent
    }
    ans <- project(relaxation(region))
    if (inherits(ans, "np_shape_empty_region")) next
    if (inherits(ans, "error")) {
      if (!inherits(ans, "np_shape_unresolved_region")) stop(ans)
      unresolved <- min(unresolved, box$lower)
      next
    }
    ans$lower <- max(box$lower, ans$lower)
    if (is.finite(best) && ans$lower >= best - tolerance(best)) {
      bound <- min(bound, ans$lower)
      next
    }
    # Refine exact linear equalities on the positive mixture support before
    # evaluating the nonlinear upper bound. Keep the relaxation lower bound.
    if (neq > 1L) {
      positive <- ans$weights > 0
      E <- M[seq_len(neq),positive,drop=FALSE]
      f <- qr(t(E),tol=1e-12)
      ix <- f$pivot[seq_len(f$rank)]
      f <- qr(t(E[ix,,drop=FALSE]),LAPACK=TRUE)
      residual <- target[ix] - drop(E[ix,,drop=FALSE] %*% ans$weights[positive])
      change <- forwardsolve(t(qr.R(f)),residual[f$pivot])
      trial <- ans$weights
      trial[positive] <- trial[positive]+drop(qr.Q(f) %*% change)
      if (all(trial >= 0) && all(drop(M %*% trial)-target >=
          -64*.Machine$double.eps*pmax(1,abs(target),drop(abs(M) %*% trial)))) {
        ans$weights <- trial
        ans$value <- .np_shape_loss(trial,B)
      }
    }
    branch <- split(ans$weights, region)
    if (is.null(branch)) {
      if (ans$value < best) {
        best <- ans$value
        best.w <- ans$weights
      }
      bound <- min(bound, ans$lower)
      next
    }
    if (!is.null(tangent)) {
      inner <- tangent(ans$weights)
      if (!is.null(inner)) {
        trial <- project(inner)
        if (inherits(trial, "error") &&
            !inherits(trial, c("np_shape_empty_region", "np_shape_unresolved_region"))) stop(trial)
        if (!inherits(trial, "error") && trial$value < best) {
          w <- trial$weights
          residual <- drop(M %*% w) - target
          residual[seq_len(neq)] <- -abs(residual[seq_len(neq)])
          rounding <- 64 * .Machine$double.eps * pmax(1, abs(target), drop(abs(M) %*% w))
          if (all(w >= 0) && all(residual >= -rounding) && is.null(split(w, region))) {
            best <- trial$value
            best.w <- w
          }
        }
      }
      if (is.finite(best) && ans$lower >= best - tolerance(best)) {
        bound <- min(bound, ans$lower)
        next
      }
    }
    i <- branch$i
    cut <- branch$cut
    if (cut[1L] >= region[i, 2L] || cut[2L] <= region[i, 1L]) {
      unresolved <- min(unresolved, ans$lower)
      next
    }
    # Lower means enter the queue first for deterministic ordering of ties.
    if (cut[1L] >= region[i, 1L]) {
      child <- list(node = i, lo = region[i, 1L], hi = cut[1L], parent = box$path)
      queue[[length(queue) + 1L]] <- list(path = child, lower = ans$lower)
    }
    if (cut[2L] <= region[i, 2L]) {
      child <- list(node = i, lo = cut[2L], hi = region[i, 2L], parent = box$path)
      queue[[length(queue) + 1L]] <- list(path = child, lower = ans$lower)
    }
  }
  bound <- min(bound, unresolved)
  if ((is.finite(best) && !is.finite(bound)) ||
      (is.finite(bound) && (!is.finite(best) || best - bound > tolerance(best))))
    stop("joint log-concavity optimum could not be certified at the numerical tolerance", call. = FALSE)
  if (is.null(best.w))
    stop(structure(simpleError("joint log-concavity restrictions are numerically infeasible on the supplied nodes"),
                   regions = visited, class = c("np_shape_empty_region", "error", "condition")))
  .np_progress_end(progress, detail = sprintf("%d regions", visited))
  progress <- NULL
  list(weights = best.w, certificate = list(method = method, regions = visited,
       lower = min(best, bound), upper = best, tolerance = tolerance(best)))
}

.np_shape_log_separate <- function(M, target, neq) {
  # Phase I has a strictly feasible point for every finite system: one common
  # slack relaxes the normalized rows. Its dual weights propose a separator.
  # Verify that separator over the original simplex before discarding a box.
  n <- ncol(M)
  E <- seq_len(neq)
  C <- rbind(M, -M[E, , drop = FALSE])
  b <- c(target, -target[E])
  scale <- pmax(apply(abs(C), 1L, max), abs(b) / n, .Machine$double.xmin)
  C <- C / scale
  b <- b / scale
  rows <- rbind(cbind(C, 1), c(numeric(n), 1))
  D <- diag(c(rep(1e-12 / n^2, n), 1))
  phase <- tryCatch(quadprog::solve.QP(D, c(numeric(n), -1), t(rows),
                                       c(b, 0)), error = function(e) NULL)
  if (is.null(phase)) return(FALSE)
  y <- pmax(0, head(phase$Lagrangian, nrow(C)))
  upper <- n * max(drop(crossprod(C, y)))
  lower <- sum(b * y)
  scale <- sum(abs(b * y)) + n * max(drop(crossprod(abs(C), y)))
  is.finite(scale) && lower - upper > max(128, 8 * nrow(C)) * .Machine$double.eps * scale
}

# Every unit-weight second-order Gaussian mixture lies between zero and the
# kernel peak, whatever its finite sample. Scalar bounds containing this range
# leave the estimator unchanged for every draw of the ordinary sampling law.
.np_shape_density_band_identity <- function(s, bws) {
  if (length(s$constraint) || !length(s$bounds) || !all(s$weights == 1)) return(FALSE)
  scalar <- function(b) all(vapply(c(b$lower, b$upper),
    function(r) r$kind %in% c("absent", "scalar"), logical(1)))
  if (!scalar(s$bounds) || !all(vapply(s$envelopes, scalar, logical(1)))) return(FALSE)
  h <- .np_physical_bandwidth(bws)
  if (any(s$nodes$lower > 0 | s$nodes$upper < stats::dnorm(0) / h)) return(FALSE)
  # Extrema of the Gaussian derivatives occur at +-1 for the slope,
  # and at zero and +-sqrt(3) for the curvature.
  for (order in names(s$derivatives)) {
    d <- s$derivatives[[order]]
    limits <- switch(order,
      "1" = c(-1, 1) * stats::dnorm(1) / h^2,
      "2" = c(-stats::dnorm(0), 2 * stats::dnorm(sqrt(3))) / h^3)
    if (is.null(limits) || any(d$lower > limits[1L] | d$upper < limits[2L])) return(FALSE)
  }
  TRUE
}

# For a joint coverage family one impossible coordinate makes the entire
# intersection empty. Pointwise families have a separate ID for each row.
.np_shape_density_limits <- function(tab, x, nodes) {
  if (any(tab$status == "display_only"))
    stop("density confidence bands require a calibrated parent interval", call. = FALSE)
  at <- match(x[tab$row_id], nodes$x)
  available <- tab$status == "available"
  # A joint set requires a calibrated interval at every coordinate. Keep
  # diagnostic-only endpoints in the verbatim parent table for inspection.
  missing <- !available | is.na(tab$lower) | is.na(tab$upper)
  if (any(missing)) {
    affected <- tab$family_id %in% tab$family_id[missing]
    tab$status[available & affected] <- "unavailable"
    tab$lower[affected] <- tab$upper[affected] <- NA_real_
    available <- available & !affected
  }
  saved <- available & !is.na(at)
  tab$lower[available] <- pmax(0, tab$lower[available])
  tab$lower[saved] <- pmax(tab$lower[saved], nodes$lower[at[saved]])
  tab$upper[saved] <- pmin(tab$upper[saved], nodes$upper[at[saved]])
  empty <- which(available & tab$lower > tab$upper)
  if (length(empty)) {
    rows <- tab$family_id %in% tab$family_id[empty]
    tab$status[rows] <- "empty"
    tab$lower[rows] <- tab$upper[rows] <- NA_real_
    warning("The density confidence set is empty for the affected coverage families.", call. = FALSE)
  }
  tab
}

.np_shape_density_variability <- function(value, nodes = NULL) {
  original <- value$panels[[1L]]$intervals
  corrected <- !is.null(nodes)
  center <- if (corrected) "bias-corrected" else "estimate"
  if (!nrow(original) || !identical(value$request$center, center))
    stop("the ordinary density plot must supply the requested intervals", call. = FALSE)
  method <- "Gaussian density bounds inactive for every sample at the fitted bandwidth"
  owner <- value$targets$inference_id[1L]
  if (corrected) {
    panel <- value$panels[[1L]]
    tab <- .np_shape_density_limits(original, panel$grid[[1L]], nodes)
    value$panels[[1L]]$intervals <- tab
    meta <- value$inference[[owner]]
    status <- function(states) if (length(unique(states)) == 1L) states[1L] else "partial"
    state <- status(tab$status)
    for (scope in unique(tab$band))
      meta$components[[scope]]$status <- status(tab$status[tab$band == scope])
    method <- "Nonnegative density on the plot grid with level bounds at matching saved coordinates"
    coordinates <- unique(panel$grid[[1L]])
    meta$projection <- list(method = method, status = state,
      grid_size = length(coordinates), matched_nodes = sum(coordinates %in% nodes$x))
    meta$target <- "population density"
    value$inference[[owner]] <- meta
  } else {
    value$inference[[owner]]$projection$method <- method
  }
  display <- value$panels[[1L]]$display$shape
  scopes <- unique(original$band)
  level <- 100 * (1 - value$request$alpha)
  display$interval_owner <- "constrained"
  target <- if (corrected) "nonnegative population density" else "constrained density"
  display$band_labels <- stats::setNames(sprintf("%s%% %s band for the %s", level, scopes, target), scopes)
  display$band_label <- if (length(scopes) == 1L) unname(display$band_labels) else
    sprintf("%s%% bands for the %s", level, target)
  if (corrected) {
    if (any(nodes$lower > 0 | is.finite(nodes$upper))) {
      suffix <- sprintf(" (additional bounds at %d of %d plot coordinates)",
                        meta$projection$matched_nodes, meta$projection$grid_size)
      display$band_labels[] <- paste0(display$band_labels, suffix)
      display$band_label <- paste0(display$band_label, suffix)
    }
    for (scope in scopes) {
      condition <- meta$components[[scope]]$status
      if (condition %in% c("diagnostic_only", "unavailable")) {
        display$band_labels[scope] <- sprintf("%s density limits unavailable", scope)
      } else if (condition != "available")
        display$band_labels[scope] <- sprintf("%s (%s)", display$band_labels[scope], condition)
    }
    if (length(scopes) == 1L) display$band_label <- unname(display$band_labels)
    else if (state %in% c("diagnostic_only", "unavailable")) display$band_label <- "Density limits unavailable"
    else if (state != "available") display$band_label <- sprintf("%s (%s)", display$band_label, state)
  }
  value$panels[[1L]]$display$shape <- display
  value$request$band.target <- "constrained"
  value$diagnostics$shape$band <- list(unrestricted_intervals = original,
    method = method)
  if (corrected) value$diagnostics$shape$band$status <- state
  value
}
