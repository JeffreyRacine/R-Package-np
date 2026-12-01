# The point estimator keeps the shape object's enforcement coordinates; the
# confidence set intersects the public simultaneous band on its own plot grid.
.np_shape_band_request <- function(dots, shape) {
  if (!identical(shape$family, "npreg"))
    stop("band.target='constrained' requires a shape-constrained npreg fit", call. = FALSE)
  if (length(shape$derivatives) && ((length(shape$constraint) && any(names(shape$derivatives) != "1")) || !identical(dots$bias.control$construction,"legacy")))
    stop("the corrected level operator does not supply derivative-bound rows", call. = FALSE)
  if (!"errors" %in% names(dots) && (!identical(shape$constraint, "concave") ||
      isTRUE(dots$gradients) || any(is.finite(shape$nodes$lower) | is.finite(shape$nodes$upper))))
    stop("specify errors='asymptotic' or errors='bootstrap' for this constrained target", call. = FALSE)
  defaults <- c(errors = "bootstrap", center = "bias-corrected", band = "simultaneous")
  if (identical(dots$interval, "normal-sd")) defaults["band"] <- "pointwise"
  for (key in setdiff(names(defaults), names(dots))) dots[[key]] <- defaults[[key]]
  if (!identical(dots$center, "bias-corrected") ||
      !isTRUE(dots$errors %in% c("bootstrap", "asymptotic")))
    stop("constrained regression confidence bands require bias-corrected bootstrap or asymptotic errors", call. = FALSE)
  if (!is.null(dots$bias.control) && !inherits(dots$bias.control, "np_bias_control"))
    stop("bias.control must be created by np_bias_control()", call. = FALSE)
  dots
}

.np_shape_band_fit <- function(s, bws, spec, at, gradient = FALSE) {
  nodes <- s$nodes$x
  grid <- .np_shape_frame(sort(unique(c(nodes, at))), names(s$x))
  n <- length(s$y)
  bytes <- 8 * (6 * as.double(n) * nrow(grid) + 5 * n * (1 + sum(lengths(s$comparison.grids))) +
                  3 * as.double(n)^2)
  if (identical(s$distance, "fits"))
    bytes <- bytes + 8 * (6 * as.double(n)^2 + 4 * n * length(s$reference.nodes))
  if (bytes > .np_shape_byte_limit())
    stop("corrected shape problem exceeds np.shape.max.bytes", call. = FALSE)
  targets <- if (gradient) c("mean", "d1") else "mean"
  rows <- NULL
  main <- !is.null(spec$main.capture) || !is.null(spec$local.inference)
  if (main || !is.null(spec$adaptation)) {
    fit <- .np_plot_regression_eval(bws, s$x, s$y, grid, gradients = gradient, need.bias.capture = TRUE)
    rows <- if (main) .np_bias_capture_prepare(spec, fit, grid, targets)$rows else
      .np_bias_adaptation_capture(spec, fit, grid, targets)
  }
  operator <- function(target) {
    f <- matrix(NA_real_, nrow(grid), n)
    for (tile in .np_bias_target_blocks(nrow(grid), 1L)) {
      ii <- tile$grid
      map <- data.frame(row = seq_along(ii), target = target)
      f[ii, ] <- if (is.null(rows)) .np_bias_regression_rows(spec, grid[ii,,drop = FALSE], map)$W else
        rows(ii, map)$W
    }
    if (!all(is.finite(f))) stop("undefined corrected regression rows on the shape or plot grid", call. = FALSE)
    f
  }
  F <- operator("mean")
  .np_shape_regression_project(s,grid,at,F,if (gradient) function() operator("d1"))
}

.np_shape_regression_project <- function(s, grid, at, F, slope = NULL, derivatives = list()) {
  nodes <- s$nodes$x
  n <- length(s$y)
  gradient <- !is.null(slope)
  H <- F[match(nodes, grid[[1L]]), , drop = FALSE]
  A <- sweep(H, 2L, s$y, "*")
  scale <- .np_shape_scale(A, s$sample)
  reference <- if (identical(s$distance, "fits")) match(s$reference.nodes, nodes)
  groups <- if (length(s$comparison.grids)) s$comparison.grids else list(nodes)
  shapes <- s$constraint
  w <- rep(1, n)
  if (!.np_shape_solve(A, s$nodes, shapes, FALSE, scale = scale, groups = groups, derivatives=derivatives, candidate = w))
    w <- .np_shape_coordinator(.np_shape_solve(A, s$nodes, shapes, FALSE, reference = reference,
                                               scale = scale, groups = groups, derivatives=derivatives))$weights
  level <- drop(F %*% (s$y * w))
  saved <- .np_shape_certify(level[match(nodes,grid[[1L]])], s$nodes, shapes, NULL, scale, groups)
  for (d in derivatives) saved <- rbind(saved,.np_shape_derivative_slacks(drop(d$A %*% w),d$env,d$s,scale))
  if (abs(sum(w) - n) > 1e-9 * n || any(saved$slack < -saved$tolerance - saved$roundoff))
    stop("could not certify the corrected fit on its shape enforcement nodes", call. = FALSE)
  show <- sort(unique(at))
  match.node <- match(show, nodes)
  env <- data.frame(x = show, lower = -Inf, upper = Inf)
  known <- !is.na(match.node)
  env[known, c("lower","upper")] <- s$nodes[match.node[known], c("lower","upper"), drop = FALSE]
  display <- .np_shape_slacks(level[match(show,grid[[1L]])], env, shapes, scale = scale)
  bad <- which(display$slack < -display$tolerance - display$roundoff)
  if (length(bad)) warning(sprintf(
    "bias-corrected fit violates %s on the plot grid at %.16g; use npshaperefine(fit, grid = ...) to enforce this grid",
    display$type[bad[1L]], display$x[bad[which.min(display$slack[bad])]]), call. = FALSE)
  index <- match(at, grid[[1L]])
  target.shapes <- shapes
  target.nodes <- s$nodes
  if (gradient) {
    # Project the level first. Evaluate its ordinary corrected derivative with
    # the very same observation weights. These are separate target operators.
    F <- slope()
    level <- drop(F %*% (s$y * w))
    target.shapes <- c(if ("convex" %in% shapes) "nondecreasing",
                       if ("concave" %in% shapes) "nonincreasing")
    target.nodes <- .np_shape_gradient_bounds(s,show)
    if ("nondecreasing" %in% shapes) target.nodes$lower <- pmax(target.nodes$lower,0)
    if ("nonincreasing" %in% shapes) target.nodes$upper <- pmin(target.nodes$upper,0)
  }
  list(estimate = level[index], unrestricted = drop(F[index,,drop = FALSE] %*% s$y),
       weights = w, display = display, shapes = target.shapes, nodes = target.nodes,
       restrictions = shapes, gradient = gradient, cross = .np_shape_cross_request(s, gradient), enforcement = if(length(derivatives)) saved)
}

# Least concave majorant of the lower bounds. Each upper bound also caps every
# chord through it from a lower bound on one side to a candidate on the other.
.np_shape_concave_box <- function(x, lower, upper) {
  n <- length(x)
  if (n < 3L) return(list(lower = lower, upper = upper, status = "available"))
  hull <- integer(n)
  top <- 0L
  for (i in seq_len(n)) {
    while (top >= 2L) {
      a <- hull[top - 1L]
      b <- hull[top]
      if ((lower[b] - lower[a]) / (x[b] - x[a]) >
          (lower[i] - lower[b]) / (x[i] - x[b])) break
      top <- top - 1L
    }
    top <- top + 1L
    hull[top] <- i
  }
  hull <- hull[seq_len(top)]
  lo <- lower
  hi <- upper
  for (h in seq_len(top - 1L)) {
    a <- hull[h]
    b <- hull[h + 1L]
    if (b == a + 1L) next
    k <- seq.int(a + 1L, b - 1L)
    dx <- x[b] - x[a]
    rise <- (lower[b] - lower[a]) * (x[k] - x[a])
    if (any(rise > (upper[k] - lower[a]) * dx))
      return(list(lower = rep(NA_real_, n), upper = rep(NA_real_, n), status = "empty"))
    lo[k] <- pmin(upper[k], pmax(lower[k], lower[a] + rise / dx))
  }
  for (k in seq.int(2L, n - 1L)) {
    left <- seq_len(k - 1L)
    right <- seq.int(k + 1L, n)
    slope <- min((upper[k] - lower[left]) / (x[k] - x[left]))
    hi[right] <- pmin(hi[right], upper[k] + (x[right] - x[k]) * slope)
    slope <- max((lower[right] - upper[k]) / (x[right] - x[k]))
    hi[left] <- pmin(hi[left], upper[k] + (x[left] - x[k]) * slope)
  }
  list(lower = lo, upper = pmax(lo, hi), status = "available")
}

# On a finite ordered grid a concave extension exists exactly when the upper
# bounds dominate all chords of finite lower bounds. Guard unbounded auxiliary
# coordinates explicitly. They arise from saved restrictions off the plot grid.
.np_shape_curvature_box <- function(x, lower, upper) {
  n <- length(x)
  if (n < 3L || all(is.finite(lower) & is.finite(upper)))
    return(.np_shape_concave_box(x, lower, upper))
  low <- lower
  high <- upper
  for (k in seq.int(2L, n - 1L)) {
    left <- seq_len(k - 1L)
    right <- seq.int(k + 1L, n)
    a <- left[is.finite(lower[left])]
    b <- right[is.finite(lower[right])]
    if (length(a) && length(b)) {
      # Each lower chord supplies a lower bound at k. A concave majorant
      # computed once below supplies the same extrema in linear space.
      if (is.finite(upper[k]) &&
          max((lower[b] - upper[k]) / (x[b] - x[k])) >
          min((upper[k] - lower[a]) / (x[k] - x[a])))
        return(list(status = "empty"))
    }
    if (is.finite(upper[k]) && length(a))
      high[right] <- pmin(high[right], upper[k] + (x[right] - x[k]) *
                            min((upper[k] - lower[a]) / (x[k] - x[a])))
    if (is.finite(upper[k]) && length(b))
      high[left] <- pmin(high[left], upper[k] + (x[left] - x[k]) *
                           max((lower[b] - upper[k]) / (x[b] - x[k])))
  }
  anchors <- which(is.finite(lower))
  if (length(anchors) >= 2L) {
    hull <- integer(length(anchors))
    top <- 0L
    for (i in anchors) {
      while (top >= 2L) {
        a <- hull[top - 1L]
        b <- hull[top]
        if ((lower[b] - lower[a]) / (x[b] - x[a]) >
            (lower[i] - lower[b]) / (x[i] - x[b])) break
        top <- top - 1L
      }
      top <- top + 1L
      hull[top] <- i
    }
    hull <- hull[seq_len(top)]
    inside <- seq.int(hull[1L], hull[top])
    low[inside] <- stats::approx(x[hull], lower[hull], xout = x[inside])$y
  }
  list(status = "available", lower = low, upper = high)
}

.np_shape_level_box <- function(x, lower, upper, shapes) {
  increasing <- "nondecreasing" %in% shapes
  decreasing <- "nonincreasing" %in% shapes
  if (increasing) {
    lower <- cummax(lower)
    upper <- rev(cummin(rev(upper)))
  }
  if (decreasing) {
    lower <- rev(cummax(rev(lower)))
    upper <- cummin(upper)
  }
  if (any(lower > upper)) return(list(status = "empty"))
  convex <- "convex" %in% shapes
  concave <- "concave" %in% shapes
  if (convex && concave && length(x) > 1L) {
    # Both curvature signs impose an affine line. Every lower/upper pair
    # bounds its slope. These restrictions give the extrapolation extrema.
    slope.lo <- if (increasing) 0 else -Inf
    slope.hi <- if (decreasing) 0 else Inf
    for (j in seq_len(length(x) - 1L)) {
      k <- seq.int(j + 1L, length(x))
      dx <- x[k] - x[j]
      slope.lo <- max(slope.lo, (lower[k] - upper[j]) / dx)
      slope.hi <- min(slope.hi, (upper[k] - lower[j]) / dx)
    }
    if (slope.lo > slope.hi) return(list(status = "empty"))
    extrapolate <- function(lo, hi) {
      out <- lo
      for (j in which(is.finite(lo))) {
        dx <- x - x[j]
        if (is.finite(hi[1L])) out[dx > 0] <- pmax(out[dx > 0], lo[j] + dx[dx > 0] * hi[1L])
        if (is.finite(hi[2L])) out[dx < 0] <- pmax(out[dx < 0], lo[j] + dx[dx < 0] * hi[2L])
      }
      out
    }
    lo <- .np_shape_curvature_box(x, lower, upper)
    hi <- .np_shape_curvature_box(x, -upper, -lower)
    if (lo$status == "empty" || hi$status == "empty") return(list(status = "empty"))
    return(list(status = "available", lower = extrapolate(lo$lower, c(slope.lo,slope.hi)),
                upper = -extrapolate(hi$lower, c(-slope.hi,-slope.lo))))
  }
  if (concave) return(.np_shape_curvature_box(x, lower, upper))
  if (convex) {
    box <- .np_shape_curvature_box(x, -upper, -lower)
    if (box$status == "empty") return(box)
    return(list(status = box$status, lower = -box$upper, upper = -box$lower))
  }
  list(status = "available", lower = lower, upper = upper)
}

.np_shape_band_limits <- function(bands, at, fit) {
  if (!is.null(fit$cross))
    return(.np_shape_cross_limits(bands, at, fit$cross))
  scope <- unique(bands$band)
  marginal <- identical(scope, "pointwise")
  finite <- bands$status == "available" & is.finite(bands$lower) & is.finite(bands$upper)
  if (identical(scope, "simultaneous") && !all(finite)) {
    bands$status[] <- "unavailable"
    bands$lower[] <- bands$upper[] <- NA_real_
    return(bands)
  }
  bounds <- fit$nodes
  bounds <- bounds[is.finite(bounds$lower) | is.finite(bounds$upper), , drop = FALSE]
  if (marginal && !nrow(bounds)) return(bands)
  x <- at[bands$row_id]
  grid <- sort(unique(c(x, bounds$x)))
  index <- match(x, grid)
  lower <- rep(-Inf, length(grid))
  upper <- rep(Inf, length(grid))
  saved <- match(bounds$x, grid)
  lower[saved] <- bounds$lower
  upper[saved] <- bounds$upper
  if (!marginal) {
    for (j in which(finite)) {
      k <- index[j]
      lower[k] <- max(lower[k], bands$lower[j])
      upper[k] <- min(upper[k], bands$upper[j])
    }
  }
  box <- .np_shape_level_box(grid, lower, upper, fit$shapes)
  if (box$status == "empty") {
    bands$status[finite] <- "empty"
  } else {
    bands$lower[finite] <- pmax(bands$lower[finite], box$lower[index[finite]])
    bands$upper[finite] <- pmin(bands$upper[finite], box$upper[index[finite]])
    empty <- finite & bands$lower > bands$upper
    bands$status[empty] <- "empty"
  }
  empty <- bands$status == "empty"
  bands$lower[empty] <- bands$upper[empty] <- NA_real_
  bands
}

.np_shape_band_finish <- function(value, fit) {
  p <- value$panels[[1L]]
  original <- p$intervals
  at <- p$grid[[1L]]
  if (length(at) != length(fit$estimate) ||
      !isTRUE(all.equal(fit$unrestricted, p$values$bias_corrected, tolerance = 1e-8, check.attributes = FALSE)))
    stop("corrected shape rows disagree with the public regression plot", call. = FALSE)
  scopes <- unique(original$band)
  status <- function(states) if (length(unique(states)) == 1L) states[1L] else "partial"
  shape.name <- if (length(fit$restrictions)) paste(fit$restrictions, collapse = " and ") else "bounded"
  quantity <- if (isTRUE(fit$gradient)) paste("gradient of the", shape.name, "mean") else paste(shape.name, "mean")
  title <- function(scope) sprintf("%s%% %s band for the %s",
    format(100 * (1 - original$alpha[1L]), trim = TRUE), scope, quantity)
  labels <- stats::setNames(character(length(scopes)), scopes)
  owner <- value$targets$inference_id[1L]
  meta <- value$inference[[owner]]
  for (scope in scopes) {
    rows <- which(original$band == scope)
    part <- .np_shape_band_limits(original[rows,,drop = FALSE], at, fit)
    p$intervals[rows,] <- part
    state <- status(part$status)
    labels[scope] <- if (state == "available") title(scope) else paste0(title(scope), " (", state, ")")
    if (any(part$status == "empty"))
      warning(sprintf("The %s band contains no %s curve at the affected coordinates.", scope, shape.name), call. = FALSE)
    if (state == "unavailable")
      warning(sprintf("The unrestricted %s band is unavailable on the full plot grid.", scope), call. = FALSE)
    meta$components[[scope]]$status <- state
  }
  state <- status(p$intervals$status)
  p$display$shape$corrected <- fit$estimate
  p$display$shape$interval_owner <- "constrained"
  p$display$shape$band_label <- if (length(labels) == 1L) unname(labels) else
    sprintf("%s%% bands for the %s", format(100 * (1-original$alpha[1L]), trim=TRUE), quantity)
  p$display$shape$band_labels <- labels
  p$display$shape$corrected_label <- paste("Bias-corrected", shape.name, if (isTRUE(fit$gradient)) "gradient" else "fit")
  value$panels[[1L]] <- p
  value$request$band.target <- "constrained"
  value$diagnostics$shape$band <- list(status = state, unrestricted_intervals = original,
                                      corrected_weights = fit$weights, corrected_restrictions = fit$display)
  if (length(fit$enforcement)) value$diagnostics$shape$band$corrected_enforcement <- fit$enforcement
  meta$projection <- list(requested = fit$restrictions, applied = fit$shapes, method = "grid-band intersection", status = state)
  meta$target <- paste(quantity, "on plot grid")
  value$inference[[owner]] <- meta
  value
}

# Legacy fixed-bandwidth bootstrap uses the original finite-draw correction.
.np_shape_regression_legacy <- function(value, object, s, supplied) {
  at <- value$panels[[1L]]$grid[[1L]]
  grid <- .np_shape_frame(sort(unique(c(s$nodes$x,at))),names(s$x))
  req <- value$request
  gradient <- isTRUE(req$gradients)
  n <- length(s$y)
  if (8 * (12 * as.double(n)^2 + 16 * as.double(n) * nrow(grid)) > .np_shape_byte_limit())
    stop("corrected regression rows exceed np.shape.max.bytes",call.=FALSE)
  derivatives <- list()
  if (identical(req$bootstrap,"wild")) {
    rows <- function(at, order) .npreghat_complete(object$bws, txdat=s$x, exdat=at, s=order, output="matrix")
    S <- rows(s$x,0L)
    wild <- supplied$boot.control$wild
    if (is.null(wild)) wild <- "mammen"
    v <- .np_with_seed(req$random_seed,.np_shape_wild_average(n,req$B,wild))
    derivatives <- .np_shape_corrected_derivatives(object,s,S,v)
    F <- .np_shape_wild_rows(rows(grid,0L),S,v)
    slope <- if (gradient) function() .np_shape_wild_rows(rows(grid,1L),S,v)
  } else {
    if (!identical(object$bws$type,"fixed"))
      stop("legacy pairs and block shape correction requires a fixed bandwidth",call.=FALSE)
    pilot <- .np_with_seed(req$random_seed,
      .np_shape_univariate_pilot_rows(object, s, grid[[1L]], gradient, req, supplied$boot.control$blocklen))
    derivatives <- pilot$derivatives
    F <- pilot$level
    slope <- if (gradient) function() pilot$evaluation
  }
  .np_shape_band_finish(value,.np_shape_regression_project(s,grid,at,F,slope,derivatives))
}
