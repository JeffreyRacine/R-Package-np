# The point estimator keeps the shape object's enforcement coordinates; the
# confidence set intersects the public simultaneous band on its own plot grid.
.np_shape_band_request <- function(dots, shape) {
  if (!identical(shape$family, "npreg") || !identical(shape$constraint, "concave") ||
      length(shape$derivatives) || any(is.finite(shape$nodes$lower) | is.finite(shape$nodes$upper)))
    stop("band.target='constrained' requires a concave npreg fit without additional restrictions", call. = FALSE)
  if (isTRUE(dots$gradients))
    stop("band.target='constrained' is available for regression levels only", call. = FALSE)
  required <- c(errors = "bootstrap", center = "bias-corrected", band = "simultaneous")
  for (key in names(required)) {
    if (key %in% names(dots) && !identical(dots[[key]], required[[key]]))
      stop(sprintf("band.target='constrained' requires %s='%s'", key, required[[key]]), call. = FALSE)
    dots[[key]] <- required[[key]]
  }
  if (!is.null(dots$bias.control) && !inherits(dots$bias.control, "np_bias_control"))
    stop("bias.control must be created by np_bias_control()", call. = FALSE)
  if ((!is.null(dots$interval) && !identical(dots$interval, "symmetric-sd")) ||
      identical(dots$bias.control$construction, "legacy") ||
      (!is.null(dots$bootstrap) && !identical(dots$bootstrap, "wild")))
    stop("band.target='constrained' requires the iterated corrected wild-bootstrap simultaneous band", call. = FALSE)
  dots
}

.np_shape_band_fit <- function(s, bws, spec, at) {
  nodes <- s$nodes$x
  grid <- .np_shape_frame(sort(unique(c(nodes, at))), names(s$x))
  n <- length(s$y)
  bytes <- 8 * (6 * as.double(n) * nrow(grid) + 5 * n * (1 + sum(lengths(s$comparison.grids))) +
                  3 * as.double(n)^2)
  if (identical(s$distance, "fits"))
    bytes <- bytes + 8 * (6 * as.double(n)^2 + 4 * n * length(s$reference.nodes))
  if (bytes > .np_shape_byte_limit())
    stop("corrected shape problem exceeds np.shape.max.bytes", call. = FALSE)
  rows <- NULL
  main <- !is.null(spec$main.capture) || !is.null(spec$local.inference)
  if (main || !is.null(spec$adaptation)) {
    fit <- .np_plot_regression_eval(bws, s$x, s$y, grid, need.bias.capture = TRUE)
    rows <- if (main) .np_bias_capture_prepare(spec, fit, grid, "mean")$rows else
      .np_bias_adaptation_capture(spec, fit, grid, "mean")
  }
  F <- matrix(NA_real_, nrow(grid), n)
  for (tile in .np_bias_target_blocks(nrow(grid), 1L)) {
    ii <- tile$grid
    map <- data.frame(row = seq_along(ii), target = "mean")
    F[ii, ] <- if (is.null(rows)) .np_bias_regression_rows(spec, grid[ii,,drop = FALSE], map)$W else
      rows(ii, map)$W
  }
  if (!all(is.finite(F))) stop("undefined corrected regression rows on the shape or plot grid", call. = FALSE)
  H <- F[match(nodes, grid[[1L]]), , drop = FALSE]
  A <- sweep(H, 2L, s$y, "*")
  scale <- .np_shape_scale(A, s$sample)
  reference <- if (identical(s$distance, "fits")) match(s$reference.nodes, nodes)
  groups <- if (length(s$comparison.grids)) s$comparison.grids else list(nodes)
  w <- rep(1, n)
  if (!.np_shape_solve(A, s$nodes, "concave", FALSE, scale = scale, groups = groups, candidate = w))
    w <- .np_shape_coordinator(.np_shape_solve(A, s$nodes, "concave", FALSE, reference = reference,
                                               scale = scale, groups = groups))$weights
  level <- drop(F %*% (s$y * w))
  saved <- .np_shape_certify(level[match(nodes,grid[[1L]])], s$nodes, "concave", NULL, scale, groups)
  if (abs(sum(w) - n) > 1e-9 * n || any(saved$slack < -saved$tolerance - saved$roundoff))
    stop("could not certify the corrected concave fit on its enforcement nodes", call. = FALSE)
  show <- sort(unique(at))
  env <- data.frame(x = show, lower = -Inf, upper = Inf)
  display <- .np_shape_slacks(level[match(show,grid[[1L]])], env, "concave", scale = scale)
  bad <- which(display$slack < -display$tolerance - display$roundoff)
  if (length(bad)) warning(sprintf(
    "bias-corrected fit violates concavity on the plot grid at %.16g; use npshaperefine(fit, grid = ...) to enforce this grid",
    display$x[bad[which.min(display$slack[bad])]]), call. = FALSE)
  index <- match(at, grid[[1L]])
  list(estimate = level[index], unrestricted = drop(F[index,,drop = FALSE] %*% s$y),
       weights = w, display = display)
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

.np_shape_band_finish <- function(value, fit) {
  p <- value$panels[[1L]]
  bands <- p$intervals
  x <- p$grid[[1L]][bands$row_id]
  corrected <- p$values$bias_corrected
  if (length(x) != length(fit$estimate) || any(bands$band != "simultaneous") ||
      !isTRUE(all.equal(fit$unrestricted, corrected, tolerance = 1e-8, check.attributes = FALSE)))
    stop("corrected shape rows disagree with the public regression plot", call. = FALSE)
  original <- bands
  if (any(bands$status != "available") || any(!is.finite(c(bands$lower, bands$upper)))) {
    state <- "unavailable"
    bands$lower[] <- bands$upper[] <- NA_real_
  } else {
    grid <- sort(unique(x))
    ix <- match(x, grid)
    low <- bands$lower[match(grid, x)]
    high <- bands$upper[match(grid, x)]
    if (anyDuplicated(x)) {
      low <- as.double(tapply(bands$lower, ix, max))
      high <- as.double(tapply(bands$upper, ix, min))
    }
    box <- if (any(low > high)) list(status = "empty", lower = rep(NA_real_,length(grid)),
                                     upper = rep(NA_real_,length(grid))) else .np_shape_concave_box(grid, low, high)
    state <- box$status
    bands$lower <- box$lower[ix]
    bands$upper <- box$upper[ix]
  }
  if (state != "available") warning(if (state == "empty") "The simultaneous band contains no concave curve on the plot grid." else
    "The unrestricted simultaneous band is unavailable on the full plot grid.", call. = FALSE)
  bands$status[] <- state
  p$intervals <- bands
  p$display$shape$corrected <- fit$estimate
  p$display$shape$interval_owner <- "constrained"
  label <- sprintf("%s%% simultaneous band for the concave mean", format(100*(1 - bands$alpha[1L]), trim = TRUE))
  p$display$shape$band_label <- if (state == "available") label else paste0(label, " (", state, ")")
  value$panels[[1L]] <- p
  value$request$band.target <- "constrained"
  value$diagnostics$shape$band <- list(status = state, unrestricted_intervals = original,
                                       corrected_weights = fit$weights, corrected_restrictions = fit$display)
  owner <- value$targets$inference_id[1L]
  meta <- value$inference[[owner]]
  meta$projection <- list(requested = "concave", applied = "concave", method = "grid-band intersection", status = state)
  meta$target <- "concave mean on plot grid"
  meta$components$simultaneous$status <- state
  value$inference[[owner]] <- meta
  value
}
