# For the fixed-direction wild bootstrap H is the evaluation operator and S
# is the training smoother. The finite-draw bias center is H M y, where
# M = 2 I - S - diag(mean multipliers)(I - S). Replay only the original
# innovations in bounded blocks. No bootstrap sample is fitted a second time.
.np_shape_wild_average <- function(n, B, wild) {
  draw <- switch(.np_plot_normalize_wild(wild),
    mammen = .np_mammen_draws,
    rademacher = .np_rademacher_draws
  )
  block <- max(1L, min(B, floor(8 * 1024^2 / (32 * n))))
  result <- numeric(n)
  start <- 1L
  while (start <= B) {
    size <- min(block, B - start + 1L)
    result <- result + rowSums(draw(n, size))
    start <- start + size
  }
  result / B
}

.np_shape_wild_rows <- function(H, S, innovation) {
  sweep(H, 2L, 2 - innovation, "*") - sweep(H, 2L, 1 - innovation, "*") %*% S
}

.np_shape_corrected_derivatives <- function(object, s, S, innovation) {
  lapply(names(s$derivatives), function(key) {
    env <- s$derivatives[[key]]
    order <- as.integer(key)
    rows <- .np_shape_derivative_matrix(object, s, env$x, order)
    list(s = order, env = env, A = sweep(.np_shape_wild_rows(rows, S, innovation), 2L, s$y, "*"))
  })
}

.np_shape_gradient_bounds <- function(s, locations, multiplier = 1) {
  limits <- s$derivatives[["1"]]
  grid <- sort(unique(c(locations, limits$x)))
  lower <- rep(-Inf, length(grid))
  upper <- rep(Inf, length(grid))
  if (nrow(as.data.frame(limits))) {
    j <- match(limits$x, grid)
    if (multiplier > 0) {
      lower[j] <- multiplier * limits$lower
      upper[j] <- multiplier * limits$upper
    } else if (multiplier < 0) {
      lower[j] <- multiplier * limits$upper
      upper[j] <- multiplier * limits$lower
    }
  }
  if (multiplier == 0) lower[] <- upper[] <- 0
  data.frame(x = grid, lower = lower, upper = upper)
}

.np_shape_response_projection <- function(H, s, derivatives = list()) {
  A <- sweep(H, 2L, s$y, "*")
  scale <- .np_shape_scale(A, s$sample)
  groups <- if (length(s$comparison.grids)) s$comparison.grids else list(s$nodes$x)
  reference <- if (identical(s$distance, "fits")) match(s$reference.nodes, s$nodes$x)
  w <- rep(1, length(s$y))
  if (!.np_shape_solve(A, s$nodes, s$constraint, FALSE, scale = scale, groups = groups, derivatives = derivatives, candidate = w)) {
    w <- .np_shape_coordinator(.np_shape_solve(A, s$nodes, s$constraint, FALSE,
      reference = reference, scale = scale, groups = groups, derivatives = derivatives
    ))$weights
  }
  saved <- .np_shape_certify(drop(A %*% w), s$nodes, s$constraint, NULL, scale, groups)
  for (d in derivatives) {
    saved <- rbind(saved, .np_shape_derivative_slacks(drop(d$A %*% w), d$env, d$s, scale))
  }
  if (abs(sum(w) - length(w)) > 1e-9 * length(w) || any(saved$slack < -saved$tolerance - saved$roundoff)) {
    stop("could not certify the corrected component on its enforcement nodes", call. = FALSE)
  }
  list(weights = w, restrictions = saved)
}

.np_shape_index_band <- function(value, object, s, wild, blocklen = NULL) {
  panel <- value$panels[[1L]]
  at <- panel$grid[[1L]]
  gradient <- isTRUE(value$request$gradients)
  n <- length(s$y)
  m <- length(at) + nrow(s$nodes)
  if (8 * (12 * as.double(n)^2 + 14 * as.double(n) * m + 6 * n * sum(lengths(s$comparison.grids))) >
    .np_shape_byte_limit()) {
    stop("corrected index projection exceeds np.shape.max.bytes", call. = FALSE)
  }
  derivatives <- list()
  if (!identical(value$request$bootstrap, "wild")) {
    pilot <- .np_with_seed(
      value$request$random_seed,
      .np_shape_univariate_pilot_rows(object, s, at, gradient, value$request, blocklen)
    )
    derivatives <- pilot$derivatives
    H <- pilot$nodes
    F <- pilot$evaluation
  } else {
    S <- .np_shape_matrix(object, s, s$sample)
    train <- data.frame(index = s$sample)
    fitted <- .np_plot_singleindex_training_mean_index(object$bws, train, s$y)
    if (!isTRUE(all.equal(drop(S %*% s$y), as.double(fitted), tolerance = 1e-8))) {
      stop("fixed-direction index rows do not reproduce the public training pilot", call. = FALSE)
    }
    v <- .np_with_seed(value$request$random_seed, .np_shape_wild_average(n, value$request$B, wild))
    derivatives <- .np_shape_corrected_derivatives(object, s, S, v)
    H <- .np_shape_wild_rows(.np_shape_matrix(object, s, s$nodes$x), S, v)
    rows <- .np_plot_singleindex_hat_matrix_index(object$bws, train, data.frame(index = at),
      s = as.integer(gradient)
    )
    F <- .np_shape_wild_rows(rows, S, v)
  }
  corrected <- .np_shape_response_projection(H, s, derivatives)
  estimate <- drop(F %*% (s$y * corrected$weights))
  unrestricted <- drop(F %*% s$y)
  ids <- unique(panel$values$target_id)
  if ((gradient && length(ids) != length(object$bws$beta)) || (!gradient && length(ids) != 1L)) {
    stop("index plot target identities disagree with its fitted direction", call. = FALSE)
  }
  panel$display$shape$corrected <- numeric(nrow(panel$values))
  original <- panel$intervals
  shapes <- s$constraint
  for (j in seq_along(ids)) {
    id <- ids[j]
    rows <- which(panel$values$target_id == id)
    coord <- panel$values$row_id[rows]
    beta <- if (gradient) as.double(object$bws$beta[j]) else 1
    if (!isTRUE(all.equal(beta * unrestricted[coord], panel$values$bias_corrected[rows],
      tolerance = 1e-8, check.attributes = FALSE
    ))) {
      stop("index correction operator disagrees with the public bias-corrected plot", call. = FALSE)
    }
    panel$display$shape$corrected[rows] <- beta * estimate[coord]
    limits <- list(shapes = shapes, nodes = s$nodes, cross = .np_shape_cross_request(s, gradient, beta))
    if (gradient) {
      inc <- if (beta >= 0) "nondecreasing" else "nonincreasing"
      dec <- if (beta >= 0) "nonincreasing" else "nondecreasing"
      limits$shapes <- c(if ("convex" %in% shapes) inc, if ("concave" %in% shapes) dec)
      limits$nodes <- .np_shape_gradient_bounds(s, at, beta)
      if (inc %in% shapes) limits$nodes$lower <- pmax(limits$nodes$lower, 0)
      if (dec %in% shapes) limits$nodes$upper <- pmin(limits$nodes$upper, 0)
    }
    owner <- value$targets$inference_id[match(id, value$targets$target_id)]
    sel <- which(original$target_id == id)
    for (scope in unique(original$band[sel])) {
      keep <- sel[original$band[sel] == scope]
      tab <- .np_shape_band_limits(original[keep, , drop = FALSE], at, limits)
      panel$intervals[keep, ] <- tab
      value$inference[[owner]]$components[[scope]]$status <- if (length(unique(tab$status)) == 1L) tab$status[1L] else "partial"
    }
    value$inference[[owner]]$projection <- list(
      method = "grid-band intersection",
      requested = shapes, applied = limits$shapes, target = id
    )
    value$inference[[owner]]$target <- if (gradient) "constrained index gradient" else "constrained index link"
  }
  scopes <- unique(panel$intervals$band)
  label <- if (gradient) "constrained index gradient" else "constrained index link"
  alpha <- 100 * (1 - value$request$alpha)
  panel$display$shape$interval_owner <- "constrained"
  panel$display$shape$band_labels <- stats::setNames(sprintf("%s%% %s band for the %s", alpha, scopes, label), scopes)
  panel$display$shape$band_label <- if (length(scopes) == 1L) {
    unname(panel$display$shape$band_labels)
  } else {
    sprintf("%s%% bands for the %s", alpha, label)
  }
  panel$display$shape$corrected_label <- paste("Bias-corrected", label)
  if (any(panel$intervals$status == "empty")) warning("The index confidence set is empty at the affected coordinates.", call. = FALSE)
  value$panels[[1L]] <- panel
  value$request$band.target <- "constrained"
  value$diagnostics$shape$band <- list(
    unrestricted_intervals = original,
    corrected_weights = corrected$weights, corrected_restrictions = corrected$restrictions
  )
  value
}
