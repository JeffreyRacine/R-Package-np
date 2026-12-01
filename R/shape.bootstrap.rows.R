# Return the transpose action of the ordinary ranked moment solver. Solving
# its p moment directions in one call shares the factorization across all
# observations. No bootstrap response is fitted here.
.np_shape_univariate_lp_pilot <- function(bws, train, grid, gradient, regression = FALSE, slope.nodes = integer()) {
  spec <- if (regression) {
    npValidatedConditionalRegSpec(bws, where = "corrected response rows", ncon.field = "ncon")
  } else {
    .npindex_resolve_spec(bws, where = "corrected index response rows")
  }
  basis <- list(
    xdat = train, degree = spec$degree.engine, basis = spec$basis.engine,
    bernstein.basis = spec$bernstein.basis.engine
  )
  X <- as.matrix(do.call(W.lp, basis))
  evaluate <- .np_shape_frame(grid, names(train))
  rhs <- as.matrix(do.call(W.lp, c(basis, list(exdat = evaluate, gradient.vec = if (gradient) 1L))))
  kw <- if (gradient || regression) {
    rbw <- if (regression) bws else .np_indexhat_rbw(bws, train)
    npksum(
      txdat = train, exdat = evaluate, bws = rbw, return.kernel.weights = TRUE,
      bandwidth.divide = FALSE, .np.internal.bandwidth.divide.weights = FALSE, leave.one.out = FALSE
    )$kw
  } else {
    .np_kernel_weights_direct(.np_indexhat_kbw(bws, train),
      txdat = train, exdat = evaluate,
      bandwidth.divide = TRUE, kernel.pow = 1
    )
  }
  dim(kw) <- c(nrow(X), length(grid))
  tangent <- NULL
  if (length(slope.nodes)) {
    if (ncol(X) != 2L)
      stop("count-bootstrap slope bounds are available only for a degree-one local-polynomial pilot", call. = FALSE)
    rbw <- if (regression) bws else .np_indexhat_rbw(bws, train)
    dk <- .np_shape_gaussian_pilot_dk(rbw, train[[1L]], grid, kw, slope.nodes)
    drhs <- do.call(W.lp, c(basis, list(exdat = evaluate[slope.nodes,, drop = FALSE], gradient.vec = 1L)))
    tangent <- list(nodes = slope.nodes, dk = dk, rhs = as.matrix(drhs))
  }
  .np_shape_ranked_pilot(X, rhs, kw, tangent)
}

.np_shape_gaussian_pilot_dk <- function(bw, train, grid, kw, nodes) {
  if (!identical(bw$type, "fixed") || !identical(bw$ckertype, "gaussian") ||
      bw$ckerorder != 2L || !identical(bw$ckerbound, "none"))
    stop("count-bootstrap slope bounds require a fixed unbounded Gaussian pilot", call. = FALSE)
  if (8 * (length(kw) + 8 * as.double(length(train)) * length(nodes)) > .np_shape_byte_limit())
    stop("moving pilot kernel rows exceed np.shape.max.bytes", call. = FALSE)
  h <- as.double(.np_physical_bandwidth(bw))
  u <- outer(train, grid[nodes], "-") / h
  k <- kw[, nodes, drop = FALSE]
  expected <- exp(-u^2 / 2)
  normalize <- function(x) sweep(x, 2L, colSums(x), "/")
  difference <- normalize(k) - normalize(expected)
  if (any(!is.finite(difference)) || max(abs(difference)) > 1e-12)
    stop("ranked pilot kernel rows do not reproduce the moving Gaussian level", call. = FALSE)
  dk <- matrix(0, nrow(k), ncol(k))
  keep <- k != 0
  dk[keep] <- k[keep] * u[keep] / h
  dk
}

.np_shape_ll_pilot_slope <- function(X, counts, k, dk, rhs, drhs, coeff, donor, ridge.steps) {
  # Freeze the affine change of basis at this node. This avoids making the
  # derivative admission depend on the origin or units of the predictor.
  if (any(ridge.steps != 0L) || any(X[, 1L] != 1))
    stop("moving pilot slope requires an unregularized two-column intercept design", call. = FALSE)
  origin <- X[which.max(k), 2L]
  distance <- X[, 2L] - origin
  width <- sqrt(sum(k * distance^2) / sum(k))
  if (!is.finite(width) || width <= 0)
    stop("moving pilot slope requires distinct represented design values", call. = FALSE)
  z <- distance / width
  Z <- cbind(1, z)
  products <- cbind(1, z, z^2)
  gram <- crossprod(counts, products * k)
  scale <- pmax(abs(gram[, 1L]) + abs(gram[, 2L]), abs(gram[, 2L]) + abs(gram[, 3L]))
  g <- gram / scale
  det <- g[, 1L] * g[, 3L] - g[, 2L]^2
  if (any(!is.finite(det) | det <= sqrt(.Machine$double.eps)))
    stop("moving pilot slope requires a well-conditioned unregularized solve in every draw", call. = FALSE)
  solve2 <- function(a, b)
    cbind(g[, 3L] * a - g[, 2L] * b, g[, 1L] * b - g[, 2L] * a) / (scale * det)
  v <- solve2(rhs[1L], (rhs[2L] - origin * rhs[1L]) / width)
  incumbent <- cbind(coeff[, 1L] + origin * coeff[, 2L], width * coeff[, 2L])
  if (any(!is.finite(incumbent)) || any(abs(v - incumbent) > 1e-8 * pmax(abs(v[, 1L]), abs(v[, 2L]))))
    stop("centered pilot slope does not reproduce the selected level solve. Center and rescale the predictor before refitting.", call. = FALSE)
  # For the selected level solve G v = e, solve G v' = e' - G' v.
  dg <- crossprod(counts, products * dk)
  dv <- solve2(drhs[1L] - dg[, 1L] * v[, 1L] - dg[, 2L] * v[, 2L],
               (drhs[2L] - origin * drhs[1L]) / width - dg[, 2L] * v[, 1L] - dg[, 3L] * v[, 2L])
  dk * donor + k * rowSums(Z * (counts %*% dv))
}

.np_shape_ranked_pilot <- function(X, rhs, kw, tangent = NULL) {
  p <- ncol(X)
  terms <- as.double(p) * (p + 1) / 2
  if (8 * (4 * nrow(X) * terms + length(kw) + length(rhs)) > .np_shape_byte_limit()) {
    stop("weighted pilot moments exceed np.shape.max.bytes", call. = FALSE)
  }
  pairs <- do.call(rbind, lapply(seq_len(p), function(j) cbind(j, j:p)))
  products <- X[, pairs[, 1L], drop = FALSE] * X[, pairs[, 2L], drop = FALSE]
  identity <- .np_inid_lp_design_identity(X)
  count <- ncol(kw) + length(tangent$nodes)
  which.tangent <- match(seq_len(ncol(kw)), tangent$nodes)
  process <- function(counts) {
    B <- ncol(counts)
    # Each unit right-hand side recovers one coefficient of the linear map
    # from the weighted response moments to the evaluation functional.
    unit <- lapply(seq_len(p), function(j) {
      z <- matrix(0, B, p)
      z[, j] <- 1
      z
    })
    mass <- .np_inid_lp_represented_mass(counts)
    out <- matrix(0, count, nrow(X))
    for (i in seq_len(ncol(kw))) {
      k <- kw[, i]
      j <- which.tangent[i]
      gram <- crossprod(counts, products * k)
      sol <- .np_inid_lp_batch_project(gram, unit, rhs[i, ], mass,
        diagnostics = !is.na(j), rank.bounds = .np_inid_lp_rank_bounds(k, p, counts, identity))
      coeff <- if (is.na(j)) sol else sol$values
      donor <- rowSums(X * (counts %*% coeff))
      out[i, ] <- k * donor
      if (!is.na(j)) {
        out[ncol(kw) + j, ] <- .np_shape_ll_pilot_slope(X, counts, k, tangent$dk[, j],
          rhs[i, ], tangent$rhs[j, ], coeff, donor, sol$ridge_steps)
      }
    }
    out
  }
  function(counts) {
    B <- ncol(counts)
    size <- max(1L, min(B, floor(.np_shape_byte_limit() / (32 * (p^2 + nrow(X) + terms)))))
    if (size >= B) {
      return(process(counts))
    }
    total <- matrix(0, count, nrow(X))
    for (first in seq.int(1L, B, by = size)) {
      j <- first:min(B, first + size - 1L)
      total <- total + process(counts[, j, drop = FALSE])
    }
    total
  }
}
# Ordered multinomial or block counts. The first pass consumes the ordinary
# bootstrap. The second pass is its independent oversmoothed calibration.
.np_shape_univariate_pilot_rows <- function(object, s, at, gradient, request, blocklen) {
  n <- length(s$y)
  B <- request$B
  law <- request$bootstrap
  block <- law %in% c("fixed", "geom")
  if (block && is.null(blocklen)) blocklen <- b.star(s$x, round = TRUE)[1L, 1L]
  bounds <- s$derivatives[["1"]]
  grid <- sort(unique(c(s$nodes$x, at, bounds$x)))
  train <- data.frame(index = s$sample)
  regression <- identical(s$family, "npreg")
  if (regression) names(train) <- names(s$x)
  pilot <- if (regression) {
    .np_plot_oversmooth_regression_bws(object$bws)
  } else {
    .np_plot_oversmooth_sibandwidth_bws(object$bws)
  }
  rows <- if (regression) {
    function(b, order) {
      .npreghat_complete(b, txdat = train, exdat = .np_shape_frame(grid, names(train)), s = order, output = "matrix")
    }
  } else {
    function(b, order) .np_plot_singleindex_hat_matrix_index(b, train, data.frame(index = grid), s = order)
  }
  spec <- if (regression) {
    npValidatedConditionalRegSpec(pilot, where = "shape pilot", ncon.field = "ncon")
  } else {
    .npindex_resolve_spec(pilot, where = "index correction")
  }
  lc <- npIsCanonicalLp0Spec(spec, 1L)
  enforce <- length(s$derivatives) > 0L
  if (enforce && !identical(names(s$derivatives), "1"))
    stop("pairs or block derivative bounds require first-order bounds on the corrected mean or link", call. = FALSE)
  curve <- function(b) {
    bw <- if (regression) b else .np_indexhat_rbw(b, train)
    .np_shape_curve_rows(bw, s$sample, bounds$x, 1L)
  }
  at.bounds <- match(bounds$x, grid)
  pilot.curve <- if (enforce && lc) curve(pilot)
  lp <- if (!lc) .np_shape_univariate_lp_pilot(pilot, train, grid, FALSE, regression, at.bounds)
  lp.slope <- if (!lc && gradient) .np_shape_univariate_lp_pilot(pilot, train, grid, TRUE, regression)
  H <- if (lc) rows(pilot, 0L)
  derivative <- if (lc && gradient) rows(pilot, 1L)
  size <- max(1L, min(B, floor(8 * 1024^2 / (32 * (n + length(grid))))))
  reduce <- function(counts) {
    if (!lc) {
      evaluated <- lp(counts)
      levels <- if (enforce) evaluated[seq_along(grid), , drop = FALSE] else evaluated
      slopes <- if (gradient) lp.slope(counts)
    } else {
      inverse <- .np_bootstrap_ratio(1, H %*% counts, "index pilot response rows")
      factors <- tcrossprod(inverse, counts)
      levels <- H * factors
      slopes <- if (gradient) derivative * factors - H * tcrossprod((derivative %*% counts) * inverse^2, counts)
    }
    tangent <- if (enforce && !lc) evaluated[length(grid) + seq_along(at.bounds), , drop = FALSE] else if (enforce) {
      # Differentiate H_i c_i / sum(H_j c_j) at the saved location.
      inv <- inverse[at.bounds, , drop = FALSE]
      pilot.curve * factors[at.bounds, , drop = FALSE] -
        H[at.bounds, , drop = FALSE] * tcrossprod((pilot.curve %*% counts) * inv^2, counts)
    }
    rbind(levels, slopes, tangent)
  }
  result <- .np_shape_sum_pilot_counts(n, B, law, blocklen, size, reduce, length(grid) * (1L + gradient) + length(at.bounds))
  level <- result[seq_along(grid), , drop = FALSE]
  slope <- if (gradient) result[length(grid) + seq_along(grid), , drop = FALSE]
  level <- 2 * rows(object$bws, 0L) - level / B
  derivatives <- if (enforce) {
    fitted <- 2 * curve(object$bws) - result[length(grid) * (1L + gradient) + seq_along(at.bounds), , drop = FALSE] / B
    list(list(s = 1L, env = bounds, A = sweep(fitted, 2L, s$y, "*")))
  } else list()
  list(
    derivatives = derivatives, nodes = level[match(s$nodes$x, grid), , drop = FALSE], level = level[match(at, grid), , drop = FALSE], evaluation =
      if (gradient) {
        (2 * rows(object$bws, 1L) - slope / B)[match(at, grid), , drop = FALSE]
      } else {
        level[match(at, grid), , drop = FALSE]
      }
  )
}


.np_shape_sum_pilot_counts <- function(n, B, law, blocklen, size, reduce, rows) {
  .npRmpi_bootstrap_fanout_enabled(n = n, B = B, chunk.size = size, what = "corrected response rows")
  workers <- max(1L, .npRmpi_bootstrap_worker_count(comm = 1L))
  if (8 * as.double(rows) * n * (3 + workers) > .np_shape_byte_limit()) {
    stop("distributed corrected response rows exceed np.shape.max.bytes", call. = FALSE)
  }
  total <- matrix(0, rows, n)
  drawer <- if (law %in% c("fixed", "geom")) {
    .np_block_counts_drawer(n, B, blocklen, law)
  } else {
    function(start, stop) .np_inid_counts_matrix(n, stop - start + 1L)
  }
  progress <- .np_plot_bootstrap_progress_begin(total = 2 * as.double(B), label = "Accumulating corrected response rows")
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  for (pass in 1:2) {
    for (first in seq.int(1L, B, by = size)) {
      last <- min(B, first + size - 1L)
      counts <- drawer(first, last)
      if (pass == 2L) {
        pieces <- min(workers, ncol(counts))
        group <- as.integer((seq_len(ncol(counts)) - 1) * pieces / ncol(counts)) + 1L
        chunks <- lapply(split(seq_len(ncol(counts)), group), function(j) {
          list(start = j[1L], bsz = 1L, counts = counts[, j, drop = FALSE])
        })
        # MPI transport may draw identifiers. The next panel and block must
        # start at the state immediately after generating the parent counts.
        attr(chunks, "rng_final_state") <- get(".Random.seed", envir = .GlobalEnv)
        parts <- .npRmpi_bootstrap_run_fanout(chunks, .np_shape_pilot_worker,
          ncol.out = length(total),
          what = "corrected response rows", profile.where = "mpi.applyLB:shape-response-rows",
          progress.label = "Reducing corrected response rows", master_local_chunk = FALSE,
          required.bindings = list(.np_shape_pilot_worker = .np_shape_pilot_worker), reduce = reduce
        )
        total <- total + matrix(colSums(parts), rows, n)
      }
      progress <- .np_plot_progress_tick(progress, (pass - 1) * as.double(B) + last)
    }
  }
  total
}

.np_shape_pilot_worker <- function(task, reduce) matrix(as.double(reduce(task$counts)), nrow = 1L)
