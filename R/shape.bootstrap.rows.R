# Return the transpose action of the ordinary ranked moment solver. Solving
# its p moment directions in one call shares the factorization across all
# observations. No bootstrap response is fitted here.
.np_shape_univariate_lp_pilot <- function(bws, train, grid, gradient, regression = FALSE) {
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
  .np_shape_ranked_pilot(X, rhs, kw)
}

.np_shape_ranked_pilot <- function(X, rhs, kw) {
  p <- ncol(X)
  terms <- as.double(p) * (p + 1) / 2
  if (8 * (4 * nrow(X) * terms + length(kw) + length(rhs)) > .np_shape_byte_limit()) {
    stop("weighted pilot moments exceed np.shape.max.bytes", call. = FALSE)
  }
  pairs <- do.call(rbind, lapply(seq_len(p), function(j) cbind(j, j:p)))
  products <- X[, pairs[, 1L], drop = FALSE] * X[, pairs[, 2L], drop = FALSE]
  identity <- .np_inid_lp_design_identity(X)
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
    out <- matrix(0, ncol(kw), nrow(X))
    for (i in seq_len(ncol(kw))) {
      k <- kw[, i]
      coeff <- .np_inid_lp_batch_project(crossprod(counts, products * k), unit, rhs[i, ],
        mass,
        rank.bounds = .np_inid_lp_rank_bounds(k, p, counts, identity)
      )
      out[i, ] <- k * rowSums(X * (counts %*% coeff))
    }
    out
  }
  function(counts) {
    B <- ncol(counts)
    size <- max(1L, min(B, floor(.np_shape_byte_limit() / (32 * (p^2 + nrow(X) + terms)))))
    if (size >= B) {
      return(process(counts))
    }
    total <- matrix(0, nrow(rhs), nrow(X))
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
  if (enforce && (!lc || !identical(names(s$derivatives), "1")))
    stop("pairs or block derivative bounds require a local-constant corrected mean or link", call. = FALSE)
  curve <- function(b) {
    bw <- if (regression) b else .np_indexhat_rbw(b, train)
    .np_shape_curve_rows(bw, s$sample, bounds$x, 1L)
  }
  at.bounds <- match(bounds$x, grid)
  pilot.curve <- if (enforce) curve(pilot)
  lp <- if (!lc) .np_shape_univariate_lp_pilot(pilot, train, grid, FALSE, regression)
  lp.slope <- if (!lc && gradient) .np_shape_univariate_lp_pilot(pilot, train, grid, TRUE, regression)
  H <- if (lc) rows(pilot, 0L)
  derivative <- if (lc && gradient) rows(pilot, 1L)
  size <- max(1L, min(B, floor(8 * 1024^2 / (32 * (n + length(grid))))))
  reduce <- function(counts) {
    if (!lc) {
      levels <- lp(counts)
      slopes <- if (gradient) lp.slope(counts)
    } else {
      inverse <- .np_bootstrap_ratio(1, H %*% counts, "index pilot response rows")
      factors <- tcrossprod(inverse, counts)
      levels <- H * factors
      slopes <- if (gradient) derivative * factors - H * tcrossprod((derivative %*% counts) * inverse^2, counts)
    }
    tangent <- if (enforce) {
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
