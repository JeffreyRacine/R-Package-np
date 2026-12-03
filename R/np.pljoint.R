# Li and Racine (2007), criterion following (7.15).
.np_pljoint_invalid <- function(reason) {
  stop(errorCondition(paste("joint CV:", reason), class = "np_pljoint_invalid",
                      call = NULL, reason = reason))
}

.np_pljoint_data <- function(x, y, z) {
  x <- toFrame(x)
  z <- toFrame(z)
  .np_require_numeric_response(y, "joint CV", "ydat")
  .np_require_paired_rows(x, y, "xdat", "ydat")
  .np_require_paired_rows(x, z, "xdat", "zdat")
  if (!ncol(x) || !ncol(z)) stop("joint CV requires linear and smoothing variables")
  valid <- function(v) (is.numeric(v) || is.factor(v)) && is.null(dim(v))
  if (!all(vapply(c(x, z), valid, TRUE)))
    stop("joint CV predictors must be numeric, unordered factors or ordered factors")
  keep <- complete.cases(x, y, z)
  if (sum(keep) <= ncol(x)) stop("too few complete training rows for joint CV")
  if (any(is.infinite(y)) || any(vapply(c(x, z), function(v)
      is.numeric(v) && any(is.infinite(v)), TRUE)))
    stop("joint CV requires finite training values")
  list(x = x[keep, , drop = FALSE], y = as.double(y[keep]),
       z = z[keep, , drop = FALSE], keep = keep)
}

# An intercept is reproduced by every admitted smoother, including an
# anchored ridge row. Remove the arbitrary origins before forming (I-S).
.np_pljoint_rhs <- function(d) {
  scale(cbind(d$y, toMatrix(d$x)), center = TRUE, scale = FALSE)
}

# Reuse training geometry or kernel sums only for the lifetime of this rank's fit.
.np_pljoint_cell_cache <- function(z, rhs, owned = NULL) {
  if (!is.null(owned) && !length(owned)) return(NULL)
  if (all(vapply(z, is.factor, TRUE))) return(.np_pljoint_cat_cache(z, rhs))
  # Mixed fixed Gaussian LC with one binary Aitchison-Aitken coordinate.
  offset <- if (is.null(owned)) 0L else owned[1L] - 1L
  count <- if (is.null(owned)) nrow(z) else length(owned)
  unordered <- vapply(z, function(x) is.factor(x) && !is.ordered(x), TRUE)
  if (length(z) != 2L || sum(unordered) != 1L || !is.numeric(z[[which(!unordered)]]) ||
      nlevels(z[[which(unordered)]]) != 2L) return(NULL)
  group <- as.integer(z[[which(unordered)]])
  donors <- split(seq_along(group), group)
  if (length(donors) != 2L || min(lengths(donors)) < 2L) return(NULL)
  # Bound retained storage even when heartbeat blocks change between trials.
  bytes <- 8 * as.double(nrow(z)) * (2 * (ncol(rhs) + 1) + 1)
  limit <- min(8L, floor(8 * 1024^2 / bytes))
  if (!limit) return(NULL)
  donor.order <- unlist(donors, use.names = FALSE)
  packed <- order(donor.order)
  continuous <- as.double(z[[which(!unordered)]][donor.order])
  values <- cbind(1, rhs[donor.order,,drop=FALSE])
  if (any(abs(rhs) > sqrt(.Machine$double.xmax) |
          (rhs != 0 & abs(rhs) < sqrt(.Machine$double.xmin)))) return(NULL)
  boundary <- length(donors[[1L]])
  entries <- list()
  # Each width owns complete sums for the occurrences already requested.
  # Missing masses mark uncomputed rows. A new heartbeat partition can then
  # consume an old row without recomputing it or consuming another LRU slot.
  get.sums <- function(entry, slot, folds, within) {
    sums <- entry[[slot]]
    index <- if (offset == 0L) folds else folds - offset
    full <- length(index) == count && identical(index, seq_len(count))
    if (full && is.null(sums)) {
      sums <- .Call(C_np_pljoint_cell_sums, continuous, values, boundary, packed[folds], entry$h, within)
      entry[[slot]] <- sums
      return(sums)
    }
    missing <- if (is.null(sums)) rep.int(TRUE, length(folds)) else is.na(sums[index, 1L])
    if (any(missing)) {
      needed <- unique(index[missing])
      fresh <- .Call(C_np_pljoint_cell_sums, continuous, values, boundary, packed[needed + offset], entry$h, within)
      if (is.null(sums)) sums <- matrix(NA_real_, count, ncol(values))
      sums[needed, ] <- fresh
      entry[[slot]] <- sums
    }
    if (full) sums else sums[index, , drop = FALSE]
  }
  function(b, folds) {
    if (!length(folds) || b$ckerorder != 2L) return(NULL)
    # Negative R indices mean exclusion, so an off-rank row could otherwise
    # silently read unrelated cached observations.
    if (!is.null(owned) && (min(folds) <= offset || max(folds) > offset + count))
      stop("joint CV cache requested rows outside its assigned partition")
    widths <- .np_physical_bandwidth(b)
    h <- unname(widths[!unordered])
    lambda <- unname(widths[unordered])
    if (!is.finite(h) || h <= 0 || !is.finite(lambda) || lambda < 0 || lambda > .5) return(NULL)
    hit <- which(vapply(entries, function(e) identical(e$h, h), TRUE))
    if (length(hit)) {
      entry <- entries[[hit]]
    } else {
      entry <- new.env(parent = emptyenv())
      entry$h <- h
    }
    same <- get.sums(entry, "same", folds, TRUE)
    raw <- if (lambda == 0) same else (1-lambda)*same + lambda*get.sums(entry, "other", folds, FALSE)
    if (!identical(hit, 1L)) {
      if (length(hit)) entries[[hit]] <<- NULL
      entries <<- head(c(list(entry), entries), limit)
    }
    mass <- raw[,1L]
    small <- !is.finite(mass) | mass <= sqrt(.Machine$double.xmin)
    result <- raw[,-1L,drop=FALSE] / mass
    if (any(small) || any(!is.finite(result))) {
      bad <- small | rowSums(!is.finite(result)) > 0L
      if (all(bad)) return(NULL)
      result[bad, ] <- .np_pljoint_apply(b, z, rhs, folds = folds[bad])
    }
    attr(result, "ridge.used") <- numeric(length(mass))
    result
  }
}

# The largest one-dimensional nearest-donor gap nominates an occurrence to
# visit first when its Gaussian mass may be tiny. Only the ordinary row
# owner decides whether the candidate has zero mass.
.np_pljoint_isolated_row <- function(x) {
  index <- order(x)
  gaps <- diff(x[index])
  nearest <- pmin(c(Inf, gaps), c(gaps, Inf))
  j <- which.max(nearest)
  list(row = index[j], gap = nearest[j])
}

.np_pljoint_probe_supported <- function(b) {
  identical(b$type, "fixed") && identical(b$regtype, "lc") &&
    b$ckerorder == 2L && identical(b$ckerbound, "none") && identical(b$ckertype, "gaussian") && b$ncon == 1L && !identical(npTreeMode(), "on")
}

# Only the affine design is standardized. Kernel evaluation and nearest-
# neighbour geometry stay in physical coordinates, including at the bounds.
.np_pljoint_beta_design <- function(x, bws) {
  lo <- bws$ckerlb[bws$icon]
  hi <- bws$ckerub[bws$icon]
  for (j in which(lo != 0 | hi != 1)) {
    span <- hi[j] - lo[j]
    value <- x[, j]
    above <- value > lo[j] + span / 2
    unit <- (value - lo[j]) / span
    unit[above] <- 1 - (hi[j] - value[above]) / span
    x[, j] <- unit
  }
  x
}

.np_pljoint_apply <- function(b, z, rhs, ez = NULL, folds = NULL, cells = NULL) {
  categorical <- b$ncon == 0L
  if (categorical && is.null(cells)) cells <- .np_pljoint_cat_cache(z, rhs)
  spec <- npValidatedConditionalRegSpec(b, where = "joint CV", ncon.field = "ncon")
  ordinary <- function(folds) .npreghat_exact_lp_apply_from_regression_core(
    bws = b, txdat = z, exdat = ez, y = rhs, basis = spec$basis.engine,
    degree = spec$degree.engine, bernstein.basis = spec$bernstein.basis.engine,
    leave.one.out = !is.null(folds), fold.rows = folds)
  if (length(folds) > 1L && .np_pljoint_probe_supported(b)) {
    isolated <- attr(b, "np.pljoint.isolated", exact = TRUE)
    if (is.null(isolated)) isolated <- .np_pljoint_isolated_row(z[[which(b$icon)]])
    h <- .np_physical_bandwidth(b)[b$icon]
    if (is.finite(h) && h > 0 && isolated$gap / h > sqrt(-log(.Machine$double.xmin)) &&
        isolated$row %in% folds &&
        is.null(ordinary(isolated$row)))
      .np_pljoint_invalid("zero effective mass in a deleted row")
  }
  apply.rows <- function(folds) {
    if (categorical) return(cells(b, folds, ez))
    if (!is.null(cells) && !isTRUE(attr(b, "np.pljoint.certify", exact = TRUE))) {
      value <- cells(b, folds)
      if (!is.null(value)) return(value)
    }
    ordinary(folds)
  }
  state <- .np_progress_runtime$bandwidth_state
  if (is.null(folds) || !isTRUE(state$visible) ||
      !identical(state$id, .np_progress_registry$active_id)) {
    result <- apply.rows(folds)
  } else {
    # Yield between completed native calls. An interrupt here leaves no LP
    # workspace live. Workers keep their single original fold block.
    result <- matrix(0, length(folds), ncol(rhs))
    ridge <- numeric(length(folds))
    first <- 1L
    size <- 32L
    target <- max(.05, min(1, state$throttle_sec / 2))
    while (first <= length(folds)) {
      idx <- seq.int(first, min(length(folds), first + size - 1))
      start <- .np_progress_now()
      value <- apply.rows(folds[idx])
      if (is.null(value)) .np_pljoint_invalid("zero effective mass in a deleted row")
      result[idx, ] <- value
      ridge[idx] <- attr(value, "ridge.used", exact = TRUE)
      .np_progress_bandwidth_activity_step()
      elapsed <- max(.001, .np_progress_now() - start)
      size <- max(1, floor(length(idx) * min(8, target / elapsed)))
      first <- first + length(idx)
    }
    attr(result, "ridge.used") <- ridge
  }
  if (is.null(result)) .np_pljoint_invalid("zero effective mass in a deleted row")
  result
}

# A manually broadcast public call has already occupied the worker command
# loops. Let one coordinator own input evaluation, search and publication.
.np_pljoint_service <- new.env(parent = emptyenv())

.np_pljoint_public <- function(expr) {
  if (isTRUE(.np_pljoint_service$active) || !.npRmpi_autodispatch_called_from_bcast())
    return(force(expr))
  if (mpi.comm.size(1L) < 2L) stop("joint CV requires at least one MPI worker")
  if (mpi.comm.rank(1L) != 0L) {
    repeat {
      message <- mpi.bcast.Robj(rank = 0L, comm = 1L)
      if (!identical(message, "folds")) break
      .np_pljoint_worker()
    }
    if (inherits(message$result, "condition")) stop(message$result)
    return(message$result)
  }
  .np_pljoint_service$active <- TRUE
  on.exit(.np_pljoint_service$active <- NULL, add = TRUE)
  result <- tryCatch(force(expr), error = identity, interrupt = identity)
  mpi.bcast.Robj(list(result = result), rank = 0L, comm = 1L)
  if (inherits(result, "condition")) stop(result)
  result
}

# The coordinator owns the solver and global QR. Every rank, including
# rank zero, evaluates a disjoint block of deleted training occurrences.
.np_pljoint_folds <- function(n, rank, size) {
  start <- floor(rank * as.double(n) / size)
  end <- floor((rank + 1L) * as.double(n) / size)
  if (end > start) seq.int(as.integer(start + 1), as.integer(end)) else integer()
}

.np_pljoint_mpi_part <- function(smoother, data, folds) {
  if (!length(folds)) return(list(rows = folds, means = NULL))
  tryCatch({
    op <- data$operation
    means <- if (is.null(op)) {
      .np_pljoint_apply(smoother, data$z, data$rhs, folds = folds, cells = data$cells)
    } else if (op$kind == "transpose") {
      .np_pljoint_transpose_block(smoother, data$z, t(data$rhs), folds, op$width)
    } else if (op$kind == "hat.apply") {
      .np_pljoint_hat_apply_rows(smoother, data$z, if (op$training) data$z else op$ez,
                                 op$index[folds], op$training, data$rhs)
    } else {
      object <- list(bws = list(training = list(x = op$x, z = data$z), smoother = smoother))
      if (op$kind == "hat.matrix")
        return(list(rows = folds, means = .np_pljoint_mean_rows(object, t(data$rhs), op$ex,
          if (op$training) data$z else op$ez, op$index[folds], op$training)))
      .np_pljoint_uncertainty_block(object, op$info,
        if (op$training) op$x else op$ex, if (op$training) data$z else op$ez,
        op$index[folds], op$training, op$component)
    }
    list(rows = folds, means = means)
  }, error = identity, interrupt = identity)
}

.np_pljoint_worker_part <- function(b, data, folds) {
  # Native local mode replaces the communicator. Restore it before gathering
  # even when a fold fails. Force the assigned rows before changing rank.
  force(folds)
  owner <- new.env(parent = emptyenv())
  on.exit(.npRmpi_local_entry_end(owner), add = TRUE)
  .npRmpi_local_entry_begin(owner)
  .np_pljoint_mpi_part(b, data, folds)
}

.np_pljoint_worker <- function() {
  data <- mpi.bcast.Robj(rank = 0L, comm = 1L)
  if (!is.null(data$options)) {
    old <- options(data$options)
    on.exit(options(old), add = TRUE)
  }
  folds <- .np_pljoint_folds(data$count, mpi.comm.rank(1L), mpi.comm.size(1L))
  if (isTRUE(data$reuse.cells))
    data$cells <- tryCatch(.np_pljoint_cell_cache(data$z, data$rhs, folds), error = identity, interrupt = identity)
  repeat {
    b <- mpi.bcast.Robj(rank = 0L, comm = 1L)
    if (is.null(b)) break
    packet <- if (inherits(data$cells, "condition")) data$cells else .np_pljoint_worker_part(b, data, folds)
    .npRmpi_gather_object(packet, root = 0L, comm = 1L, simplify = FALSE)
  }
  invisible(NULL)
}

.np_pljoint_run <- function(z, rhs, evaluate, nn = FALSE, operation = NULL, reuse.cells = FALSE) {
  .npRmpi_require_active_slave_pool(where = "joint CV")
  if (mpi.comm.size(1L) < 2L) stop("joint CV requires at least one MPI worker")
  # gatherv uses signed integer byte counts. Each retained row contributes
  # its RHS, one ridge diagnostic and one integer occurrence index.
  count <- if (is.null(operation)) nrow(rhs) else operation$count
  size <- as.double(mpi.comm.size(1L))
  payload <- if (is.null(operation)) 8 * ncol(rhs) else
    if (operation$kind == "transpose") 8 * ncol(rhs) * size else
      if (!is.null(operation$columns)) 8 * as.double(operation$columns) else 16
  bytes <- as.double(count) * (payload + 12) + 4096 * size
  if (bytes >= .Machine$integer.max)
    stop("joint CV row gather exceeds the MPI byte-count limit")
  policy <- if (nn || is.null(operation))
    list(np.tree = getOption("np.tree", "auto"),
         np.macMseries.accelerate = .npMacMseriesAccelerateOptionValue())
  if (nn) policy$np.extendednn <- npExtendedNnEnabled()
  categorical <- all(vapply(z, is.factor, TRUE))
  if (categorical) {
    policy$np.categorical.compress <- npUseCategoricalCompress(0L, ncol(z))
    reuse.cells <- is.null(operation)
  }
  data <- list(z = z, rhs = rhs, options = policy, count = count, operation = operation, reuse.cells = reuse.cells)
  folds <- .np_pljoint_folds(count, 0L, mpi.comm.size(1L))
  training <- serialize(data, NULL)
  if (length(training) >= .Machine$integer.max)
    stop("joint CV training packet exceeds the MPI byte-count limit")
  # Keep closures out of the training packet and allocate before waking workers.
  if (reuse.cells) {
    # The coordinator must certify cached worker scores even when its own
    # partition is empty. In that case its cache is eligible but never filled.
    owned <- if (length(folds)) folds else NULL
    data$cells <- .np_pljoint_cell_cache(z, rhs, owned)
  }
  if (isTRUE(.np_pljoint_service$active)) {
    mpi.bcast.Robj("folds", rank = 0L, comm = 1L)
  } else {
    .npRmpi_bcast_cmd_expr(quote(get(".np_pljoint_worker", asNamespace("npRmpi"))()),
                           comm = 1L, caller.execute = FALSE)
  }
  .npRmpi_bcast_prepared(training, comm = 1L)
  rows <- function(b) {
    # Each remote rank sends a byte count followed by its serialized block.
    # Keep the local block on the coordinator. Remember completed collectives
    # so an interrupt before either receive can drain the outstanding reply.
    counts <- gathered <- NULL
    receive <- function() {
      if (is.null(counts))
        counts <<- mpi.gather(0L, type = 1L, rdata = integer(mpi.comm.size(1L)),
                              root = 0L, comm = 1L)
      if (is.null(gathered))
        gathered <<- mpi.gatherv(raw(), type = 4L, rdata = raw(sum(counts)),
                                 rcounts = counts, root = 0L, comm = 1L)
    }
    suspendInterrupts({
      mpi.bcast.Robj(b, rank = 0L, comm = 1L)
      local <- tryCatch(allowInterrupts(.np_pljoint_mpi_part(b, data, folds)),
                        interrupt = identity, error = identity)
      tryCatch(receive(), interrupt = function(e) {
        receive()
        stop(e)
      })
    })
    chunks <- .npRmpi_split_raw_by_counts(gathered, counts, "joint CV")
    parts <- c(list(local), lapply(chunks[-1L], unserialize))
    failures <- Filter(function(part) inherits(part, "condition"), parts)
    if (length(failures)) {
      # A fatal failure has precedence over a concurrent candidate rejection.
      fatal <- Filter(function(e) !inherits(e, c("np_pljoint_invalid", "np_degree_candidate_invalid", "np_nn_zero_radius")), failures)
      stop(if (length(fatal)) fatal[[1L]] else failures[[1L]])
    }
    indices <- unlist(lapply(parts, "[[", "rows"), use.names = FALSE)
    if (!identical(indices, seq_len(count))) stop("incomplete MPI joint fold ownership")
    means <- lapply(parts, "[[", "means")
    if (!is.null(operation)) {
      if (operation$kind == "transpose") return(Reduce("+", Filter(Negate(is.null), means)))
      return(do.call(rbind, means))
    }
    combined <- do.call(rbind, means)
    attr(combined, "ridge.used") <- unlist(lapply(means, attr, "ridge.used", exact = TRUE),
                                          use.names = FALSE)
    combined
  }
  attr(rows, "np.pljoint.cells") <- !categorical && !is.null(data$cells)
  result <- tryCatch(evaluate(rows), error = identity, interrupt = identity)
  mpi.bcast.Robj(NULL, rank = 0L, comm = 1L)
  if (inherits(result, "condition")) stop(result)
  result
}

# Check identification in the polynomial space before interpreting finite-
# precision delete-one residuals. A local solve can leave roundoff-sized
# remnants of a reproduced regressor, especially at a narrow bandwidth.
.np_pljoint_reproduced_rank <- function(z, x, smoother, input.error) {
  widths <- .np_physical_bandwidth(smoother)
  exact <- !smoother$icon & widths == 0
  groups <- if (any(exact)) {
    codes <- lapply(z[exact], as.integer)
    split(seq_len(nrow(z)), do.call(paste, c(unname(codes), list(sep = ","))))
  } else list(seq_len(nrow(z)))
  basis <- W.lp(z[smoother$icon], degree = smoother$degree.engine,
                basis = smoother$basis.engine, bernstein.basis = TRUE)
  # Column normalization makes this check invariant to units of the slopes.
  size <- apply(abs(x), 2L, max)
  if (any(size == 0)) return(NA_integer_)
  x <- sweep(x, 2L, size, "/")
  residual <- x
  reproduced.rank <- 0L
  for (idx in groups) {
    q <- qr(basis[idx, , drop = FALSE], tol = max(dim(basis)) * .Machine$double.eps)
    reproduced.rank <- reproduced.rank + q$rank
    residual[idx, ] <- if (q$rank == length(idx)) 0 else qr.resid(q, x[idx, , drop = FALSE])
  }
  # Compare against the scale before projection. A relative rank test on
  # the residual alone can promote pure roundoff to a slope direction.
  projection.error <- max(dim(x), ncol(basis)) * .Machine$double.eps *
    max(sqrt(colSums(x^2)))
  # Centering preserves representable variation but cannot recover bits
  # lost when the caller formed a regressor with a large offset.
  uncertainty <- pmax(input.error / size, projection.error)
  if (min(svd(sweep(residual, 2L, uncertainty, "/"), nu = 0L, nv = 0L)$d) <= 1)
    return(NA_integer_)
  reproduced.rank
}

.np_pljoint_col_norms <- function(x) {
  vapply(seq_len(ncol(x)), function(j) norm(x[, j, drop = FALSE], "F"), 0.0)
}

.np_pljoint_evaluator <- function(d, rhs, rows) {
  identified <- new.env(parent = emptyenv())
  original <- toMatrix(d$x)
  input.error <- .Machine$double.eps * .np_pljoint_col_norms(original)
  isolated <- NULL
  function(smoother, final = FALSE, retain.design = FALSE) {
    if (.np_pljoint_probe_supported(smoother)) {
      if (is.null(isolated)) isolated <<- .np_pljoint_isolated_row(d$z[[which(smoother$icon)]])
      attr(smoother, "np.pljoint.isolated") <- isolated
    }
    if (final) attr(smoother, "np.pljoint.certify") <- TRUE
    smoothed <- rows(smoother)
    # Cache the global basis check. The candidate-specific check on the
    # actual residualized columns also sees locally disconnected support.
    exact <- which(!smoother$icon & .np_physical_bandwidth(smoother) == 0)
    key <- paste(paste(smoother$degree.engine, collapse = ","), paste(exact, collapse = ","), sep = "/")
    if (is.null(identified[[key]]))
      identified[[key]] <- .np_pljoint_reproduced_rank(d$z, rhs[, -1L, drop = FALSE], smoother, input.error)
    reproduced.rank <- identified[[key]]
    if (is.na(reproduced.rank)) .np_pljoint_invalid("residualized X is rank deficient")
    fit <- .np_pljoint_profile(rhs, smoothed, input.error, if (final) original)
    if (retain.design) fit$design <- rhs[, -1L, drop = FALSE] - smoothed[, -1L, drop = FALSE]
    if (final)
      fit$diagnostics$saturated <- fit$diagnostics$ridge.rows == 0L &&
        nrow(rhs) - reproduced.rank <= ncol(original)
    fit
  }
}

# Assess the retained design on its own scale, using the same two precision
# floors as the full profile. The training origin stays fixed when rows drop.
.np_pljoint_unridged_rank <- function(a, rhs, smooth, original, keep) {
  if (!any(keep)) return(0L)
  a <- a[keep, , drop = FALSE]
  source.norm <- pmax(.np_pljoint_col_norms(rhs[keep, -1L, drop = FALSE]),
                      .np_pljoint_col_norms(smooth[keep, -1L, drop = FALSE]))
  tolerance <- .Machine$double.eps * pmax(max(dim(a)) * source.norm,
                                         .np_pljoint_col_norms(original[keep, , drop = FALSE]))
  # An exactly zero column contributes no rank.
  tolerance[tolerance == 0] <- 1
  sum(svd(sweep(a, 2L, tolerance, "/"), nu = 0L, nv = 0L)$d > 1)
}

.np_pljoint_identified_qr <- function(a, source.norm, input.error) {
  q <- qr(a, tol = .Machine$double.eps)
  # Compare the small QR factor to the scale of the two operands before
  # subtraction. A relative test on the residual alone can treat smoother
  # roundoff as information, including combinations of several slopes.
  accuracy <- max(dim(a)) * .Machine$double.eps
  if (q$rank < ncol(a) || any(source.norm == 0))
    .np_pljoint_invalid("residualized X is rank deficient")
  r <- qr.R(q)
  scaled.r <- sweep(r, 2L, source.norm[q$pivot], "/")
  ratio <- min(svd(scaled.r, nu = 0L, nv = 0L)$d)
  if (ratio <= accuracy)
    .np_pljoint_invalid("residualized X is rank deficient")
  # The ordinary cutoff already covers input precision for centered data.
  # Large input offsets can dominate that cutoff in only some columns.
  floor <- accuracy * source.norm
  if (any(input.error > floor)) {
    uncertainty <- pmax(floor, input.error)
    resolved <- svd(sweep(r, 2L, uncertainty[q$pivot], "/"), nu = 0L, nv = 0L)$d
    if (min(resolved) <= 1) .np_pljoint_invalid("residualized X is rank deficient")
  }
  list(qr = q, ratio = ratio)
}

.np_pljoint_profile <- function(rhs, smooth, input.error, original = NULL) {
  transformed <- rhs - smooth
  a <- transformed[, -1L, drop = FALSE]
  b <- transformed[, 1L]
  source.norm <- vapply(seq_len(ncol(a)), function(j)
    max(norm(rhs[, j+1L, drop = FALSE], "F"),
        norm(smooth[, j+1L, drop = FALSE], "F")), 0.0)
  decomp <- .np_pljoint_identified_qr(a, source.norm, input.error)
  q <- decomp$qr
  ratio <- decomp$ratio
  beta <- as.vector(qr.coef(q, b))
  score <- mean((b - drop(a %*% beta))^2)
  if (!is.finite(score)) .np_pljoint_invalid("nonfinite profiled objective")
  ridged <- attr(smooth, "ridge.used", exact = TRUE) > 0
  diagnostics <- list(identification.ratio = ratio, ridge.rows = sum(ridged))
  if (!is.null(original)) {
    diagnostics$rank.without.ridge <- if (diagnostics$ridge.rows > 0L)
      .np_pljoint_unridged_rank(a, rhs, smooth, original, !ridged) else ncol(a)
  }
  list(beta = beta, score = score, diagnostics = diagnostics)
}

.np_pljoint_bandwidth <- function(xdat, ydat, zdat, bws = NULL, ...,
                                  plmethod = "joint.cv", bandwidth.compute = TRUE, nomad = FALSE,
                                  search.engine = "nomad", degree.select = "manual",
                                  degree.min = NULL, degree.max = NULL, degree.start = NULL,
                                  degree.restarts = 0L, degree.max.cycles = 20L, degree.verify = FALSE,
                                  nmulti, nomad.nmulti = 0L, random.seed = 42L, nomad.opts = list(),
                                  powell.maxeval = 200L) {
  elapsed.start <- proc.time()[[3L]]
  d <- .np_pljoint_data(xdat, ydat, zdat)
  x.label <- .np_bw_vector_label(xdat, substitute(xdat), parent.frame())
  z.label <- .np_bw_vector_label(zdat, substitute(zdat), parent.frame())
  if (!is.null(x.label)) names(d$x) <- x.label
  if (!is.null(z.label)) names(d$z) <- z.label
  if (!is.null(bws) && (!is.numeric(bws) || !is.null(dim(bws)) ||
      length(bws) != ncol(d$z) || any(!is.finite(bws))))
    stop("joint CV needs one finite bandwidth per smoothing variable")
  compute <- npValidateScalarLogical(bandwidth.compute, "bandwidth.compute")
  options <- list(...)
  start.names <- c("scale.factor.init", "scale.factor.init.lower", "scale.factor.init.upper",
                   "dfac.init", "lbd.init", "hbd.init")
  start.controls <- options[names(options) %in% start.names]
  if (anyDuplicated(names(start.controls)))
    stop("duplicate joint CV search-start control")
  options[names(start.controls)] <- NULL
  if (!is.null(options$bwscaling))
    options$bwscaling <- npValidateScalarLogical(options$bwscaling, "bwscaling")
  shortcut <- npValidateNomadControl(nomad, "nomad") != "false"
  cell <- identical(search.engine, "cell")
  automatic <- shortcut || degree.select %in% c("coordinate", "exhaustive")
  polish <- identical(search.engine, "nomad+powell")
  if (!search.engine %in% c("nomad", "nomad+powell", "cell") ||
      !degree.select %in% c("coordinate", "exhaustive", "manual"))
    stop("unknown joint CV search engine or degree selection method")
  if (cell && (!automatic || shortcut))
    stop("cell search requires explicit automatic degree selection without the NOMAD shortcut")
  if (!cell && (!missing(degree.restarts) || !missing(degree.max.cycles) || !missing(degree.verify)))
    stop("degree.restarts, degree.max.cycles and degree.verify apply to the cell engine")
  if (identical(degree.select, "exhaustive") && !cell)
    stop("exhaustive joint degree selection requires search.engine='cell'")
  polish.names <- c("ftol", "tol", "small", "itmax", "powell.remin")
  polish.args <- options[names(options) %in% polish.names]
  if (length(polish.args) && !polish)
    stop("Powell controls require search.engine='nomad+powell'")
  if (anyDuplicated(names(polish.args))) stop("duplicate Powell control")
  options[names(polish.args)] <- NULL
  polish.control <- if (polish) do.call(.np_pljoint_powell_control, polish.args)
  if (!missing(powell.maxeval) && !polish)
    stop("powell.maxeval requires search.engine='nomad+powell'")
  if (polish) {
    if (is.numeric(powell.maxeval) && any(powell.maxeval > .Machine$integer.max, na.rm = TRUE))
      stop("powell.maxeval exceeds the integer range")
    powell.maxeval <- npValidatePositiveInteger(powell.maxeval, "powell.maxeval")
  }
  if (!compute && (automatic || !missing(nomad.opts) || !missing(nmulti) ||
                   !missing(nomad.nmulti) || length(start.controls) ||
                   !missing(random.seed) || !missing(search.engine)))
    stop("search controls require bandwidth.compute=TRUE")
  inner.nmulti <- npValidateNonNegativeInteger(nomad.nmulti, "nomad.nmulti")
  if (!missing(nomad.nmulti) && (!automatic || cell))
    stop("nomad.nmulti is only supported with automatic NOMAD degree search")
  if (!automatic && !all(vapply(list(degree.min, degree.max, degree.start), is.null, TRUE)))
    stop("degree bounds and starts require automatic degree selection")
  if (shortcut && !missing(degree.select) && identical(degree.select, "manual"))
    stop("nomad=TRUE requires automatic degree selection; omit degree.select or use 'coordinate'")
  if (automatic && (!is.null(options$degree) || (!is.null(options$regtype) &&
                                                !identical(options$regtype, "lp"))))
    stop("automatic joint CV degree selection requires regtype='lp' without an explicit degree")
  degrees <- NULL
  if (automatic) {
    options$regtype <- "lp"
    degrees <- .npplregbw_degree_search_controls("lp", TRUE, compute,
      sum(vapply(d$z, is.numeric, TRUE)), nrow(d$z), options$basis,
      if (shortcut) "coordinate" else degree.select, search.engine,
      degree.min, degree.max, degree.start, degree.restarts, degree.max.cycles, degree.verify,
      options$bernstein.basis, !is.null(options$bernstein.basis))
    options$degree <- degrees$start.degree
    options$bernstein.basis <- degrees$bernstein.basis
  }
  allowed <- c("regtype", "degree", "basis", "bernstein.basis", "bwmethod",
               "bwtype", "bwscaling", "ckertype", "ckerorder", "ckerbound", "ckerlb", "ckerub",
               "okertype", "ukertype", "scale.factor.search.lower")
  if (length(options) && (is.null(names(options)) || any(!names(options) %in% allowed)))
    stop("unsupported joint CV options: ", paste(setdiff(names(options), allowed), collapse = ", "))
  if (!is.null(options$bwtype) && !options$bwtype %in% c("fixed", "generalized_nn", "adaptive_nn") ||
      !is.null(options$bwmethod) && !identical(options$bwmethod, "cv.ls") ||
      !is.null(options$ckertype) && !options$ckertype %in% c("gaussian","epanechnikov","uniform","beta"))
    stop("joint CV requires cv.ls, a supported bandwidth type and a supported continuous kernel")
  # rbandwidth is a low-level constructor. Apply the public regression
  # contract before it normalizes controls that a caller supplied explicitly.
  controls <- options[intersect(names(options), c("regtype", "basis", "degree", "bernstein.basis"))]
  do.call(npResolveCanonicalConditionalRegSpec, c(controls, list(
    mc.names = names(controls), ncon = sum(vapply(d$z, is.numeric, TRUE)),
    where = "joint CV")))
  meta <- list(nobs = nrow(d$z), xdati = untangle(d$z), ydati = untangle(data.frame(y = d$y)),
               xnames = names(d$z), ynames = "y")
  state <- function(width, degree = options$degree, physical = NULL) {
    args <- options
    args$degree <- degree
    obj <- do.call(rbandwidth, c(meta, args, list(bw = width, bandwidth.compute = is.null(physical),
                                          bandwidth = if (is.null(physical)) NA_real_ else physical)))
    if (!is.null(options$scale.factor.search.lower))
      obj$scale.factor.search.lower <- npResolveScaleFactorLowerBound(options$scale.factor.search.lower)
    obj
  }
  template <- state(numeric(ncol(d$z)))
  if (template$ckerorder != 2L &&
      !(all(template$degree.engine == 0L) && !any(degrees$upper > 0L) && template$ckertype %in% c("gaussian", "epanechnikov", "beta")))
    stop("higher-order joint kernels require a local-constant smoother")
  nn <- template$ncon > 0L && !identical(template$type, "fixed")
  if (nn && nrow(d$z) < 3L) stop("joint NN CV requires at least three complete rows")
  if (nn && !is.null(bws)) {
    counts <- bws[template$icon]
    if (any(counts != trunc(counts) | counts < 1 | counts > .Machine$integer.max / 2))
      stop("joint NN CV requires positive integer neighbour counts in the native range")
  }
  setup <- .npregbw_nomad_bw_setup(d$z, template, allow.extended.nn = nn && compute)
  if (!template$ncon) setup$cont_scale <- numeric()
  if (nn && !npExtendedNnEnabled()) {
    if (nrow(d$z) - 2L < npRegressionNnSearchLowerBound(template,
          degree.candidates = degrees$candidates))
      stop("too few complete rows for the requested joint NN degrees and counts")
    setup$cont_extendednn_upper <- rep(nrow(d$z) - 2L, template$ncon)
  }
  # The kernel and fixed-bandwidth validator use the declared factor
  # support, including levels unobserved in this training sample.
  for (j in seq_along(setup$cat_idx)) {
    i <- setup$cat_idx[j]
    if (template$iuno[i])
      setup$cat_upper[j] <- uMaxL(template$xdati$all.nlev[[i]], template$ukertype)
  }
  if (!nn && compute && any(!is.finite(setup$cont_scale) | setup$cont_scale <= 0))
    stop("joint bandwidth search requires positive continuous-variable scales")
  scales <- rep(setup$ncatfac, ncol(d$z))
  scales[setup$cont_idx] <- if (nn) 1 else setup$cont_scale
  candidate <- function(width, degree = options$degree) {
    physical <- if (isTRUE(template$scaling)) width * scales else width
    if (any(!is.finite(physical)) || any(physical[setup$cont_idx] <= 0))
      .np_pljoint_invalid("continuous bandwidth must be positive and finite")
    smoother <- state(width, degree, physical)
    if (nn) npValidateRegressionExtendedNn(smoother, "joint CV deleted sample", nobs = nrow(d$z) - 1L)
    smoother
  }
  if (nn && compute && !is.null(bws)) candidate(bws, template$degree)
  selected <- if (compute) {
    if (missing(nmulti)) nmulti <- npDefaultNmulti(ncol(d$z))
    starts <- npValidateNmulti(nmulti)
    seed <- npValidateNonNegativeInteger(random.seed, "random.seed")
    search <- function(template, bounds) .np_pljoint_search(template, setup, bws, bounds,
      candidate, d, starts, seed, nomad.opts, if (cell) "nomad" else search.engine,
      powell.maxeval, start.controls, inner.nmulti, polish.control)
    if (cell) {
      per.degree <- function(degree) {
        fit <- search(state(numeric(ncol(d$z)), degree), NULL)
        list(objective = fit$search$objective, payload = fit, num.feval = fit$search$evaluations)
      }
      grid <- .np_degree_search(method = degrees$method, candidates = degrees$candidates,
        baseline_degree = degrees$baseline.degree, start_degree = degrees$start.degree,
        restarts = degrees$restarts, max_cycles = degrees$max.cycles, verify = degrees$verify,
        eval_fun = per.degree, direction = "min", source = degrees$source,
        reason = degrees$reason, objective_name = "fval")
      best <- grid$best_payload
      grid$best_payload <- NULL
      best$search$degree.search <- grid
      best$search$engine <- "cell"
      best$search$evaluations <- sum(grid$trace$num.feval[!grid$trace$cached], na.rm = TRUE)
      best
    } else search(template, degrees)
  } else {
    if (is.null(bws)) stop("supply bws with bandwidth.compute=FALSE")
    list(smoother = candidate(bws), search = NULL)
  }
  if (identical(template$ckertype, "beta")) {
    # The ordinary regression entry point accepts this smoother too. Attach
    # the scales already computed at setup once, after selection.
    sm <- selected$smoother
    meta$sdev <- setup$sdev
    meta$nconfac <- setup$nconfac
    meta$ncatfac <- setup$ncatfac
    meta$sfactor <- if (sm$scaling) sm$bw else sm$bw / scales
    selected$smoother <- state(sm$bw, sm$degree, sm$bandwidth$x)
  }
  if (isTRUE(selected$search$diagnostics$saturated))
    .np_pljoint_warn_saturated()
  structure(list(plmethod = "joint.cv", smoother = selected$smoother, training = d,
                 xnames = names(d$x), znames = names(d$z), nobs = nrow(d$x),
                 bandwidth.scale = scales, total.time = proc.time()[[3L]] - elapsed.start,
                 search = selected$search), class = "pljointbandwidth")
}

.np_pljoint_formula_bw <- function(bws, spec, formula, frame, roles, na.action) {
  bws$formula <- formula
  bws$terms <- attr(roles$yz, "terms")
  bws$xterms <- attr(roles$x, "terms")
  bws$chromoly <- spec$chromoly
  bws$omit <- attr(frame, "na.action")
  bws$formula.na.policy <- list(na.action)
  bws
}

.np_pljoint_newdata <- function(b, data, response = FALSE, na.action = na.pass) {
  if (is.null(b$formula)) stop("newdata requires a formula fit; supply exdat and ezdat")
  tt <- .np_plreg_formula_terms(b)
  npValidateNewdataFormula(data, tt, include.response = response)
  yz <- b$terms
  if (!response) {
    tt <- delete.response(tt)
    yz <- delete.response(yz)
  }
  f <- .np_formula_model_frame(tt, data = data, na.action = na.action)
  # Model frames retain character labels in newdata. Recover the factor type
  # from training before the existing level and kernel checks, including new cells.
  for (name in intersect(names(f), c(b$xnames, b$znames))) {
    prototype <- if (name %in% b$xnames) b$training$x[[name]] else b$training$z[[name]]
    if (is.character(f[[name]]) && is.factor(prototype))
      f[[name]] <- cast(f[[name]], prototype, same.levels = FALSE)
  }
  roles <- .np_plreg_formula_split(f, yz, b$xterms)
  result <- list(x = roles$x, z = roles$yz[, b$znames, drop = FALSE],
                 y = if (response) model.response(roles$yz))
  attr(result, "na.action") <- attr(f, "na.action", exact = TRUE)
  result
}

.np_pljoint_predict <- function(b, d, beta, ex, ez, training = FALSE) {
  ex <- toFrame(ex)
  ez <- toFrame(ez)
  .np_require_paired_rows(ex, ez, "exdat", "ezdat")
  if (any(vapply(c(ex, ez), function(v) is.numeric(v) && any(is.infinite(v)), TRUE)))
    stop("joint CV requires finite evaluation values")
  if (!(ex %~% d$x) || !(ez %~% d$z)) stop("evaluation variables must match the training data")
  keep <- complete.cases(ex, ez)
  out <- rep(NA_real_, nrow(ex))
  if (!any(keep)) return(list(mean = out, g = out))
  xe <- toMatrix(adjustLevels(ex[keep, , drop = FALSE], untangle(d$x)))
  rhs <- .np_pljoint_rhs(d)
  origin <- attr(rhs, "scaled:center")
  r <- rhs[, 1L] - drop(rhs[, -1L, drop = FALSE] %*% beta)
  g <- out
  # A training query excludes its own occurrence when locating its GNN
  # radius. An explicitly supplied evaluation frame has external queries.
  training.nn <- training && !identical(b$smoother$type, "fixed")
  at.z <- if (!training.nn) ez[keep, , drop = FALSE]
  g[keep] <- if (b$smoother$ncon == 0L) {
    at <- if (!training) adjustLevels(ez[keep, , drop = FALSE], b$smoother$xdati, allowNewCells = TRUE)
    value <- .np_pljoint_cat_cache(d$z, matrix(r), need.deleted = FALSE)(b$smoother, ez = at)
    empty <- which(as.logical(attr(value, ".np.empty.rows", exact = TRUE)))
    if (length(empty))
      .np_undefined_fit_rows(which(keep)[empty], "joint CV", external = !training,
                             reason = "kernel weights have zero effective mass")
    as.double(value)
  } else if (!training || any(b$smoother$degree.engine > 0L) || identical(b$smoother$ckertype, "beta")) {
    sm <- b$smoother
    at <- .npreghat_exact_lp_apply_from_regression_core(
      bws = sm, txdat = d$z, exdat = at.z, y = matrix(r),
      basis = sm$basis.engine, degree = sm$degree.engine,
      bernstein.basis = sm$bernstein.basis.engine, allow.empty.rows = TRUE,
      joint.prediction = TRUE)
    empty <- which(as.logical(attr(at, ".np.empty.rows", exact = TRUE)))
    if (length(empty))
      .np_undefined_fit_rows(which(keep)[empty], "joint CV", external = TRUE,
                              reason = "kernel weights have zero effective mass")
    as.double(at)
  } else {
    .npRmpi_with_local_regression({
      if (training.nn)
        fitted(.npreg_auxiliary(bws = b$smoother, txdat = d$z, tydat = r))
      else
        fitted(.npreg_auxiliary(bws = b$smoother, txdat = d$z, tydat = r, exdat = at.z))
    })
  }
  # Reconstruct the mean in centered coordinates. Restoring the original
  # origin of g separately avoids canceling two large terms in predictions.
  out[keep] <- origin[1L] + drop(sweep(xe, 2L, origin[-1L], "-") %*% beta) + g[keep]
  g[keep] <- g[keep] + (origin[1L] - sum(origin[-1L] * beta))
  list(mean = out, g = g)
}

.np_pljoint_refit_bandwidth <- function(bws, d) {
  sm <- bws$smoother
  spec <- sm[c("regtype", "ckertype", "ckerorder", "ukertype", "okertype")]
  if (identical(sm$regtype, "lp"))
    spec <- c(spec, sm[c("degree", "basis", "bernstein.basis")])
  spec$ckerbound <- sm$ckerbound
  if (identical(sm$ckerbound, "fixed")) {
    spec$ckerlb <- sm$ckerlb
    spec$ckerub <- sm$ckerub
  }
  spec$bwtype <- sm$type
  fresh <- do.call(.np_pljoint_bandwidth, c(list(xdat = d$x, ydat = d$y, zdat = d$z,
    bws = sm$bw, bwscaling = sm$scaling, bandwidth.compute = FALSE), spec))
  bws$smoother <- fresh$smoother
  bws$bandwidth.scale <- fresh$bandwidth.scale
  bws
}

# Reconstruct only the retained, evaluated columns. The original formula can
# contain stateful transforms, and the caller's data may no longer exist.
.np_pljoint_replace_response <- function(bws, y, overrides) {
  d <- bws$training
  .np_require_numeric_response(y, "npplreg", "tydat")
  if (length(y) != nrow(d$x))
    stop("replacement response must have one row per retained training observation, in retained-sample order")
  if (is.null(bws$formula))
    return(list(data = .np_pljoint_data(d$x, y, d$z)))
  roles <- .np_bws_formula_roles(bws)
  columns <- c(setNames(list(d$y), roles$ydat), as.list(d$x), as.list(d$z))
  frame <- as.data.frame(columns[!duplicated(names(columns))], optional = TRUE,
                         row.names = row.names(d$x))
  attr(frame, ".np.na.policy") <- bws$formula.na.policy
  frame <- .np_formula_replace_response(frame, bws, y, overrides)
  list(data = .np_pljoint_data(frame[roles$xdat], frame[[roles$ydat]], frame[roles$zdat]),
       omit = attr(frame, "na.action"), policy = attr(frame, ".np.na.policy"))
}

.np_pljoint_saved_smoother <- function(bws) {
  sm <- bws$smoother
  if (sm$ckerorder != 2L && any(sm$degree.engine > 0L))
    stop("higher-order joint kernels require a local-constant smoother", call. = FALSE)
}

.np_pljoint_fit <- function(bws = NULL, txdat, tydat, tzdat, ..., plmethod = "joint.cv",
                            formula, data, subset, na.action, exdat = NULL, ezdat = NULL,
                            newdata = NULL, eydat = NULL, y.eval = FALSE, se = FALSE, residuals = TRUE,
                            error.variance = NULL) {
  se <- npValidateScalarLogical(se, "se")
  if (!is.null(error.variance) && !se) stop("error.variance requires se=TRUE")
  residuals <- npValidateScalarLogical(residuals, "residuals")
  y.eval <- npValidateScalarLogical(y.eval, "y.eval")
  if (!is.null(eydat)) .np_require_numeric_response(eydat, "npplreg", "eydat")
  saved <- inherits(bws, "pljointbandwidth")
  if (saved) .np_pljoint_saved_smoother(bws)
  if (!saved) {
    # Give the bandwidth dispatcher the caller's positional formula/data
    # pair intact. Matching these here would assign data to a native role.
    cl <- sys.call()
    for (name in intersect(names(cl), c("newdata","exdat","ezdat","eydat","y.eval","se","residuals","error.variance"))) cl[[name]] <- NULL
    if (inherits(bws, "formula")) {
      if (!missing(formula)) stop("supply a single partially linear formula")
      cl$formula <- bws
      cl$bws <- NULL
    } else if (!is.null(bws)) {
      if (is.null(cl$bandwidth.compute)) cl$bandwidth.compute <- FALSE
      # npplreg() matches bws before its dots. npplregbw() dispatches
      # on the first unnamed argument, which may be a formula or xdat.
      cl$bws <- NULL
      cl$bws <- bws
    }
    names(cl) <- sub("^t(xdat|ydat|zdat)$", "\\1", names(cl))
    cl$plmethod <- "joint.cv"
    # Resolve the generic in this namespace, data expressions in the caller.
    cl[[1L]] <- npplregbw
    bws <- eval(cl, parent.frame())
    d <- bws$training
  } else {
    if (!missing(formula)) .np_check_saved_bandwidth_formula(bws, list(formula = formula), "npplreg")
    response.only <- missing(data) && missing(txdat) && missing(tzdat) && !missing(tydat)
    if (!missing(na.action) && !(response.only && !is.null(bws$formula)) && missing(data))
      stop("na.action override requires replacement formula data or a replacement formula response", call. = FALSE)
    if (...length() || !missing(subset))
      stop("saved joint bandwidths fix tuning; supply training data to refit")
    d <- bws$training
    replacing <- !missing(data) || !missing(txdat) || !missing(tydat) || !missing(tzdat)
    if (!missing(data)) {
      if (!missing(txdat) || !missing(tydat) || !missing(tzdat))
        stop("supply replacement data or all three native training arguments")
      replacement <- if (missing(na.action)) .np_pljoint_newdata(bws, data, response = TRUE) else
        .np_pljoint_newdata(bws, data, response = TRUE, na.action = na.action)
      d <- .np_pljoint_data(replacement$x, replacement$y, replacement$z)
      bws$omit <- attr(replacement, "na.action", exact = TRUE)
      if (!missing(na.action)) bws$formula.na.policy <- list(na.action)
    } else if (response.only) {
      override <- if (!missing(na.action)) list(na.action = na.action) else list()
      replacement <- .np_pljoint_replace_response(bws, tydat, override)
      d <- replacement$data
      bws$omit <- replacement$omit
      bws$formula.na.policy <- replacement$policy
    } else if (!missing(txdat) || !missing(tydat) || !missing(tzdat)) {
      if (missing(txdat) || missing(tydat) || missing(tzdat))
        stop("a joint refit requires txdat, tydat and tzdat together")
      d <- .np_pljoint_data(txdat, tydat, tzdat)
      bws$omit <- NULL
    }
    # Discard obsolete selection snapshots when reading an earlier refit.
    bws$selection.sample <- NULL
    bws$selection.response <- NULL
    if (replacing) {
      if (!(d$x %~% bws$training$x) || !(d$z %~% bws$training$z))
        stop("replacement training variables must match the joint bandwidth")
      names(d$x) <- bws$xnames
      names(d$z) <- bws$znames
      d$x <- adjustLevels(d$x, untangle(bws$training$x))
      d$z <- adjustLevels(d$z, bws$smoother$xdati)
      # The old search describes its original sample. Replaying tuning
      # computes a fresh score and does not certify selection on these rows.
      bws$tuning.same.sample <- if (response.only &&
        (!is.null(bws$search) || isTRUE(bws$tuning.same.sample))) TRUE
      if (!is.null(bws$search)) bws$selection.search <- bws$search
      bws$search <- NULL
      if (!response.only || !identical(d$x, bws$training$x) || !identical(d$z, bws$training$z))
        bws <- .np_pljoint_refit_bandwidth(bws, d)
      bws$nobs <- nrow(d$z)
      bws$training <- d
    }
  }
  rhs <- .np_pljoint_rhs(d)
  fit <- .np_pljoint_run(d$z, rhs, function(rows)
    .np_pljoint_evaluator(d, rhs, rows)(bws$smoother, final = TRUE, retain.design = se),
    nn = !identical(bws$smoother$type, "fixed"))
  if (fit$diagnostics$rank.without.ridge < length(fit$beta))
    warning("joint CV: at least one slope direction is identified only by ridged delete-one rows",
            call. = FALSE)
  else if (fit$diagnostics$identification.ratio <= sqrt(.Machine$double.eps))
    warning("joint CV: the fixed bandwidth gives weakly identified slopes", call. = FALSE)
  if (is.null(bws$search) && isTRUE(fit$diagnostics$saturated))
    .np_pljoint_warn_saturated()
  names(fit$beta) <- names(d$x)
  train <- .np_pljoint_predict(bws, d, fit$beta, d$x, d$z, training = TRUE)
  pad <- function(v) napredict(bws$omit, .np_plreg_pad_eval_vector(v, d$keep))
  prediction <- lapply(train, pad)
  object <- structure(list(bws = bws, formula = bws$formula, coef = fit$beta, fval = fit$score,
    diagnostics = fit$diagnostics,
    mean = prediction$mean, g = prediction$g, fitted.values = prediction$mean,
    residuals = if (residuals) pad(d$y - train$mean)), class = "pljointregression")
  external <- !is.null(exdat) || !is.null(ezdat) || !is.null(newdata)
  if (external) {
    if (y.eval && is.null(eydat) && !is.null(newdata) && !is.null(bws$formula) &&
        is.null(exdat) && is.null(ezdat)) {
      evaluation <- .np_pljoint_newdata(bws, newdata, response = TRUE)
      eydat <- evaluation$y
      evaluation$y <- NULL
      .np_require_numeric_response(eydat, "npplreg", "eydat")
    } else evaluation <- .np_pljoint_eval_data(object, newdata, exdat, ezdat)
    at <- .np_pljoint_predict(bws, d, object$coef, evaluation$x, evaluation$z)
    object$evaluation <- evaluation
    object$mean <- at$mean
    object$g <- at$g
  }
  outcome <- if (is.null(eydat) && !external) d$y else eydat
  metrics <- list(R2 = NA_real_, MSE = NA_real_, MAE = NA_real_, MAPE = NA_real_,
                  CORR = NA_real_, SIGN = NA_real_)
  if (!is.null(outcome)) {
    if (is.null(eydat)) {
      predicted <- train$mean
    } else {
      predicted <- object$mean
      if (length(outcome) != length(predicted))
        stop("'eydat' must have one value per evaluation row", call. = FALSE)
      if (any(is.infinite(outcome))) stop("joint CV requires finite evaluation responses")
      keep <- if (external) complete.cases(outcome, evaluation$x, evaluation$z) else
        complete.cases(outcome, pad(seq_along(d$y)))
      if (!any(keep)) stop("Evaluation data has no rows without NAs")
      outcome <- outcome[keep]
      predicted <- predicted[keep]
    }
    metrics <- list(R2 = RSQfunc(outcome, predicted), MSE = MSEfunc(outcome, predicted),
                    MAE = MAEfunc(outcome, predicted), MAPE = MAPEfunc(outcome, predicted),
                    CORR = CORRfunc(outcome, predicted), SIGN = SIGNfunc(outcome, predicted))
  }
  object[names(metrics)] <- metrics
  if (se) {
    object$inference <- .np_pljoint_uncertainty(object, error.variance, design = fit$design)
    errors <- if (external) {
      .np_pljoint_eval_uncertainty(object, object$inference, evaluation$x, evaluation$z)
    } else {
      lapply(.np_pljoint_eval_uncertainty(object, object$inference, d$x, d$z, TRUE), pad)
    }
    object$mean.uncertainty <- errors
  }
  object
}

.np_pljoint_eval_data <- function(object, newdata, exdat, ezdat) {
  b <- object$bws
  if (is.null(exdat) && is.null(ezdat)) {
    evaluation <- if (is.null(b$formula)) {
      parts <- .np_native_newdata_parts(newdata, list(exdat = b$xnames, ezdat = b$znames),
                                        "predict.npplreg")
      list(x = parts$exdat, z = parts$ezdat)
    } else .np_pljoint_newdata(b, newdata)
    exdat <- evaluation$x
    ezdat <- evaluation$z
  }
  if (is.null(exdat) || is.null(ezdat)) stop("supply both exdat and ezdat")
  list(x = exdat, z = ezdat)
}

.np_pljoint_warn_saturated <- function() {
  warning("joint CV: the reproduced polynomial space and linear slopes saturate the sample; the near-zero score cannot distinguish tuning values", call. = FALSE)
}

.np_pljoint_stored <- function(object) {
  .np_shape_guard(object)
  if (is.null(object$inference))
    stop("joint inference requires a fit with se=TRUE and independently fixed tuning", call. = FALSE)
  object$inference
}
coef.pljointregression <- function(object, se = FALSE, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "coef.pljointregression")
  if (npValidateScalarLogical(se, "se")) return(sqrt(diag(vcov(object))))
  object$coef
}
vcov.pljointregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "vcov.pljointregression")
  .np_pljoint_stored(object)$covariance
}
se.pljointregression <- function(x) {
  .np_pljoint_stored(x)
  x$mean.uncertainty$se
}
confint.pljointregression <- function(object, parm, level = 0.95, ...,
                                      target = c("smoothed", "structural"), error.variance) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "confint.pljointregression")
  target <- match.arg(target)
  .np_pljoint_level(level)
  beta <- coef(object)
  if (missing(parm)) parm <- seq_along(beta)
  if (is.character(parm)) parm <- match(parm, names(beta))
  if (!is.numeric(parm) || anyNA(parm) || any(parm < 1 | parm > length(beta) | parm != floor(parm)))
    stop("unknown joint coefficient")
  if (target == "structural") {
    ref <- .np_pljoint_cell_reference(object, error.variance)
    return(.np_pljoint_cell_interval(beta[parm], ref$slope[parm], sqrt(diag(ref$cov))[parm],
                                     ref$df, level))
  }
  if (!missing(error.variance)) stop("supply error.variance when fitting for smoothed-target intervals")
  info <- .np_pljoint_stored(object)
  half <- stats::qt((1-level)/2, info$df, lower.tail = FALSE) * sqrt(diag(info$covariance))[parm]
  cbind(lower = beta[parm] - half, upper = beta[parm] + half)
}
# Count defined targets even when their uncertainty is unavailable.
.np_pljoint_halfwidth <- function(value, se, df, alpha, bonferroni) {
  m <- if (bonferroni) max(1L, sum(is.finite(value))) else 1L
  stats::qt(alpha / (2 * m), df, lower.tail = FALSE) * se
}

.np_pljoint_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be a probability strictly between zero and one")
}
nobs.pljointregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "nobs.pljointregression")
  at <- object[["evaluation", exact = TRUE]]
  if (is.null(at)) object$bws$nobs else sum(complete.cases(at$x, at$z))
}
fitted.pljointregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "fitted.pljointregression")
  object$mean
}
residuals.pljointregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "residuals.pljointregression")
  if (!is.null(object$residuals)) return(object$residuals)
  d <- object$bws$training
  response <- napredict(object$bws$omit, .np_plreg_pad_eval_vector(d$y, d$keep))
  response - object$fitted.values
}
predict.pljointregression <- function(object, newdata = NULL, ..., exdat = NULL,
                                      ezdat = NULL, se.fit = FALSE,
                                      interval = c("none", "confidence", "simultaneous"), level = .95,
                                      type = c("mean", "g"), target = c("smoothed", "structural"), error.variance) {
  type <- match.arg(type)
  structural <- match.arg(target) == "structural"
  .np_pljoint_saved_smoother(object$bws)
  if (!structural && !missing(error.variance))
    stop("supply error.variance when fitting for smoothed-target intervals")
  if (!is.null(object[["shape", exact = TRUE]]) && ...length()) {
    dots <- list(...)
    if (isTRUE(dots$component) && !isTRUE(se.fit) &&
        identical(match.arg(interval), "none"))
      return(do.call(.np_shape_predict, c(list(object = object, se.fit = FALSE), dots)))
  }
  if ("na.action" %in% names(substitute(list(...))[-1L]))
    stop("na.action override is not supported for this stored-fit prediction; preprocess replacement evaluation data", call. = FALSE)
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "unsupported joint prediction argument")
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  interval <- match.arg(interval)
  if (structural && (se.fit || interval == "none"))
    stop("structural prediction requires interval limits and se.fit=FALSE", call. = FALSE)
  with.errors <- !structural && (se.fit || interval != "none")
  if (with.errors) {
    .np_shape_guard(object)
    info <- object[["inference", exact = TRUE]]
    if (is.null(info)) info <- .np_pljoint_public(.np_pljoint_uncertainty(object))
  }
  b <- object$bws
  d <- b$training
  if (!is.null(object[["shape", exact = TRUE]]))
    d$y <- d$y * unname(object$shape$weights)
  current <- is.null(newdata) && is.null(exdat) && is.null(ezdat)
  training <- FALSE
  if (current) {
    value <- object[[type]]
    if (structural || (with.errors && (type == "g" || is.null(object$mean.uncertainty)))) {
      at <- object$evaluation
      training <- is.null(at)
      if (training) at <- list(x = d$x, z = d$z)
    }
  } else {
    if (type == "g" && is.null(newdata) && is.null(exdat) && !is.null(ezdat))
      exdat <- d$x[rep.int(1L, nrow(toFrame(ezdat))), , drop = FALSE]
    at <- .np_pljoint_eval_data(object, newdata, exdat, ezdat)
    value <- .np_pljoint_predict(b, d, object$coef, at$x, at$z)[[type]]
  }
  if (structural) {
    ref <- .np_pljoint_cell_reference(object, error.variance)
    curve <- .np_pljoint_cell_curve(ref, object, at, type)
    if (training) {
      pad <- function(x) napredict(b$omit, .np_plreg_pad_eval_vector(x, d$keep))
      curve$mean <- pad(curve$mean)
      curve$se <- pad(curve$se)
    }
    limits <- .np_pljoint_cell_interval(value, curve$mean, curve$se, ref$df, level,
                                        interval == "simultaneous", include.fit = TRUE)
    labels <- rownames(toFrame(at$z))
    rownames(limits) <- if (length(labels) == nrow(limits)) labels else names(value)
    return(limits)
  }
  if (with.errors) {
    if (current && type == "mean" && !is.null(object$mean.uncertainty)) {
      err <- object$mean.uncertainty
    } else {
      err <- .np_pljoint_public(.np_pljoint_eval_uncertainty(object, info, at$x, at$z, training, type))
      if (training)
        err <- lapply(err, function(v) napredict(b$omit, .np_plreg_pad_eval_vector(v, d$keep)))
    }
  }
  if (interval != "none") {
    if (identical(info$variance.method, "HC3 residual sandwich"))
      stop("HC3 curve errors describe variability; use a studentized Rademacher plot for curve limits", call. = FALSE)
    .np_pljoint_level(level)
    half <- .np_pljoint_halfwidth(value, err$se, err$df, 1 - level,
                                  bonferroni = interval == "simultaneous")
    value <- cbind(fit = value, lower = value - half, upper = value + half)
  }
  if (se.fit) list(fit = value, se.fit = err$se) else value
}
predict.pljointbandwidth <- function(object, ..., se.fit = FALSE,
                                     interval = c("none", "confidence", "simultaneous"),
                                     error.variance = NULL, target = c("smoothed", "structural")) {
  target <- match.arg(target)
  interval <- match.arg(interval)
  if (target == "structural")
    return(predict(npplreg(object), ..., se.fit = se.fit, interval = interval,
                   target = target, error.variance = error.variance))
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  fit <- npplreg(object, se = se.fit || interval != "none", error.variance = error.variance)
  predict(fit, ..., se.fit = se.fit, interval = interval)
}
# Expose the actual coding and observed support of categorical predictors,
# including declared levels that have no observations in the plotted fit.
.np_pljoint_plot_support <- function(x, z) {
  columns <- c(as.list(x), as.list(z))
  roles <- c(rep("X", ncol(x)), rep("Z", ncol(z)))
  factors <- which(vapply(columns, is.factor, logical(1L)))
  do.call(rbind, lapply(factors, function(i) {
    v <- columns[[i]]
    data.frame(role = roles[i], variable = names(columns)[i], level = levels(v),
               training_n = tabulate(as.integer(v), nbins = nlevels(v)),
               linear_code = if (roles[i] == "X") dlev(v) else NA_real_,
               stringsAsFactors = FALSE)
  }))
}

plot.pljointbandwidth <- function(x, ...)
  .np_udens_resolution_run(.np_plot_call_method(.np_plot_plbandwidth_engine, bws = x, ...,
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.pljointbandwidth"))
print.pljointregression <- function(x, ...) {
  if (!is.null(x[["shape", exact = TRUE]])) .np_shape_print(x$shape)
  print(summary(x), ...)
  invisible(x)
}
summary.pljointregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "summary.pljointregression")
  b <- object$bws
  structure(list(coefficients = object$coef, CV = object$fval, diagnostics = object$diagnostics,
    inference = if (is.null(object$inference)) "not requested" else
      c(object$inference[c("target", "variance.method", "df")],
        list(tuning.provenance = .np_pljoint_tuning_provenance(b))),
    formula = b$formula, ntrain = b$nobs,
    neval = if (!is.null(object$evaluation)) nobs(object),
    bandwidth = setNames(b$smoother$bw, b$znames), regression = b$smoother$pregtype,
    type = b$smoother$ptype, kernels = genBwKerStrs(b$smoother),
    MSE = object$MSE, R2 = object$R2), class = "summary.pljointregression")
}
print.summary.pljointregression <- function(x, digits = getOption("digits"), ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "print.summary.pljointregression")
  cat("\nPartially Linear Model\nPartially Linear Method (plmethod): joint.cv\n",
      "Regression data: ", x$ntrain, " training points",
      if (!is.null(x$neval)) paste0(", ", x$neval, " evaluation points"), "\n", sep = "")
  if (!is.null(x$formula)) cat("Formula:", deparse1(x$formula), "\n")
  cat("Regression type:", x$regression, "\nBandwidth type:", x$type, "\nShared bandwidths\n")
  print(x$bandwidth, digits = digits)
  cat("\nCoefficients\n")
  print(x$coefficients, digits = digits)
  cat("Profiled CV mean squared error", format(x$CV, digits = digits),
      genGofStr(x), x$kernels, "\n")
  if (is.list(x$inference)) cat("Inference target:", x$inference$target, "\nVariance:",
                                x$inference$variance.method, "\n")
  invisible(x)
}
plot.pljointregression <- function(x, ..., shape = NULL) {
  if (!is.null(x[["shape", exact = TRUE]]) || !is.null(shape))
    return(.np_shape_plot(x, ..., shape = shape))
  bws <- x$bws
  attr(bws, "np.plot.fit") <- x
  .np_udens_resolution_run(.np_plot_call_method(.np_plot_plbandwidth_engine, bws = bws, ...,
                       .plot_dots_call = match.call(expand.dots = FALSE)$...,
                       .plot_context = "plot.pljointregression"))
}

.np_pljoint_search <- function(template, setup, start, degrees, candidate, d,
                               nmulti, seed, nomad.opts, search.engine, powell.maxeval,
                               start.controls, inner.nmulti, polish.control = NULL) {
  rhs <- .np_pljoint_rhs(d)
  bw.index <- seq_along(template$bw)
  bounds <- .npregbw_nomad_bw_bounds(template, setup, degree.search = degrees)
  if (!identical(template$type, "fixed") && !is.null(start)) {
    coordinates <- seq_along(setup$cont_idx)
    counts <- start[setup$cont_idx]
    if (any(counts < bounds$lower[coordinates] | counts > bounds$upper[coordinates]))
      stop("joint NN starting counts are outside the search bounds")
  }
  physical.bound <- function(point) {
    width <- .npregbw_nomad_point_to_bw(point, template, setup)
    if (isTRUE(template$scaling)) {
      if (identical(template$type, "fixed"))
        width[setup$cont_idx] <- width[setup$cont_idx] * setup$cont_scale
      width[setup$cat_idx] <- width[setup$cat_idx] * setup$ncatfac
    }
    setNames(width, names(d$z))
  }
  opt.value <- function(name, default) {
    if (is.null(start.controls[[name]])) default else start.controls[[name]]
  }
  initial <- .np_nomad_bw_restart_start_bounds(bounds, setup, opt.value, where = "joint CV")
  user.start <- if (!is.null(start)) .npregbw_nomad_bw_to_point(start, template, setup)
  bw.start <- .npregbw_nomad_complete_bw_start_point(user.start, bounds, setup,
                                                     initial = initial$initial, where = "joint CV")
  x0 <- c(bw.start, degrees$start.degree)
  lower <- c(bounds$lower, degrees$lower)
  upper <- c(bounds$upper, degrees$upper)
  free <- which(lower < upper)
  kind <- c(bounds$bbin, rep.int(1L, length(degrees$lower)))
  roles <- .np_nomad_coordinate_roles(bounds, degrees)
  start.lower <- c(initial$lower, degrees$lower)
  start.upper <- c(initial$upper, degrees$upper)
  degree.index <- length(bw.index) + seq_along(degrees$lower)
  # Plan polynomial degrees in the full basis, then project onto the coordinates
  # optimized by this solver. Fixed degrees still affect multivariate start policy.
  variable.degree <- which(degree.index %in% free)
  prepare.starts <- if (length(variable.degree)) function(starts) {
    degree.starts <- .np_lp_nomad_build_degree_starts(
      initial = degrees$start.degree, lower = degrees$lower, upper = degrees$upper,
      basis = degrees$basis, nobs = degrees$nobs, nmulti = nmulti,
      random.seed = seed, user_supplied = degrees$start.user)
    starts[, match(degree.index[variable.degree], free)] <- degree.starts[, variable.degree, drop = FALSE]
    starts
  }
  decode <- function(point) {
    full <- x0
    full[free] <- point
    width <- .npregbw_nomad_point_to_bw(full[bw.index], template, setup)
    degree <- if (length(degree.index)) as.integer(full[degree.index]) else template$degree
    candidate(width, degree)
  }
  .np_pljoint_run(d$z, rhs, function(rows) {
    profile <- .np_pljoint_evaluator(d, rhs, rows)
    rejects <- character()
    zero.radius <- FALSE
    recovery.evaluations <- 0L
    has.cells <- isTRUE(attr(rows, "np.pljoint.cells", exact = TRUE))
    ordinary.only <- FALSE
    incumbent <- Inf
    evaluate <- function(point, final = FALSE) {
      b <- decode(point)
      fit <- profile(b, final = final || ordinary.only)
      # A candidate can become the reported NOMAD or Powell incumbent only
      # on its ordinary row score. Grouping donors changes the rounding of
      # nearly cancelling residuals. In that case use ordinary rows for the
      # remainder of this search, within the same starts and solver budgets.
      if (has.cells && !final && !ordinary.only && fit$score < incumbent) {
        raw <- profile(b, final = TRUE)
        if (!isTRUE(all.equal(fit$score, raw$score, tolerance = 1e-12)))
          ordinary.only <<- TRUE
        fit <- raw
        incumbent <<- min(incumbent, fit$score)
      }
      list(objective = fit$score, degree = as.integer(b$degree), smoother = b,
           diagnostics = fit$diagnostics)
    }
    rejected <- function(e) {
      if (inherits(e, "np_nn_zero_radius")) zero.radius <<- TRUE
      rejects <<- c(rejects, conditionMessage(e))
      list(objective = .Machine$double.xmax, degree = integer(), admissible = FALSE)
    }
    objective <- function(point) {
      result <- tryCatch(evaluate(point), np_pljoint_invalid = rejected,
                         np_degree_candidate_invalid = rejected, np_nn_zero_radius = rejected)
      result$smoother <- NULL
      result
    }
    # The solver retains the NN recovery opportunity of the first start
    # when more starts are requested. Widen only an automatically generated, unbudgeted search whose
    # candidates actually lost donor support. Preserve the initial degree.
    recover <- function(point) {
      if (!zero.radius && !any(rejects == "joint CV: zero effective mass in a deleted row"))
        return(list(found = FALSE))
      full <- x0
      full[free] <- point
      continuous <- seq_along(setup$cont_idx)
      if (!length(continuous)) return(list(found = FALSE))
      if (!identical(template$type, "fixed")) {
        # Probe the existing widening schedule against the joint raw score.
        # The recovery changes counts only and retains the starting degree.
        caps <- pmin(nrow(d$z) - 2L, upper[continuous])
        if (any(caps < lower[continuous])) return(list(found = FALSE))
        recovery <- .np_nn_find_raw_valid_start(full, continuous, caps,
          raw.eval = function(candidate) objective(candidate[free])$objective,
          incumbent.caps = pmax(caps, nrow(d$z) - 1L))
        recovery.evaluations <<- recovery$evaluations
        if (isTRUE(recovery$found)) recovery$point <- recovery$point[free]
        return(recovery)
      }
      z <- d$z[setup$cont_idx]
      width <- full[continuous] * setup$cont_scale
      # The largest distance to a nearest distinct occurrence gives a start
      # just inside the supported region. A range-wide uniform kernel may
      # put NOMAD on a flat objective. Stream distances a row at a time.
      farthest <- 0
      for (i in seq_len(nrow(z))) {
        distance <- numeric(nrow(z))
        for (j in seq_along(z))
          distance <- pmax(distance, abs(z[[j]] - z[[j]][i]) / width[j])
        distance[i] <- Inf
        farthest <- max(farthest, min(distance))
      }
      # For a Gaussian product, keep the nearest donor's squared relative
      # weight in the normal double range without imposing a six-sigma cutoff.
      radius <- switch(template$ckertype, uniform = 1, epanechnikov = sqrt(5),
                       gaussian = sqrt(-log(.Machine$double.xmin) / length(continuous)))
      factor <- max(1, 1.05 * farthest / radius)
      full[continuous] <- pmin(upper[continuous], factor * full[continuous])
      list(found = any(full[free] != point), point = full[free])
    }
    failure.message <- function() {
      counts <- table(rejects)
      reasons <- if (length(counts))
        paste0(sub("^joint CV: ", "", names(counts)), " (", as.integer(counts), ")", collapse = ", ")
      else "no admissible evaluations"
      paste0("joint CV found no admissible bandwidth in this search: ", reasons)
    }
    certify <- function(point, score) {
      res <- evaluate(point, final = TRUE)
      if (!isTRUE(all.equal(res$objective, score, tolerance = 1e-12)))
        stop("joint CV winner failed raw score certification")
      # Refuse a numerically weak winner at publication. Penalizing it in
      # the objective would just move the optimum along the rank boundary.
      if (res$diagnostics$rank.without.ridge < ncol(d$x))
        .np_pljoint_invalid("selected bandwidth identifies at least one slope direction only by ridged delete-one rows")
      if (res$diagnostics$identification.ratio <= sqrt(.Machine$double.eps))
        .np_pljoint_invalid("selected bandwidth gives weakly identified slopes")
      res
    }
    finalize <- function(point, best_record, solution, interrupted) {
      if (interrupted) stop("interrupted joint CV search", call. = FALSE)
      res <- certify(point, best_record$objective)
      if (identical(search.engine, "nomad+powell")) {
        refined <- .np_pljoint_polish(point, roles[free], lower[free], upper[free],
                                      res, evaluate, certify, powell.maxeval, polish.control)
        res <- refined$fit
        res$polish <- refined$record
      }
      res
    }
    solver <- if (!length(free)) {
      # A deleted sample can have exactly one permissible NN count.
      # Score and certify it directly, without inventing a solver dimension.
      .np_nomad_normalize_user_opts(nomad.opts, "joint CV")
      point <- numeric()
      best <- objective(point)
      if (identical(best$admissible, FALSE)) stop(failure.message(), call. = FALSE)
      list(best = best, best_payload = finalize(point, best, NULL, FALSE),
           n.visits = 1L, restart.starts = list(), restart.results = list())
    } else .np_nomad_search(engine = search.engine, baseline_record = NULL,
      forward.objective.activity = TRUE,
      start_degree = template$degree, x0 = x0[free], lb = lower[free], ub = upper[free],
      coordinate.roles = roles[free], start.lower = start.lower[free],
      start.upper = start.upper[free], bbin = kind[free], nmulti = nmulti, random.seed = seed, nomad.opts = nomad.opts,
      nomad.inner.nmulti = inner.nmulti, prepare_starts = prepare.starts,
      eval_fun = objective, native.r.bridge = TRUE, preserve.eval.error = TRUE,
      recover_start = if (is.null(start) && !length(nomad.opts)) recover,
      recover_first_start = !identical(template$type, "fixed"),
      no.admissible.message = failure.message(),
      .rng.collective = FALSE,
      build_payload = finalize, progress_label = if (any(degree.index %in% free))
        .np_degree_search_label(search.engine) else .np_progress_bandwidth_title())
    selected <- solver$best_payload
    search <- list(engine = search.engine, objective = selected$objective, nobs = nrow(d$z),
           degree = solver$best$degree, evaluations = solver$n.visits + recovery.evaluations,
           rejected = table(rejects), starts = solver$restart.starts,
           diagnostics = selected$diagnostics,
           recovery.used = any(vapply(solver$restart.results, function(x) isTRUE(x$recovery), TRUE)),
           recovery.evaluations = recovery.evaluations,
           random.seed = seed, bounds = list(lower = lower, upper = upper),
           bandwidth.bounds = list(lower = physical.bound(bounds$lower),
                                   upper = physical.bound(bounds$upper)),
           controls = nomad.opts, free.coordinates = free, certified = TRUE)
    if (!is.null(selected$polish)) search$polish <- selected$polish
    list(smoother = selected$smoother, search = search)
  }, nn = !identical(template$type, "fixed"), reuse.cells = identical(template$type, "fixed") && identical(template$regtype, "lc") &&
       template$ckerorder == 2L && identical(template$ckerbound, "none") && identical(template$ckertype, "gaussian") &&
       identical(template$ukertype, "aitchisonaitken") &&
       !identical(npTreeMode(), "on"))
}

.np_pljoint_powell_control <- function(ftol = 1.490116e-7, tol = 1.490116e-4,
                                      small = 1.490116e-5, itmax = 10000L, powell.remin = FALSE) {
  list(ftol = npValidatePositiveFiniteNumeric(ftol, "ftol"),
       tol = npValidatePositiveFiniteNumeric(tol, "tol"),
       small = npValidatePositiveFiniteNumeric(small, "small"),
       itmax = npValidatePositiveInteger(itmax, "itmax"),
       remin = npValidateScalarLogical(powell.remin, "powell.remin"))
}

.np_pljoint_polish <- function(point, roles, lower, upper, direct, evaluate, certify, maxeval,
                               control = .np_pljoint_powell_control()) {
  real <- which(roles %in% c("continuous_fixed_scale", "categorical_lambda"))
  origin <- point[real]
  lo <- lower[real]
  hi <- upper[real]
  best.point <- point
  best <- direct$objective
  selected <- direct
  calls <- evaluations <- rejected <- 0L
  budget.hit <- FALSE
  reason <- "no improvement"

  if (!length(real)) {
    reason <- "no continuous coordinates"
  } else if (best == 0) {
    reason <- "zero incumbent score"
  } else {
    # Use scale-factor units for physical widths and a fraction of the
    # admissible interval for lambdas. Start toward the longer feasible side.
    step <- ifelse(roles[real] == "categorical_lambda", (hi-lo)/4, pmax(1, abs(origin))/4)
    step <- pmin(step, (hi-lo)/2) * ifelse(hi-origin >= origin-lo, 1, -1)
    value <- function(offset) {
      if (calls >= maxeval)
        stop(errorCondition("joint Powell evaluation budget reached", class = "np_pljoint_powell_budget"))
      if (calls && isTRUE(.np_progress_runtime$bandwidth_state$visible))
        .np_progress_bandwidth_activity_step(done = calls)
      calls <<- calls + 1L
      raw <- origin + step*offset
      if (any(!is.finite(raw))) return(1e40)
      trial <- point
      trial[real] <- pmax(lo, pmin(hi, raw))
      outside <- any(raw < lo | raw > hi)
      if (all(trial == point)) {
        score <- direct$objective
      } else if (all(trial == best.point)) {
        score <- best
      } else {
        evaluations <<- evaluations + 1L
        fit <- tryCatch(evaluate(trial), np_pljoint_invalid = identity,
                        np_degree_candidate_invalid = identity, np_nn_zero_radius = identity)
        if (inherits(fit, "condition")) {
          rejected <<- rejected + 1L
          return(1e40)
        }
        score <- fit$objective
        if (score < best) {
          best <<- score
          best.point <<- trial
        }
      }
      # A crossing samples the exact box face, but cannot take the solver
      # beyond it. Scale the solver score to the incumbent's response units.
      if (outside) 1e40 else min(score/direct$objective, 1e30)
    }
    parameters <- as.double(unlist(control[c("ftol", "tol", "small", "itmax")], use.names = FALSE))
    .np_nomad_with_powell_progress(direct$degree, {
      tryCatch({
        .Call(C_np_pljoint_powell, value, length(real), parameters)
        if (control$remin && calls < maxeval && best > 0) {
          origin <- best.point[real]
          step <- abs(step) * ifelse(hi-origin >= origin-lo, 1, -1)
          .Call(C_np_pljoint_powell, value, length(real), parameters)
        }
      }, np_pljoint_powell_budget = function(e) budget.hit <<- TRUE)
      list(num.feval = calls)
    }, best_record = direct)
    if (best < direct$objective) {
      verified <- tryCatch(certify(best.point, best), np_pljoint_invalid = identity,
                           np_degree_candidate_invalid = identity, np_nn_zero_radius = identity)
      if (inherits(verified, "condition")) {
        reason <- conditionMessage(verified)
      } else if (verified$objective < direct$objective) {
        selected <- verified
        reason <- "improved"
      }
    }
  }

  list(fit = selected,
       record = list(nomad.bandwidth = direct$smoother$bw, nomad.objective = direct$objective,
                     objective = selected$objective, accepted = identical(reason, "improved"),
                     reason = reason, calls = calls, evaluations = evaluations, rejected = rejected,
                     maxeval = maxeval, controls = control, budget.exhausted = budget.hit))
}
