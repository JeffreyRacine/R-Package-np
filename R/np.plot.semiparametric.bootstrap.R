# Conditioning on the resampled predictors changes even a linear fit's rows.
# Use the occupied-cell QR on the actual paired frequencies for each sample.
.np_plot_cell_pairs_refit <- function(design, count) {
  fit <- function(X, y, w, source = X) {
    root <- sqrt(w)
    norm <- .np_pljoint_col_norms(source * root)
    q <- .np_pljoint_identified_qr(X * root, norm, .Machine$double.eps * norm)$qr
    drop(qr.coef(q, root * y))
  }
  x <- design$x
  y <- design$y
  donors <- design$donors
  contrast <- design$contrast
  out <- numeric(nrow(contrast))
  if (design$common.slope) {
    id <- integer(nrow(x))
    for (j in seq_along(donors)) id[donors[[j]]] <- j
    size <- drop(.np_cat_profile_rowsum(matrix(count), id, length(donors)))
    if (any(size <= 0)) stop("a modifier cell is absent from the resample", call. = FALSE)
    xm <- .np_cat_profile_rowsum(x * count, id, length(donors)) / size
    ym <- drop(.np_cat_profile_rowsum(matrix(y * count), id, length(donors))) / size
    beta <- fit(x - xm[id, , drop = FALSE], y - ym[id], count, x)
    for (key in names(design$target)) {
      k <- design$target[[key]]
      j <- id[donors[[key]][1L]]
      out[k] <- contrast[k,1L] * (ym[j] - sum(xm[j,] * beta)) +
        drop(contrast[k,-1L,drop=FALSE] %*% beta)
    }
  } else {
    for (key in names(donors)) {
      ii <- donors[[key]]
      if (!any(count[ii] > 0))
        stop("a modifier cell is absent from the resample", call. = FALSE)
      coef <- fit(cbind(1, x[ii,,drop=FALSE]), y[ii], count[ii])
      k <- design$target[[key]]
      if (length(k)) out[k] <- drop(contrast[k,,drop=FALSE] %*% coef)
    }
  }
  out
}

.np_plot_cell_pairs_chunk <- function(design, first, last, B, law, blocklen) {
  count <- 1 + .np_bias_process_innovations(length(design$y), first, last, B, law, blocklen)
  ans <- matrix(0, ncol(count), nrow(design$contrast))
  for (j in seq_len(nrow(ans)))
    ans[j,] <- tryCatch(.np_plot_cell_pairs_refit(design, count[,j]), error = function(e)
      stop(sprintf("finite-cell pairs draw %d is unidentified: %s. Check within-cell support. For independent observations consider a wild bootstrap.",
        first + j - 1L, conditionMessage(e)), call. = FALSE))
  ans
}

# The same finite-grid draws feed every scope and respect all dependencies
# among displayed locations. Normal-SD uses the empirical marginal SD only.
.np_plot_structural_boot_bounds <- function(draws, center, band, interval, alpha) {
  B <- nrow(draws)
  m <- ncol(draws)
  se <- apply(draws, 2L, stats::sd)
  if (any(!is.finite(se)) || any(se <= 0))
    stop("structural bootstrap needs positive resampled variation", call. = FALSE)
  resolution <- NULL
  normal <- identical(interval, "normal-sd")
  scopes <- if (band == "all") c("pointwise","simultaneous","bonferroni") else band
  if (normal) {
    if (!identical(scopes, "pointwise")) stop("normal-SD bootstrap requires a pointwise scope", call. = FALSE)
    delta <- stats::qnorm(alpha / 2, lower.tail = FALSE) * se
    bands <- list(pointwise = cbind(lower = center - delta, upper = center + delta))
  } else if (interval == "percentile") {
    ci <- compute.bootstrap.quantile.bounds(draws, alpha, band)
    bands <- if (band == "all") ci else setNames(list(ci), band)
  } else {
    if (interval == "symmetric-sd") {
      pivots <- (t(draws) - center) / se
      lim <- .np_bias_limits(abs(pivots), rep.int(1L, m), alpha)$limits
    } else if (interval == "asymmetric-sd") {
      map <- data.frame(row = seq_len(m), target = 1L)
      state <- .np_band_tail_prepare(B, map, alpha)
      # Keep each replicate's extrema over the entire family. Only the
      # temporary standardized rows are local to a tile.
      room <- state$byte.limit - .np_band_tail_reserved(B, m, length(alpha))
      ids <- seq_len(B)
      if (8 * as.double(B) * m <= room) {
        pivots <- (t(draws) - center) / se
        state <- .np_band_tail_update(state, pivots, map, ids)
      } else {
        size <- min(floor(room / (8 * B)), max(1, floor(8 * 1024^2 / (8 * B))))
        if (size < 1) stop("tail tile exceeds declared byte budget", call. = FALSE)
        for (first in seq.int(1L, m, by = size)) {
          at <- seq.int(first, min(m, first + size - 1L))
          tile <- draws[, at, drop = FALSE]
          pivots <- (t(tile) - center[at]) / se[at]
          state <- .np_band_tail_update(state, pivots, map[at, , drop = FALSE], ids)
        }
      }
      tails <- .np_band_tail_finish(state)
      lim <- tails$limits
    } else stop("unrecognized structural bootstrap calibration", call. = FALSE)
    signed <- interval == "asymmetric-sd"
    resolution <- .np_band_resolution(B, rep.int(1L, m), alpha, rep.int(TRUE, m), scopes,
      signed = signed, simultaneous.index = if (signed) matrix(tails$kS, 1L))
    if (signed) resolution$calibration <- "separate-tails"
    bands <- lapply(.np_band_rank_invert(center, se, lim[scopes]), function(x)
      cbind(lower = x[,1L,1L], upper = x[,2L,1L]))
  }
  list(center = center, se = se, bands = bands, resolution = resolution)
}

.np_plot_cell_pairs_draws <- function(design, B, law, blocklen) {
  n <- length(design$y)
  size <- min(32L, .np_wild_chunk_size(n, B))
  .npRmpi_bootstrap_fanout_enabled(n=n, B=B, chunk.size=size, what="structural pairs")
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, size, with.seeds=FALSE)
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, function(task)
    invisible(.np_bias_process_innovations(n, task$start, task$start+task$bsz-1L,
                                            B, law, blocklen)),
    normal.draws=identical(law,"geom") && blocklen>1L)
  worker <- function(task, design, B, law, blocklen) {
    .npRmpi_bootstrap_use_task_rng(task)
    .np_plot_cell_pairs_chunk(design, task$start, task$start+task$bsz-1L, B, law, blocklen)
  }
  .npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out=nrow(design$contrast),
    what="structural pairs", profile.where="mpi.applyLB:structural-pairs",
    progress.label="Refitting structural pairs", design=design, B=B, law=law, blocklen=blocklen)
}

# Estimate each residual's magnitude from other donors in the (x,z) plane.
# Once k neighbours are strictly inside the search circle, points outside
# either coordinate window cannot improve the result. Break ties by row ID.
.np_plot_scoef_wild_rms <- function(x, z, residual) {
  design <- scale(cbind(x, z))
  n <- nrow(design)
  if (n < 3L || any(!is.finite(design)))
    stop("A local wild residual scale requires three donors and finite standardized coordinates.",
         call. = FALSE)
  k <- ceiling(sqrt(n))
  index <- lapply(1:2, function(j) order(design[, j], method = "radix"))
  sorted <- lapply(1:2, function(j) design[index[[j]], j])
  squares <- residual^2
  radius <- sqrt(k / n)
  result <- numeric(n)
  pending <- seq_len(n)
  while (length(pending)) {
    lo <- vapply(1:2, function(j)
      findInterval(design[pending, j] - radius, sorted[[j]], left.open = TRUE),
      integer(length(pending)))
    hi <- vapply(1:2, function(j)
      findInterval(design[pending, j] + radius, sorted[[j]]),
      integer(length(pending)))
    dim(lo) <- dim(hi) <- c(length(pending), 2L)
    found <- logical(length(pending))
    for (r in seq_along(pending)) {
      i <- pending[r]
      count <- hi[r, ] - lo[r, ]
      j <- which.min(count)
      if (count[j] <= k) next
      ids <- index[[j]][seq.int(lo[r, j] + 1L, hi[r, j])]
      distance2 <- (design[ids, 1L] - design[i, 1L])^2 +
        (design[ids, 2L] - design[i, 2L])^2
      inside <- ids != i & distance2 < radius^2
      if (sum(inside) < k) next
      ids <- ids[inside]
      nearest <- order(distance2[inside], ids, method = "radix")[seq_len(k)]
      result[i] <- sqrt(mean(squares[ids[nearest]]))
      found[r] <- TRUE
    }
    pending <- pending[!found]
    radius <- 2 * radius
  }
  sign(residual) * result
}
