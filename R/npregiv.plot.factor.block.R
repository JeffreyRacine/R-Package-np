# Draw circular blocks in the same order as the plotting bootstrap. A rank
# preparing seed states needs the random starts and lengths only.
.np_iv_block_sampler <- function(n, law, block) {
  if (block == 1L) {
    return(function(first, last, expand = TRUE) {
      starts <- sample.int(n, as.double(n) * (last - first + 1L), replace = TRUE)
      if (expand) matrix(starts, nrow = n)
    })
  }
  if (law == "fixed") {
    nblocks <- ceiling(n / block)
    positions <- seq_len(n) - 1L
    segment <- positions %/% block + 1L
    offset <- positions %% block
    return(function(first, last, expand = TRUE) {
      starts <- sample.int(n, nblocks * (last - first + 1L), replace = TRUE)
      if (expand) {
        starts <- matrix(starts, nrow = nblocks)[segment, , drop = FALSE]
        starts[] <- as.integer(1 + (as.double(starts) - 1 + offset) %% n)
        starts
      }
    })
  }
  draw.one <- function(expand) {
    total <- 0
    used <- 0L
    if (expand) lengths <- integer(n)
    while (total < n) {
      block.size <- min(1 + stats::rgeom(1L, 1 / block), n - total)
      used <- used + 1L
      if (expand) lengths[used] <- block.size
      total <- total + block.size
    }
    starts <- sample.int(n, used, replace = TRUE)
    if (expand) {
      lengths <- lengths[seq_len(used)]
      as.integer(1 + (as.double(rep.int(starts, lengths)) - 1 + (sequence(lengths) - 1L)) %% n)
    }
  }
  function(first, last, expand = TRUE) {
    if (expand) {
      indices <- matrix(0L, n, last - first + 1L)
      for (j in seq_len(ncol(indices))) indices[, j] <- draw.one(TRUE)
      indices
    } else {
      for (j in seq.int(first, last)) draw.one(FALSE)
      invisible(NULL)
    }
  }
}

# Advance the coordinator to the next replicate without constructing index
# vectors. The final window can overrun the stopping point. Replay only that
# window before sampling starts, so the workers get the literal serial stream.
.np_iv_geom_advance <- function(n, block) {
  remaining <- n
  used <- 0
  while (remaining > 0) {
    count <- min(1024, ceiling(remaining / block) + 2)
    checkpoint <- c(get(".Random.seed", .GlobalEnv, inherits = FALSE))
    lengths <- 1 + stats::rgeom(count, 1 / block)
    ends <- cumsum(lengths)
    if (ends[count] >= remaining) {
      needed <- which(ends >= remaining)[1L]
      if (needed < count) {
        assign(".Random.seed", checkpoint, .GlobalEnv)
        stats::rgeom(needed, 1 / block)
      }
      used <- used + needed
      break
    }
    used <- used + count
    remaining <- remaining - ends[count]
  }
  sample.int(n, used, replace = TRUE)
  invisible(NULL)
}

.np_iv_factor_block_worker <- function(task, n, law, block, context) {
  previous <- options(npRmpi.autodispatch.context = TRUE)
  on.exit(options(previous))
  .npRmpi_bootstrap_use_task_rng(task)
  draw <- .np_iv_block_sampler(n, law, block)
  indices <- draw(task$start, task$start + task$bsz - 1L)
  .np_plot_with_local_compiled_eval(do.call(.np_iv_factor_block_chunk,
      c(context, list(indices = indices, first = task$start))))
}

.np_iv_factor_block_draws <- function(n, B, law, block, context) {
  label <- "Refitting categorical IV blocks"
  ranks <- .npRmpi_bootstrap_worker_count() + 1L
  size <- min(64L, .np_wild_chunk_size(n, B), max(1L, ceiling(B / (2 * ranks))))
  .npRmpi_bootstrap_fanout_enabled(n = n, B = B, chunk.size = size, what = label)
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, size, with.seeds = FALSE)
  draw <- .np_iv_block_sampler(n, law, block)
  advance <- function(task) draw(task$start, task$start + task$bsz - 1L, expand = FALSE)
  geometric <- identical(law, "geom") && block > 1L
  if (geometric && n / block >= 32) {
    # Only these generators have their full state in the standard seed.
    kind <- RNGkind()
    if (kind[1L] %in% c("Mersenne-Twister", "L'Ecuyer-CMRG") && kind[2L] == "Inversion")
      advance <- function(task) {
        for (j in seq_len(task$bsz)) .np_iv_geom_advance(n, block)
      }
  }
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, advance, normal.draws = geometric)
  .npRmpi_bootstrap_run_fanout(tasks, .np_iv_factor_block_worker, ncol.out = length(context$at) + 1L,
    what = label, profile.where = "mpi.applyLB:structural-refit", progress.label = label,
    n = n, law = law, block = block, context = context)
}

# Case derivatives of the complete Fuller estimating equation include both
# category margins and the estimated first-stage probabilities.
.np_iv_factor_fuller_rows <- function(data) {
  k <- data$k
  r <- 1 / (data$n - k)
  counts <- data$moment
  nw <- rowSums(counts)
  probability <- counts / nw
  X <- diag(k)[data$iz, , drop=FALSE]
  e <- data$response - data$local.center[data$iz]
  conditional <- (drop(rowsum(e, data$iw)) / nw)[data$iw]
  scores <- (1 - r) * (X * conditional + probability[data$iw, , drop=FALSE] * (e - conditional)) + r * X * e
  solve((1 - r) * crossprod(counts, probability) + diag(r * colSums(counts), k), t(scores))
}

# Factor the Bartlett long-run covariance into chronological, overlapping
# block sums. Zero extension includes the partial blocks at both ends.
.np_iv_factor_block_sums <- function(rows, block) {
  n <- ncol(rows)
  ends <- seq_len(n + block - 1L)
  upper <- 1L + pmin.int(ends, n)
  lower <- 1L + pmax.int(ends - block, 0L)
  vapply(seq_len(nrow(rows)), function(j) {
    x <- rows[j, ]
    totals <- c(0, cumsum(x - mean(x)))
    (totals[upper] - totals[lower]) / sqrt(block)
  }, numeric(length(ends)))
}

.np_iv_factor_block_chunk <- function(observations, k, at, center, rows, block, indices, first) {
  fit <- .np_iv_factor_pairs_refit(observations, k, indices, first, report.rank=TRUE)
  ans <- matrix(0, ncol(indices), length(at) + 1L)
  for (j in seq_len(ncol(indices))) {
    sums <- .np_iv_factor_block_sums(rows[, indices[, j], drop=FALSE], block)
    scale <- sqrt(colSums(sums * sums))
    if (any(!is.finite(scale) | scale <= 0))
      stop(sprintf("categorical IV block draw %d has no positive chronological scale for every displayed level",
                   first + j - 1L), call.=FALSE)
    ans[j, seq_along(at)] <- abs(fit[j, at] - center) / scale
  }
  ans[, length(at) + 1L] <- fit[, k + 1L]
  ans
}

.np_iv_factor_block <- function(z, w, y, grid, request) {
  data <- .np_iv_factor_pairs_setup(z, w, y, grid)
  at <- data$at
  m <- length(at)
  block <- request$block_length
  rows <- .np_iv_factor_fuller_rows(data)[at, , drop=FALSE]
  sums <- .np_iv_factor_block_sums(rows, block)
  covariance <- crossprod(sums)
  scale <- sqrt(diag(covariance))
  if (any(!is.finite(scale) | scale <= 0))
    stop("categorical IV block bands require positive long-run variation in every displayed level", call.=FALSE)
  local.center <- data$local.center[at]
  refits <- .np_iv_factor_block_draws(data$n, request$B, request$bootstrap, block,
    list(observations=data$observations, k=data$k, at=at, center=local.center, rows=rows, block=block))
  groups <- rep.int(1L, m)
  limits <- .np_bias_limits(t(refits[, seq_len(m), drop=FALSE]), groups, request$alpha)$limits
  scopes <- if (request$band == "all") names(limits) else request$band
  center <- local.center + data$location[at]
  bounds <- .np_band_rank_invert(center, scale, limits[scopes])
  bands <- lapply(bounds, function(x) matrix(x[, , 1L], nrow=m, ncol=2L,
                                             dimnames=list(NULL,c("lower","upper"))))
  list(center=center, se=scale, covariance=covariance, bands=bands,
       rank_deficient_draws=as.integer(sum(refits[, m + 1L])),
       resolution=.np_band_resolution(request$B, groups, request$alpha, rep(TRUE,m), scopes),
       settings=list(studentization="Bartlett long-run SD of chronologically resampled Fuller case influences"))
}
