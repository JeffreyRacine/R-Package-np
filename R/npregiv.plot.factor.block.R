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
  refits <- .np_plot_structural_refit_draws(data$n, m + 1L, request$B, request$bootstrap, block,
    .np_iv_factor_block_chunk, list(observations=data$observations, k=data$k, at=at, center=local.center,
                                    rows=rows, block=block), "Refitting categorical IV blocks")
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
