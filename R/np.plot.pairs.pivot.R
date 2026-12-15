# Standardized, centered influence rows on the same cases. Share each
# count vector across the numerator, its second moment and every site.
.np_plot_pair_pivot <- function(A, B, rank, seed, adaptive = FALSE) {
  draw <- .np_bias_stream(seed,
    .np_bias_process_draws(rbind(A, A^2), B, "inid", NULL))
  j <- seq_len(nrow(A))
  root <- abs(draw$value[j, , drop = FALSE])
  if (adaptive) {
    second <- 1 + draw$value[length(j) + j, , drop = FALSE]
    shift <- root^2 / ncol(A)
    variance <- second - shift
    # The centered count contractions have length n. At collapse their
    # subtraction can leave a positive residual larger than a fixed ulp test.
    resolution <- (8 * ncol(A) + 64) * .Machine$double.eps * (1 + abs(second) + shift)
  } else {
    variance <- 1 + draw$value[length(j) + j, , drop = FALSE] - root^2 / ncol(A)
    resolution <- 64 * .Machine$double.eps
  }
  # Unknown absolute roots have upper endpoint infinity. Keep their
  # exact positions in the family maximum, including a zero over zero.
  bad <- !is.finite(variance) | !is.finite(root) | variance <= resolution
  if (any(bad)) variance[bad] <- 1
  if (adaptive) original <- root
  root <- root / sqrt(variance)
  if (any(bad)) root[bad] <- Inf
  marginal <- apply(root, 1L, function(v) sort.int(v, partial = rank)[rank])
  maximum <- apply(root, 2L, max)
  if (adaptive)
    return(list(end = draw$end, unresolved = colSums(bad) > 0, original = original,
                marginal = marginal, maximum = maximum))
  list(end = draw$end, unresolved = colSums(bad) > 0,
       marginal = marginal, maximum = maximum)
}

# A later tile can make the joint rank infinite. Retain the alternate
# marginal ranks and running maximum on the identical counts.
.np_plot_pair_alternate <- function(x, draw, ii, rank, retain) {
  if (!retain && sum(draw$unresolved) <= length(draw$maximum) - rank)
    return(NULL)
  z <- draw$original
  if (is.null(x)) x <- list(point = numeric(), maximum = numeric(ncol(z)))
  x$point[ii] <- apply(z, 1L, function(v) sort.int(v, partial = rank)[rank])
  x$maximum <- pmax(x$maximum, apply(z, 2L, max))
  x
}

# Reference occupancy of equally influential cases. This is a concentration
# diagnostic, not the actual probability of an undefined variance.
.np_plot_pair_concentrated <- function(effective, n, alpha) {
  any(effective <= -n * expm1(log(alpha) / n))
}
