# Standardized, centered influence rows on the same cases. Share each
# count vector across the numerator, its second moment and every site.
.np_plot_pair_pivot <- function(A, B, rank, seed) {
  draw <- .np_bias_stream(seed,
    .np_bias_process_draws(rbind(A, A^2), B, "inid", NULL))
  j <- seq_len(nrow(A))
  root <- abs(draw$value[j, , drop = FALSE])
  variance <- 1 + draw$value[length(j) + j, , drop = FALSE] - root^2 / ncol(A)
  # Unknown absolute roots have upper endpoint infinity. Keep their
  # exact positions in the family maximum, including a zero over zero.
  bad <- !is.finite(variance) | !is.finite(root) | variance <= 64 * .Machine$double.eps
  if (any(bad)) variance[bad] <- 1
  root <- root / sqrt(variance)
  if (any(bad)) root[bad] <- Inf
  list(end = draw$end, unresolved = colSums(bad) > 0,
       marginal = apply(root, 1L, function(v) sort.int(v, partial = rank)[rank]),
       maximum = apply(root, 2L, max))
}
