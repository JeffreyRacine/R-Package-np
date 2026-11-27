# Each column is a complete ordered-pairs resample over the target tile.
.np_plot_ordered_pairs_sd <- function(draws, alpha, family.size, asymmetric, joint,
                                      context = "conditional block") {
  m <- nrow(draws)
  scales <- cuts <- matrix(0, m, 2L)
  se <- numeric(m)
  maximum <- if (joint) numeric(ncol(draws))
  probabilities <- c(1-alpha, 1-alpha/family.size)
  for (i in seq_len(m)) {
    root <- draws[i, ]
    largest <- max(abs(root))
    if (!is.finite(largest))
      stop(paste("nonfinite", context, "bootstrap error"), call. = FALSE)
    if (largest == 0) next
    root <- root / largest
    se[i] <- largest * sd(root)
    positive <- pmax(root, 0)
    negative <- pmax(-root, 0)
    if (asymmetric) {
      rms <- function(v) {
        peak <- max(v)
        if (peak == 0) return(0)
        peak * sqrt(2 * mean((v / peak)^2))
      }
      unit <- c(rms(positive), rms(negative))
    } else {
      unit <- rep(sd(root), 2L)
    }
    scales[i, ] <- largest * unit
    if ((any(positive > 0) && scales[i, 1L] == 0) ||
        (any(negative > 0) && scales[i, 2L] == 0))
      stop(paste("nonzero", context, "error with unresolved SD scale"), call. = FALSE)
    if (unit[1L] > 0) positive <- positive / unit[1L]
    if (unit[2L] > 0) negative <- negative / unit[2L]
    pivot <- pmax(positive, negative)
    cuts[i, ] <- unname(quantile(pivot, probabilities, type = 1L))
    if (joint) maximum <- pmax(maximum, pivot)
  }
  list(se = se, scales = scales, cuts = cuts, maximum = maximum)
}
