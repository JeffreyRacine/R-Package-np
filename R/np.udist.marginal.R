# Certified signed range of the fixed-bandwidth continuous CDF contributions.
# The score interval targets their expectation at fixed bandwidth and target;
# smoothing bias and data-selected targets require separate coverage evidence.
.np_udist_marginal_range <- function(q, kernel = "gaussian2") {
  if (identical(kernel, "uniform2")) {
    lower <- .np_udist_uniform_cdf4(-sqrt(3/5))
    return(c(lower = lower, upper = 1-lower))
  }
  if (identical(kernel, "epanechnikov2")) {
    lower <- .np_udist_epanechnikov_cdf4(-sqrt(3/7))
    return(c(lower = lower, upper = 1-lower))
  }
  t <- sqrt(1 + 2/q)
  a <- pnorm(-t) - (q/2) * t * dnorm(t)
  c(lower = a, upper = 1 - a)
}

.np_udist_marginal_score <- function(center, n, q, alpha, bounds = .np_udist_marginal_range(q)) {
  lower <- bounds[[1L]]; span <- bounds[[2L]] - lower
  p <- (center - lower)/span
  if (any(!is.finite(p)) || any(p < 0 | p > 1))
    stop("CDF center outside certified contribution range", call. = FALSE)
  z <- qnorm(alpha/2, lower.tail = FALSE)
  denominator <- 1 + z*z/n
  midpoint <- (p + z*z/(2*n))/denominator
  radius <- z * sqrt(p*(1-p)/n + z*z/(4*n*n))/denominator
  cbind(lower = lower + span*(midpoint-radius),
        upper = lower + span*(midpoint+radius))
}

# Preserve the calibrated process and RNG. Only the deterministic marginal
# envelope and the minimum uniform outward nesting envelope change endpoints.
.np_udist_marginal_envelope <- function(answer, widths, n, q, alpha, kernel = "gaussian2",
                                        bounds = NULL, edges = integer(), percentiles = NULL) {
  if (is.null(bounds)) bounds <- .np_udist_marginal_range(q, kernel)
  center <- answer$center
  m <- length(center)
  answer$reference.bands <- answer$intervals
  answer$reference.critical <- answer$critical
  expansion <- numeric(length(alpha))
  for (k in seq_along(alpha)) {
    score <- .np_udist_marginal_score(center, n, q, alpha[k], bounds)
    lower <- center-widths$pointwise[, k]
    upper <- center+widths$pointwise[, k]
    lower.bonf <- center-widths$bonferroni[, k]
    upper.bonf <- center+widths$bonferroni[, k]
    if (!is.null(percentiles)) {
      a <- length(alpha)
      lower <- center + percentiles[, k]
      upper <- center + percentiles[, 2*a+k]
      lower.bonf <- center + percentiles[, a+k]
      upper.bonf <- center + percentiles[, 3*a+k]
      if ("pointwise" %in% names(answer$reference.bands))
        answer$reference.bands$pointwise[, , k] <- cbind(lower, upper)
      if ("bonferroni" %in% names(answer$reference.bands))
        answer$reference.bands$bonferroni[, , k] <- cbind(lower.bonf, upper.bonf)
    }
    point <- cbind(pmin(lower, score[, 1L]), pmax(upper, score[, 2L]))
    if (length(edges)) point[edges, ] <- center[edges]
    joint <- max(widths$simultaneous[, k], center-point[, 1L],
                 point[, 2L]-center)
    simultaneous <- cbind(center-joint, center+joint)
    bonferroni <- cbind(pmin(lower.bonf, simultaneous[, 1L]),
                        pmax(upper.bonf, simultaneous[, 2L]))
    if (length(edges)) {
      simultaneous[edges, ] <- center[edges]
      bonferroni[edges, ] <- center[edges]
    }
    if (m-length(edges) <= 1L) simultaneous <- bonferroni <- point
    expansion[k] <- max(center-simultaneous[, 1L], simultaneous[, 2L]-center) -
      max(widths$simultaneous[, k])
    endpoints <- list(pointwise = point, simultaneous = simultaneous,
                      bonferroni = bonferroni)
    for (band in names(answer$intervals)) {
      answer$intervals[[band]][, , k] <- endpoints[[band]]
      answer$critical[[band]][, k] <- pmax(center-endpoints[[band]][, 1L],
                                           endpoints[[band]][, 2L]-center)
    }
  }
  if (!is.null(percentiles)) {
    answer$settings$percentile.orientation <- "quantiles of corrected resampled CDFs"
    answer$settings$joint.calibration <- "maximum absolute centered CDF displacement"
    answer$reference.critical <- lapply(answer$reference.bands, function(z) {
      pmax(matrix(center-z[, 1L, ], m, length(alpha)),
           matrix(z[, 2L, ]-center, m, length(alpha)))
    })
  }
  answer$settings$marginal.calibration <- "signed-contribution score envelope"
  answer$settings$marginal.range <- bounds
  answer$settings$marginal.target <- "fixed-bandwidth contribution expectation"
  answer$settings$nesting.expansion <- expansion
  answer
}
