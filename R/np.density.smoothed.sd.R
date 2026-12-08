# Variance of a corrected kernel contribution under a Gaussian mixture with
# one component per donor and pilot bandwidth equal to the fitted bandwidth.
.np_density_smoothed_sd <- function(state, grid, tile) {
  x <- state$x[[1L]]
  h <- as.double(state$h)
  n <- length(x)
  # Positive quadrature for E{Var(K_bc | donor)}. The second moment about
  # its analytic conditional mean avoids subtraction of nearly equal moments.
  rule <- matrix(0, 48L, 48L)
  k <- seq_len(nrow(rule)-1L)
  rule[cbind(k, k+1L)] <- sqrt(k)
  quadrature <- eigen(rule+t(rule), symmetric=TRUE)
  weights <- quadrature$vectors[1L, ]^2
  locations <- grid[[1L]]
  answer <- numeric(length(locations))
  for (first in seq.int(1L, length(locations), by=tile)) {
    ii <- seq.int(first, min(length(locations), first+tile-1L))
    u <- outer(locations[ii], x, "-")/h
    z <- u/sqrt(2)
    mu <- dnorm(z)*(1.25-.25*z^2)/(sqrt(2)*h)
    between <- rowMeans((mu-rowMeans(mu))^2)/n
    within <- numeric(length(ii))
    for (j in which(weights > 0)) {
      z <- u-quadrature$values[j]
      donor <- dnorm(z)*(1.5-.5*z^2)/h
      within <- within+weights[j]*rowMeans((donor-mu)^2)
    }
    answer[ii] <- sqrt(between+within/n)
  }
  if (any(!is.finite(answer) | answer <= 0))
    .np_bias_unavailable("the smoothed donor population requires positive finite variance", "scale")
  answer
}
