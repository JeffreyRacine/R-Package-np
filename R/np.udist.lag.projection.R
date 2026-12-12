# Additional uncertainty along the direction of serial changes in scale.
# The empirical null moments are conditional on the observed folded ranks.
.np_udist_lag_projection <- function(x, blocklen, law) {
  n <- length(x)
  if (n < 6L) return(NULL)
  z <- rank(x) - (n + 1)/2
  if (!any(z != 0)) return(NULL)
  u <- abs(z) - mean(abs(z))
  u <- u - z * (sum(z*u)/sum(z*z))
  size <- sqrt(sum(u*u))
  if (size <= 1e-10) return(NULL)
  u <- u / size

  k <- seq_len(n - 1L)
  H <- ceiling(sqrt(n))
  kernel <- 2 * pmax(0, 1-k/(2*H)) - pmax(0, 1-k/H)
  L <- as.double(blocklen)
  reference <- if (law == "fixed")
    ((n %/% L) * pmax(0, L-k) + pmax(0, n %% L-k))/n else
    (1-k/n) * (1-1/L)^k
  a <- kernel - reference
  a <- c(0, a + rev(a))
  s <- sum(a)
  p <- sum(u^4)
  N <- as.double(n)
  Q <- N * sum(a^2)
  mu <- -s/(N-1)
  second <- (2*Q*(1-p) + 4*(N*s^2-Q)*(2*p-1)/(N-2) +
      (N^2*s^2-4*N*s^2+2*Q)*(3-6*p)/((N-2)*(N-3)))/(N*(N-1))
  sd <- sqrt(max(0, second-mu^2))
  if (!is.finite(sd) || sd <= 0) return(NULL)
  # Zero pad to avoid a slow transform at large prime sample sizes.
  m <- stats::nextn(2*n-1L)
  tr <- function(y) stats::fft(c(y, numeric(m-n)))
  v <- Re(stats::fft(tr(a)*tr(u), inverse = TRUE))/m
  v <- v[seq_len(n)] + c(v[n+k], 0)
  d <- sum(u*v)
  threshold <- max(0, mu + stats::qnorm(.95)*sd)
  list(direction = if (d > threshold) v/sqrt(d) else NULL,
       contrast = d, threshold = threshold, window = H)
}
