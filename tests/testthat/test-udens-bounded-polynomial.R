test_that("the density contrast differentiates the local CDF polynomial in physical units", {
  # The midpoint rule integrates over a uniform probability scale. A beta(3,2)
  # CDF belongs to z + z(1-z) P3 and is reproduced in the population.
  p <- (seq_len(1000L) - .5) / 1000L
  x <- qbeta(p, 3, 2)
  g <- c(.12, .36, .81)
  for (kernel in c("gaussian", "epanechnikov", "uniform")) {
    fit <- .np_finite_cdf_rows(x, g, .35, kernel, density = TRUE)
    expect_lt(max(abs(rowMeans(fit) - dbeta(g, 3, 2))), .002)
    expect_error(.np_finite_cdf_rows(x, c(0,1), .35, kernel, density = TRUE), "strictly inside")
  }
  original <- data.frame(v = 3 + 7*x)
  bw <- npudensbw(dat = original, bws = .35*7, bandwidth.compute = FALSE,
                  ckerbound = "fixed", ckerlb = 3, ckerub = 10)
  s <- .np_udist_finite_prepare(bw, original, "bias-corrected", "asymptotic", "inid", NULL, density = TRUE)
  f <- .np_udist_finite_inference(s, data.frame(v=3 + 7*g), .05, 99L, "pointwise", TRUE)
  expect_lt(max(abs(7*f$center - dbeta(g, 3, 2))), .002)
  expect_equal(f$intervals$pointwise[,1L,1L], f$center - qnorm(.975)*f$se)
  expect_error(.np_udist_finite_inference(s, data.frame(v=10), .05, 99L, "pointwise", TRUE), "strictly inside")
})

