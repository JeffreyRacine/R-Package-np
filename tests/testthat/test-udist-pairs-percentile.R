test_that("fixed corrected CDF percentiles use signed resampled CDF quantiles", {
  x <- data.frame(x = c(.13, .18, .27, .36, .71, .88))
  b <- npudistbw(dat = x, bws = .12, bandwidth.compute = FALSE,
                 ckertype = "beta", ckerbound = "fixed", ckerlb = 0, ckerub = 1)
  state <- .np_udist_bc_prepare(b, x, allow.compact = TRUE)
  grid <- data.frame(x = c(0, .11, .29, .58, 1))
  J <- .np_udist_bc_rows(state, grid)$corrected
  B <- 100L
  alpha <- c(.05, .10)
  set.seed(97)
  counts <- rmultinom(B, nrow(x), rep(1/nrow(x), nrow(x)))
  draws <- J %*% counts/nrow(x)
  ending <- .Random.seed
  set.seed(97)
  ans <- .np_udist_joint_inference(state, grid, law = "inid", B = B, alpha = alpha,
                                   tile = 2L, calibration = "pairs-percentile")
  expect_identical(.Random.seed, ending)
  for (i in seq_along(alpha)) {
    for (scope in c("pointwise", "bonferroni")) {
      p <- alpha[i]/(2 * if (scope == "bonferroni") 3 else 1)
      q <- t(apply(draws, 1L, quantile, probs = c(p, 1-p), names = FALSE, type = 1L))
      expect_equal(unname(ans$reference.bands[[scope]][, , i]), unname(q), tolerance = 2e-15)
    }
    for (scope in names(ans$intervals)) {
      expect_equal(unname(ans$intervals[[scope]][c(1, 5), , i]), cbind(c(0, 1), c(0, 1)))
    }
  }
  expect_error(.np_udist_joint_inference(state, grid, law = "geom", B = B,
                                          calibration = "pairs-percentile"), "requires corrected inid")
  before <- .Random.seed
  for (calibration in c("absolute", "pairs-percentile")) {
    deterministic <- .np_udist_joint_inference(state, grid[c(1, 5), , drop = FALSE],
      law = "inid", B = B, alpha = alpha, calibration = calibration)
    expect_identical(.Random.seed, before)
    expect_identical(deterministic$settings$draws, 0L)
    for (bounds in deterministic$intervals)
      for (i in seq_along(alpha))
        expect_equal(unname(bounds[, , i]), cbind(c(0, 1), c(0, 1)))
  }
})
