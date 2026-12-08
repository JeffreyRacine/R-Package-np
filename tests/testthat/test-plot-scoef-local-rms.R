test_that("the signed local wild scale reproduces ordered leave-one-out neighbours", {
  x <- c(0, 0, 0, 1, 1, 2, 3, 4)
  z <- c(1, 1, 1, 2, 1, 3, 4, 2)
  residual <- c(1, -2, 3, -4, 1, 0, -1, 2)
  design <- scale(cbind(x, z))
  expected <- vapply(seq_along(x), function(i) {
    distance <- rowSums(sweep(design, 2L, design[i, ])^2)
    distance[i] <- Inf
    ids <- order(distance)[seq_len(ceiling(sqrt(length(x))))]
    sign(residual[i]) * sqrt(mean(residual[ids]^2))
  }, numeric(1L))
  expect_equal(.np_plot_scoef_wild_rms(x, z, residual), expected)
  expect_equal(.np_plot_scoef_wild_rms(x, z, -residual), -expected)
})
