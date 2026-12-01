test_that("component extrema respect unrestricted nuisance directions", {
  skip_if_not_installed("lpSolveAPI")
  # Latent mean a + b measured at two predictor values, across a bounded a.
  H <- rbind(c(1, -1), c(1, 1))
  A <- rbind(c(1, 0), H, -H)
  out <- .np_shape_component_extrema(A, c(1, 0, 0, -1, -2), H)
  expect_identical(out$status, "available")
  expect_equal(out$lower, c(0, 1), tolerance = 1e-8)
  expect_equal(out$upper, c(1, 2), tolerance = 1e-8)
  empty <- .np_shape_component_extrema(A, c(2, 0, 0, -1, -2), H)
  expect_identical(empty$status, "empty")
})

test_that("Gaussian density variability follows from a sample-wide identity", {
  s <- list(weights = rep(1, 3), bounds = list(lower = list(list(kind = "scalar"))),
            nodes = data.frame(lower = 0, upper = Inf))
  bw <- list(bandwidth = list(x = 0.5))
  expect_true(.np_shape_density_band_identity(s, bw))
  s$constraint <- "unimodal"
  expect_false(.np_shape_density_band_identity(s, bw))
  s$constraint <- NULL
  s$nodes$upper <- 0.1
  expect_false(.np_shape_density_band_identity(s, bw))
})
