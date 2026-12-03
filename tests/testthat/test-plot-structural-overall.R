test_that("component bandwidths retain the overall grid target", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(813)
  d <- data.frame(x = rnorm(80), z = runif(80), y = rnorm(80))
  b <- npscoefbw(y ~ x | z, data = d, bws = .24, bandwidth.compute = FALSE)
  grid <- function(bw)
    plot(bw, output = "data", errors = "asymptotic", center = "bias-corrected",
         coef = TRUE, coef.index = 2L, band = "pointwise", neval = 5L, perspective = FALSE)
  expected <- grid(b)
  b$bw.fitted <- matrix(c(.19, .31), nrow = 1L)
  before <- .Random.seed
  expect_warning(actual <- grid(b), "noniterated smooth-coefficient fit")
  expect_identical(before, .Random.seed)
  expect_equal(actual$panels, expected$panels, tolerance = 1e-10)
  expect_true(any(grepl("noniterated grid fit", capture.output(print(summary(actual))))))
})
