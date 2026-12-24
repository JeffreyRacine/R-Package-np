test_that("direct IV errors follow their fitted level, slope and evaluation sites", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  z <- seq(-1, 1, length.out = 32L)
  w <- z + 0.22 * sin(seq_along(z))
  y <- cos(2 * z) + 0.13 * sin(4 * w)
  at <- c(0.4, -0.25, -0.25)
  tune <- suppressWarnings(npregivderivbw(y, z, w, nmulti = 1L, iterate.max = 2L))
  original <- npregivderiv(tune)
  expect_error(gradients(original, se = TRUE), "standard errors")
  f <- npregivderiv(tune, zeval = at, se = TRUE)
  expect_equal(fitted(f), fitted(original), tolerance = 1e-8)
  expect_equal(f$phi.eval, as.numeric(npregivderivhat(tune, zeval = at, s = 0L, y = y, output = "apply")), tolerance = 1e-8)
  expect_true(all(is.finite(se(f))) && all(se(f) >= 0))
  expect_true(all(is.finite(gradients(f, se = TRUE))) && all(gradients(f, se = TRUE) >= 0))
  expect_equal(gradients(f, se = TRUE), f$phi.prime.se)
  panel <- plot(f, errors = "asymptotic", output = "data")$panels[[1L]]
  expect_equal(panel$values$std_error, as.numeric(f$phi.prime.eval.se)[order(at)])
  set.seed(461L)
  for (g in c(FALSE, TRUE)) {
    before <- .Random.seed
    one <- plot(f, gradients = g, errors = "asymptotic", neval = 1L, output = "data")
    expect_identical(.Random.seed, before)
    expect_true(is.finite(one$panels[[1L]]$values$std_error))
  }
  expect_error(plot(f, errors = "asymptotic", center = "bias-corrected", output = "data"), "raw regularized")
})
