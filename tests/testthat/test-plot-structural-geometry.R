test_that("explicit frozen pairs geometry cannot trigger a structural NN refit", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(571)
  d <- data.frame(x = rnorm(80), z = runif(80))
  d$y <- d$x + sin(5 * d$z) + rnorm(80, sd = .5)
  args <- list(errors = "bootstrap", center = "bias-corrected", bootstrap = "inid",
               B = 99L, band = "simultaneous", neval = 4L, output = "data",
               perspective = FALSE, random.seed = 617L,
               boot.control = np_boot_control(nonfixed = "frozen"))
  for (type in c("generalized_nn", "adaptive_nn")) {
    bw <- npscoefbw(y ~ x | z, data = d, bws = 22, bandwidth.compute = FALSE,
                    bwtype = type)
    for (object in list(bw, npscoef(bw))) {
      before <- .Random.seed
      expect_error(do.call(plot, c(list(x = object), args)), "recompute neighbour geometry")
      expect_identical(.Random.seed, before)
    }
  }
  fixed <- npscoefbw(y ~ x | z, data = d, bws = .24, bandwidth.compute = FALSE)
  frozen <- do.call(plot, c(list(x = fixed), args))
  args$boot.control <- np_boot_control(nonfixed = "exact")
  exact <- do.call(plot, c(list(x = fixed), args))
  expect_identical(lapply(frozen$panels, "[[", "intervals"),
                   lapply(exact$panels, "[[", "intervals"))
})
