test_that("standalone corrected joint CDF Bonferroni honors the Gaussian budget", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(202)
  d <- data.frame(x = runif(200))
  fit <- npudist(~x, data = d)
  get.band <- function(scope, center = "bias-corrected")
    plot(fit, center = center, errors = "asymptotic", band = scope,
         gaussian.draws = 199L, neval = 9L, output = "data")
  before <- .Random.seed
  one <- get.band("bonferroni")
  all <- get.band("all")
  expect_identical(.Random.seed, before)
  a <- one$panels[[1L]]$intervals
  b <- all$panels[[1L]]$intervals
  i <- b$band == "bonferroni"
  expect_equal(sum(i), 9L)
  expect_equal(a$lower, b$lower[i])
  expect_equal(a$upper, b$upper[i])
  expect_error(get.band("pointwise"), "gaussian.draws")
  expect_error(get.band("bonferroni", "estimate"), "gaussian.draws")
})
