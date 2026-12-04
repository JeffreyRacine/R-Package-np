test_that("copula bootstrap owns one temporary stream and recognizes legacy plots", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(90)
  d <- data.frame(x = rnorm(75), z = rnorm(75))
  fit <- npcopula(~ x + z, data = d, u = expand.grid(x = (1:3)/4, z = (1:3)/4))
  draw <- function(...) suppressWarnings(plot(fit, errors = "bootstrap", B = 49,
    band = "simultaneous", output = "data", view = "fixed", ...))
  before <- .Random.seed
  a <- draw()
  expect_identical(.Random.seed, before)
  set.seed(222)
  expect_identical(draw(random.seed = 42L)$panels, a$panels)
  expect_false(identical(draw(random.seed = 43L)$panels[[1]]$intervals,
                         a$panels[[1]]$intervals))
  expect_true(all(summary(a)$bands$seed_setting == "42"))
  a$request$seed_scope <- NULL
  expect_true(all(grepl("unrecorded", summary(a)$bands$seed_setting)))
  expect_error(draw(gaussian.draws = 99), "Gaussian controls")
  expect_error(draw(random.seed = -1), "non-negative")
})
