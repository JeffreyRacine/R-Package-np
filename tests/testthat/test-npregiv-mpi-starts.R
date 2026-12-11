test_that("IV restarts reproduce the coordinator's fit with different worker RNG kinds", {
  prior <- .np_rng_scope_capture_local()
  on.exit(.np_rng_scope_restore(prior), add = TRUE)
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)

  set.seed(3571L)
  w <- factor(rep(1:3, each = 25))
  z <- ordered(1L + as.integer(runif(75) < c(.14, .48, .88)[w]))
  d <- data.frame(y = as.integer(z) + .35 * rnorm(75), z = z, w = w)
  fit <- function() suppressWarnings(npregiv(y ~ z | w, data = d,
    method = "Tikhonov", regtype = "lc", nmulti = 2L, random.seed = 91L))

  .npRmpi_bcast_cmd_expr(quote(set.seed(71L, kind = "L'Ecuyer-CMRG")),
                         caller.execute = TRUE)
  reference <- fit()
  .npRmpi_bcast_cmd_expr(quote(if (mpi.comm.rank(1L) > 0L)
    set.seed(31L, kind = "Mersenne-Twister")), caller.execute = TRUE)
  seed <- .Random.seed
  actual <- fit()
  expect_identical(.Random.seed, seed)
  expect_identical(npregivbw(actual)$path, npregivbw(reference)$path)
  expect_identical(actual$phi, reference$phi)
})
