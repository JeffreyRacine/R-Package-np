test_that("a rank-one smooth-coefficient neighbourhood takes the fitted ridge path", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(352)
  n <- 150L
  z <- runif(n)
  x <- 10 * (rbinom(n, 1, .2) + 1)
  y <- 2*x + sin(2*pi*z) + rnorm(n, sd = .3)
  d <- data.frame(x, z, y)
  h <- 0.065686080943434977
  bw <- npscoefbw(y ~ x | z, data = d, bws = h, ckertype = "uniform",
                  bandwidth.compute = FALSE)
  # Remove the second regressor level locally. Keep it elsewhere.
  keep <- abs(z - .8) > h | seq_len(n) %in% c(2, 17, 61, 68, 119, 132)
  local <- keep & abs(z - .8) <= h
  expect_true(sum(local) > 1L)
  predict.at <- function(i) npscoef(bws = bw, txdat = d[i, "x", drop = FALSE],
    tzdat = d[i, "z", drop = FALSE], tydat = y[i], exdat = data.frame(x = 12),
    ezdat = data.frame(z = .8), iterate = FALSE)$mean
  # With only one local design row, the intercept anchor gives the local mean.
  expect_equal(as.numeric(predict.at(which(keep))), mean(y[local]), tolerance = 1e-9)
  expect_equal(as.numeric(predict.at(rev(which(keep)))), mean(y[local]), tolerance = 1e-9)
})
