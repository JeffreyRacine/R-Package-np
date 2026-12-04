test_that("automatic smooth-coefficient ridge uses fitted moment units", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(352)
  n <- 150L
  z <- runif(n)
  x <- 10 * (rbinom(n, 1, .2) + 1)
  w <- sin(seq_len(n))
  y <- 2*x + sin(2*pi*z) + rnorm(n, sd = .3) + 3*w
  X <- data.frame(x, w)
  Z <- data.frame(z)
  ex <- data.frame(x = mean(x), w = .6)
  ez <- data.frame(z = .79643)
  for (degree in 0:1) {
    b <- npscoefbw(xdat = X, zdat = Z, ydat = y, bws = .065823,
                    bandwidth.compute = FALSE, ckertype = "uniform",
                    regtype = "lp", degree = degree, bernstein.basis = TRUE)
    args <- list(bws = b, txdat = X, tzdat = Z, exdat = ex, ezdat = ez)
    fit <- do.call(npscoef, c(args, list(tydat = y, iterate = FALSE)))
    H <- do.call(npscoefhat, args)
    applied <- do.call(npscoefhat, c(args, list(output = "apply", y = y)))
    expect_equal(drop(H %*% y), as.numeric(fit$mean), tolerance = 1e-9)
    expect_equal(as.numeric(applied), as.numeric(fit$mean), tolerance = 1e-9)
  }
})
