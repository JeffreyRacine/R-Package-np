test_that("LC smooth-coefficient counts update the complete local design", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(352)
  n <- 120L
  z <- runif(n)
  X <- data.frame(x = rnorm(n), v = rnorm(n))
  y <- 1 + X$x + X$v*z + sin(5*z) + rnorm(n, sd = .4)
  C <- cbind(1L, rmultinom(12L, n, rep(1, n)))
  ez <- data.frame(z = c(.52, .52, .74))
  for (cols in 1:2) {
    x <- X[seq_len(cols)]
    ex <- x[1:3, , drop = FALSE]
    bw <- npscoefbw(xdat = x, ydat = y, zdat = data.frame(z), bws = .15,
                    bandwidth.compute = FALSE, regtype = "lc")
    boot <- getFromNamespace(".np_inid_boot_from_scoef_frozen", "npRmpi")
    ans <- boot(x, y, data.frame(z), ex, ez, bw, ncol(C), counts = C)
    W <- cbind(1, as.matrix(x))
    E <- cbind(1, as.matrix(ex))
    ref <- sapply(seq_len(nrow(E)), function(j)
      apply(C, 2L, function(count)
        sum(E[j, ] * lm.wfit(W, y, count * dnorm((z - ez$z[j])/.15))$coefficients)))
    expect_equal(unname(ans$t), unname(ref), tolerance = 1e-10)
    expect_equal(unname(ans$t0), unname(ref[1, ]), tolerance = 1e-10)
  }
})
