test_that("plot batches preserve every checked singleton and mark only rejects", {
  A <- array(0, c(3L, 3L, 7L))
  for (i in 1:7) A[, , i] <- diag(c(1, 2, c(1, 0, -1, 1e-19, 3, Inf, 5)[i]))
  b <- matrix(as.double(seq_len(21)), 3L)
  b[2, 5] <- NA_real_
  one <- getFromNamespace(".npscoef_batch_zero_solve", "npRmpi")
  expect_null(one(b, A))
  for (ord in list(1:7, 7:1, c(2, 2, 7, 1, 4, 3))) {
    ans <- .Call("C_np_npscoef_plot_solve", A[, , ord], b[, ord], PACKAGE = "npRmpi")
    for (i in seq_along(ord)) {
      j <- ord[i]
      ref <- one(b[, j, drop = FALSE], A[, , j, drop = FALSE])
      if (is.null(ref)) expect_true(all(is.na(ans[, i])))
      else expect_identical(ans[, i], as.vector(ref))
    }
  }
})

test_that("smooth-coefficient LP count draws follow the fitted ridge and sample ranges", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(352)
  n <- 150L
  Z <- data.frame(z = runif(n))
  X <- data.frame(x = 10 * (rbinom(n, 1, .2) + 1))
  y <- 2 * X$x + sin(2*pi*Z$z) + rnorm(n, sd = .3)
  E <- data.frame(x = rep(mean(X$x), 4))
  F <- data.frame(z = c(.03, .5, .79643, .79643))
  C <- cbind(1L, rmultinom(6L, n, rep(1, n)))
  C[which.min(Z$z), 2L] <- 0L
  C[which.max(Z$z), 2L] <- C[which.max(Z$z), 2L] + n - sum(C[, 2L])
  boot <- getFromNamespace(".np_inid_boot_from_scoef_localpoly_fixed", "npRmpi")
  for (bern in c(FALSE, TRUE)) {
    bw <- npscoefbw(xdat = X, zdat = Z, ydat = y, bws = .1212385,
                    bandwidth.compute = FALSE, ckertype = "uniform",
                    regtype = "lp", degree = 1, bernstein.basis = bern)
    before <- .Random.seed
    a <- boot(X, y, Z, E, F, bw, ncol(C), counts = C)
    expect_identical(.Random.seed, before)
    target <- t(apply(C, 2L, function(cnt) {
      i <- rep(seq_len(n), cnt)
      as.numeric(npscoef(bws = bw, txdat = X[i, , drop = FALSE], tydat = y[i],
                         tzdat = Z[i, , drop = FALSE], exdat = E, ezdat = F,
                         iterate = FALSE)$mean)
    }))
    expect_equal(unname(a$t), unname(target), tolerance = 1e-10)
    expect_equal(unname(a$t0), unname(target[1L, ]), tolerance = 1e-10)
  }
})
