test_that("case frequencies refit both class probability terms with the fitted bandwidths", {
  withr::local_seed(312)
  n <- 47L
  y <- as.double(seq_len(n) %% 3L == 0L)
  counts <- cbind(1, stats::rmultinom(9L, n, rep(1/n, n)), as.integer(y == 0))
  for (d in 1:3) {
    X <- matrix(stats::rnorm(n*d), n)
    h <- seq(.6, 1.1, length.out=d)
    g <- X[13, ]
    Z <- sweep(sweep(X, 2L, g), 2L, h, "/")
    L <- exp(-rowSums(Z^2)/2)
    A <- exp(-1.5*rowSums(Z^2))
    z <- cbind(1, Z)
    truth <- apply(counts, 2L, function(frequency) {
      index <- rep(seq_len(n), frequency)
      design <- z[index, , drop=FALSE]
      beta <- stats::lm.wfit(design, y[index], L[index])$coefficients
      beta[1L] + .7*stats::weighted.mean(y[index]-drop(design %*% beta), A[index])
    })
    got <- .np_class_refit_at(X, y, g, h, A, .7, counts)
    expect_equal(got, truth, tolerance=1e-11)
    expect_equal(tail(got, 1L), 0)
  }
  X[,2L] <- X[,1L]
  expect_error(.np_class_refit_at(X,y,X[1L,],h,A,.7,counts), "Unidentified affine")
  expect_error(.np_class_refit_at(X,y,X[1L,],h,A*0,.7,counts), "Empty class-probability")
})
