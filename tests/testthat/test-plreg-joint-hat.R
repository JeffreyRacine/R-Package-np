test_that("joint hats use deleted slopes and full query predictions", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(91273)
  n <- 36L
  z <- data.frame(z = runif(n), u = factor(rep(letters[1:2], n / 2L)))
  x <- data.frame(x = rnorm(n))
  y <- cbind(rnorm(n), rnorm(n))
  at <- c(3L, 1L, 3L, 9L)
  b <- npplregbw(xdat = x, ydat = y[, 1L], zdat = z, bws = c(8L, .19),
                 bwtype = "adaptive_nn", regtype = "ll",
                 bandwidth.compute = FALSE, plmethod = "joint.cv")
  H <- npplreghat(b, exdat = x[at, , drop = FALSE], ezdat = z[at, ], output = "matrix")
  fit.query <- function(response) {
    fit <- npplreg(b, txdat = x, tydat = response, tzdat = z)
    predict(fit, exdat = x[at, , drop = FALSE], ezdat = z[at, ])
  }
  expected <- apply(y, 2L, fit.query)
  expect_equal(H %*% y, expected, tolerance = 1e-10)
  expect_equal(npplreghat(b, exdat = x[at, , drop = FALSE], ezdat = z[at, ], y = y),
               expected, tolerance = 1e-10)
  expect_equal(npplreghat(b, y = y[, 1L]), fitted(npplreg(b)), tolerance = 1e-10)
  expect_equal(npplreghat(b, exdat = x[at, , drop = FALSE], ezdat = z[at, ],
                          y = y[, 1L], output = "constraint"), t(H) * y[, 1L])
})
