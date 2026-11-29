test_that("a binding scalar restriction adjusts the original fitted smoother", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  x <- c(-1, -.58, -.26, -.04, .31, .63, .97)
  y <- c(1.7, 2.3, 3.4, 2.8, 1.9, .97, 1.2)
  b <- npregbw(xdat = data.frame(x), ydat = y, bws = .4, regtype = "ll",
               bandwidth.compute = FALSE)
  fit <- npreg(b)
  sc <- shape.constrain(fit, "isotonic", at = "grid", grid = c(-.5, .5))
  level.row <- function(z) {
    X <- cbind(1, x - z)
    weighted <- dnorm((x - z)/.4) * X
    solve(crossprod(X, weighted), t(weighted))[1L, ]
  }
  row <- (level.row(.5) - level.row(-.5)) * y
  centered <- row - mean(row)
  w <- 1 - sum(row) * centered / sum(centered^2)
  expect_identical(class(sc), class(fit))
  expect_equal(unname(weights(sc)), w, tolerance = 1e-8)
  expect_equal(predict(sc, exdat = data.frame(x = .12)),
               sum(level.row(.12) * w * y), tolerance = 1e-8)
  expect_error(npreg(sc$bws), "constrained")
  expect_error(se(sc), "constrained")
  expect_identical(weights(refine_shape(sc, .5)), weights(sc))
})

test_that("Gaussian refinement changes the fitted mixture only on request", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  b <- npudensbw(dat = data.frame(z = c(-1, 1)), bws = .5, bandwidth.compute = FALSE)
  fit <- shape.constrain(npudens(b), "antitonic", at = "sample")
  expect_identical(unname(weights(fit)), c(1, 1))
  expect_warning(p <- plot(fit, output = "data", neval = 3), "refine_shape")
  expect_lt(p$panels[[1L]]$values$estimate[2L], p$panels[[1L]]$values$estimate[3L])
  s <- refine_shape(fit, 0)
  w2 <- 2 * (exp(-2) - exp(-8)) / (1 - exp(-8))
  expect_equal(unname(weights(s)), c(2 - w2, w2), tolerance = 1e-10)
  expect_identical(unname(weights(fit)), c(1, 1))
})
