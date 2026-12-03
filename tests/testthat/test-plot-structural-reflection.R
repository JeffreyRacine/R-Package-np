test_that("sign-free auxiliary limits protect both tails without changing the primary", {
  hull <- .np_plot_structural_hull
  primary <- list(pointwise = cbind(lower = c(-5, 1), upper = c(1, 4)))
  reference <- list(pointwise = cbind(lower = c(-2, -1), upper = c(3, 3)))
  ans <- hull(primary, reference, reflect.at = c(0, 2))
  expect_equal(ans$pointwise, cbind(lower = c(-5, -1), upper = c(3, 5)))
  expect_equal(hull(primary, reference)$pointwise, cbind(lower = c(-5, -1), upper = c(3, 4)))
})

test_that("reversing the response reverses the pooled wild limits", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(9304101L)
  x <- data.frame(x = rnorm(120L))
  z <- data.frame(z = runif(120L))
  y <- x$x + sin(4 * z$z) + rnorm(120L, sd = .4)
  bw <- npscoefbw(xdat = x, zdat = z, ydat = y, bws = .26, bandwidth.compute = FALSE)
  limits <- function(response) {
    p <- plot(bw, xdat = x, zdat = z, ydat = response, perspective = FALSE,
              errors = "bootstrap", center = "bias-corrected", band = "all",
              B = 999L, neval = 5L, random.seed = 7301L, output = "data")
    do.call(rbind, lapply(p$panels, function(v) v$intervals[c("lower", "upper")]))
  }
  seed <- .Random.seed
  original <- limits(y)
  reversed <- limits(-y)
  expect_identical(.Random.seed, seed)
  expect_equal(original$lower, -reversed$upper, tolerance = 1e-10)
  expect_equal(original$upper, -reversed$lower, tolerance = 1e-10)
})
