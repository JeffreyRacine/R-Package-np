test_that("a rounded self weight distinguishes isolated observations from ties", {
  x <- c(0, 0, 2, 2.001, -3)
  direct <- function(h) {
    which(vapply(seq_along(x), function(i)
      1 + sum(exp(-0.5 * ((x[-i] - x[i]) / h)^2)) == 1, logical(1)))
  }
  for (h in c(0.001, 0.01, 0.5, 5))
    expect_identical(.np_plot_lsq_isolated_donors(x, h), direct(h))
  expect_identical(.np_plot_lsq_isolated_donors(x, 0.01), 5L)
})
