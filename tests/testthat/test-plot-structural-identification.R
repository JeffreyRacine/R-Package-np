test_that("structural identification respects the common-slope restriction", {
  z <- data.frame(z = rep(seq_len(12L), 2L))
  groups <- split(seq_len(24L), rep(1:2, each = 12L))
  x <- data.frame(x = z$z)
  expect_error(.np_plot_structural_check_slopes(x, z, groups, TRUE), "rank deficient")
  expect_error(.np_plot_structural_check_slopes(x, z, groups, FALSE, 2L), "rank deficient")
  # The second stratum alone identifies a common slope.
  x$x[groups[[2L]]] <- sin(x$x[groups[[2L]]])
  expect_silent(.np_plot_structural_check_slopes(x, z, groups, TRUE))
  expect_error(.np_plot_structural_check_slopes(x, z, groups, FALSE, 2L), "rank deficient")
  x$x <- cos(seq_len(24L))
  expect_silent(.np_plot_structural_check_slopes(x, z, groups, FALSE, 2L))
  x$v <- x$x + z$z
  expect_error(.np_plot_structural_check_slopes(x, z, groups, FALSE, 2L), "rank deficient")
  expect_error(.np_plot_structural_check_slopes(x, z, groups, TRUE), "rank deficient")
})

test_that("the pilot checks polynomial products and actual resampled support", {
  z <- data.frame(z = seq(.05, .95, length.out = 24L))
  check <- function(x, rows = seq_len(nrow(z)))
    .np_plot_structural_check_slopes(data.frame(x = x), z, list(rows), FALSE, 2L)
  expect_error(check(1 / (1 + z$z)), "rank deficient")
  expect_error(check(z$z^2), "rank deficient")
  x <- sin(5 * z$z)
  expect_silent(check(x))
  expect_error(check(x, rep(1:2, 12L)), "rank deficient")
  expect_error(check(x, 1:6), "more observations than terms")
})

test_that("a linear shift can leave the normalized index unidentified", {
  x <- cbind(seq_len(21L), 2 * seq_len(21L) + 4)
  expect_error(.np_plot_structural_check_rank(sweep(x, 2L, colMeans(x)), x),
               "rank deficient")
})
