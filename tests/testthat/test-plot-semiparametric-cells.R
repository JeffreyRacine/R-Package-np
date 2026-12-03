test_that("a realized empty cell invalidates a pairs refit for either slope structure", {
  x <- data.frame(a = rep(seq_len(5L), 2L))
  z <- data.frame(g = factor(rep(1:2, each = 5L)))
  y <- sin(seq_len(10L))
  count <- rep(c(2L, 0L), each = 5L)
  for (common in c(TRUE, FALSE)) {
    p <- .np_plot_semiparametric_cells(x, z, y, x, z, common.slope = common, retain.design = TRUE)
    expect_error(.np_plot_cell_pairs_refit(p$design, count), "modifier cell is absent")
  }
})

test_that("structural coefficient and mean rows respect the observed cell ordering", {
  x <- data.frame(a = rep(c(1, -2, 3, 2, 0, 4), each = 4L))
  z <- data.frame(f = factor(rep(c("c","a","b","a"), 6L)))
  id <- c(3L, 1L, 3L, 7L, 2L)
  y <- seq_len(nrow(x)) / 3 + sin(seq_len(nrow(x)))
  for (common in c(TRUE, FALSE)) {
    literal <- if (common) model.matrix(~ 0 + f + a, cbind(z, x)) else
      model.matrix(~ 0 + f + f:a, cbind(z, x))
    map <- solve(crossprod(literal), t(literal))
    result <- .np_plot_semiparametric_cells(x, z, y, x[id,,drop=FALSE],
      z[id,,drop=FALSE], common.slope = common)
    expected <- literal[id,,drop=FALSE] %*% map
    expect_equal(unname(result$rows), unname(expected), tolerance = 1e-12)
    expect_equal(unname(result$fitted), unname(drop(literal %*% (map %*% y))), tolerance = 1e-12)
    expect_equal(unname(result$center), unname(drop(expected %*% y)), tolerance = 1e-12)
  }
  novel <- data.frame(f = factor("unseen"))
  expect_error(.np_plot_semiparametric_cells(x, z, y, x[1L,,drop=FALSE], novel),
    "unobserved modifier cell")
})
