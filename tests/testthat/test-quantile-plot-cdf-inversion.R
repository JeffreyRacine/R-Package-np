test_that("CDF inversion keeps strict lower brackets, weak upper brackets and known support", {
  y <- seq(0, 1, by=.25)
  mu <- cbind(y, y)
  lo <- mu - .1
  hi <- mu + .2
  hi[, 2L] <- 1
  lo[, 2L] <- 0
  ans <- .np_plot_quantile_parent_rows(y, mu, lo, hi, .45, c(-Inf, Inf))
  expect_equal(unname(ans[,1]), c(.45, .75-.45, .45))
  expect_identical(unname(ans[1:2,2]), c(Inf,Inf))
  bounded <- .np_plot_quantile_parent_rows(y, mu, lo, hi, .45, c(0,1))
  expect_equal(unname(bounded[,2]), c(.45,.55,.45))
  expect_error(.np_plot_quantile_parent_rows(y, cbind(c(0,.6,.2,.8,1)),lo[,1,drop=FALSE],
    hi[,1,drop=FALSE],.45,c(0,1)), "unique interior")
  plateau <- cbind(c(0, .45, .45, .8, 1))
  expect_error(.np_plot_quantile_parent_rows(y, plateau, plateau-.1, plateau+.1,
    .45, c(0,1)), "unique interior")
})
