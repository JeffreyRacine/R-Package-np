test_that("the fitted-shift minimum handles signed scale rows and zero mass", {
  residual <- c(-3, 4, 2, .1)
  scale <- c(-1, 2, 0, 3)
  count <- c(2L, 1L, 1L, 1L)
  for (tau in c(.25, .5, .75)) {
    loss <- function(a) {
      r <- residual - a * scale
      sum(count * r * (tau - (r < 0)))
    }
    a <- .np_plot_lsq_shift_minimum(residual, scale, count, tau)
    knots <- residual[scale != 0] / scale[scale != 0]
    expect_equal(loss(a), min(vapply(knots, loss, numeric(1L))))
  }
  expect_error(.np_plot_lsq_shift_minimum(residual, 0 * scale, count, .75), "unidentified")
})

test_that("repeated observations retain the correct single leave-one-out deletion", {
  x <- seq(-1, 1, length.out=9)
  y <- sin(2*x)
  counts <- cbind(rep(1L,9), c(2L,0L,1L,1L,2L,0L,0L,2L,1L))
  smoother <- .np_plot_lsq_smooth_draws(x, .6, counts, list(y), loo=TRUE)[[1L]]
  for (j in 1:2) for (i in which(counts[, j] > 0)) {
    ix <- rep(seq_along(x), counts[, j])
    ix <- ix[-match(i, ix)]
    z <- x[ix]-x[i]
    expected <- lm.wfit(cbind(1,z),y[ix],exp(-.5*(z/.6)^2))$coefficients[1L]
    expect_equal(smoother[i,j], unname(expected), tolerance=1e-12)
  }
})
