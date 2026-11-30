test_that("quantile hull encloses accepted coordinates on a separately evaluated grid", {
  y <- c(-1.5, -.3, .1, .2, .7, 2)
  a <- c(.1, .15, .25, .3, .15, .05)
  b <- (.5 * a + .5 / length(y))
  h <- .35
  z <- seq(-3, 3, length.out = 271)
  for (F in list(pnorm, .np_conditional_epan_cdf, function(x) punif(x, -1, 1))) {
    cdf <- function(z) cbind(F(outer(z, y, "-")/h) %*% a,
                             F(outer(z, y, "-")/(sqrt(2)*h)) %*% b)
    v <- cdf(z)
    for (radius in c(0.1, 0.25, 0.55)) {
      keep <- abs(2*v[, 1L] - v[, 2L] - .5) <= radius + abs(v[, 1L] - v[, 2L])
      lim <- .np_plot_quantile_score_hull(cdf, c(-Inf, Inf), c(-3, 3), .5, radius)
      expect_true(any(keep))
      expect_true(all(z[keep] >= lim[1L] & z[keep] <= lim[2L]))
      if (radius > .5) expect_identical(lim, c(-Inf, Inf))
    }
  }
})

test_that("subdivision evaluates each new response ordinate once", {
  observed <- numeric()
  cdf <- function(z) {
    observed <<- c(observed, z)
    cbind(pnorm(z), pnorm(z / sqrt(2)))
  }
  bracket <- .np_plot_quantile_score_hull(cdf, c(-Inf, Inf), c(-4, 4), .5, .8)
  expect_identical(bracket, c(-Inf, Inf))
  expect_length(observed, 515L)
  expect_identical(anyDuplicated(observed), 0L)
})
