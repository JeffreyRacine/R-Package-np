test_that("a searched fixed scale remains bounded after a change of units", {
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(20260423)
  x <- runif(32)
  z <- runif(32)
  y <- sin(2*pi*x) + rnorm(32, sd = .25)
  loss <- numeric(2)
  for (k in 1:2) {
    npseed(72L)
    b <- npregbw(xdat = data.frame(x = x * c(1, 2^-44)[k]), ydat = y,
                 nmulti = 1L, itmax = 12L, bwscaling = FALSE,
                 scale.factor.init = .9, scale.factor.search.lower = .9)
    expect_true(all(unlist(b[["sfactor"]]) >= .9 * (1 - 65*.Machine$double.eps)))
    loss[k] <- b[["fval"]]
  }
  expect_equal(loss[1L], loss[2L], tolerance = 1e-10)
})

test_that("ordinary smooth coefficient starts can equal the selected scale floor", {
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(20260424)
  x <- runif(32)
  z <- runif(32)
  y <- 1 + x + sin(2*pi*z) + rnorm(32, sd = .25)
  set.seed(42L)
  npseed(72L)
  b <- npscoefbw(xdat = data.frame(x), ydat = y, zdat = data.frame(z),
                 bwscaling = TRUE, bws = .1, nmulti = 1L, optim.maxit = 10L,
                 scale.factor.search.lower = .1)
  expect_true(is.finite(b[["fval"]]))
  expect_true(all(unlist(b[["sfactor"]]) >= .1))
})
