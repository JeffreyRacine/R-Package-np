test_that("quantile level axes retain the response name across shape refinement", {
  withr::local_options(list(np.messages = FALSE))
  x <- seq(-1, 1, length.out = 29L)
  d <- data.frame(x, gdp = 1 + 2*x + .15*sin(10*x))
  probs <- c(.25, .5, .75)
  bw <- npcdistbw(gdp ~ x, data = d, bws = c(.15, .3), bandwidth.compute = FALSE)
  qb <- nplsqregbw(bws = gdp ~ x, data = d, tau = .5, bw = .3, delta = .5,
                   scale = rep(.3, length(x)), bandwidth.compute = FALSE)
  q <- npqreg(bws = bw, tau = probs)
  l <- nplsqreg(bws = qb)
  axis <- function(fit, ...) plot(fit, output = "data", neval = 5L, ...)$panels[[1L]]$display
  expect_identical(axis(q)$graphics_defaults$ylab, "gdp")
  expect_identical(axis(l)$graphics_defaults$ylab, "gdp")
  expect_identical(axis(q, ylab = "GDP per capita")$graphics$ylab, "GDP per capita")
  for (one in list(npqreg(bws = bw, tau = .5), l)) {
    shape <- npshape(one, "nondecreasing", at = "grid", grid = c(-.6, 0, .6))
    refined <- npshaperefine(shape, .3)
    expect_identical(axis(shape)$graphics_defaults$ylab, "gdp")
    expect_identical(axis(refined)$graphics_defaults$ylab, "gdp")
  }
})
