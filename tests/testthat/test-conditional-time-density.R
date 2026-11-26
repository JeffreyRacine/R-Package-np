test_that("conditional ordered density uses its selected response and ordered pairs law", {
  x <- seq(-1, 1, length.out = 31L)
  y <- rep(c(-2, -1, 0, 1, 2), length.out = length(x))
  Y <- outer(y, c(0, 1), "-")
  for (kernel in c("gaussian", "epanechnikov", "uniform")) {
    a <- .np_conditional_time_density_layer(x, y, 0, c(0, 1), c(1L, 1L),
                                             1:2, c(.4, 1), kernel)
    ky <- switch(kernel, gaussian = dnorm(Y),
                 epanechnikov = .75 / sqrt(5) * pmax(1 - Y^2 / 5, 0),
                 uniform = .5 * (abs(Y) < 1))
    w <- dnorm(x / .4)
    expect_equal(a$mean, colSums(w * ky) / sum(w), tolerance = 1e-13)
    expect_equal(colSums(a$factor), c(0, 0), tolerance = 1e-13)
  }
  d <- data.frame(x, y)
  b <- npcdensbw(y ~ x, data = d, bws = c(.52, .45), bandwidth.compute = FALSE)
  c <- np_conditional_bias_control("block-reference")
  admit <- function(control, law)
    .np_conditional_control(control, b, FALSE, "bootstrap", "bias-corrected",
                            "default", law, FALSE, FALSE, FALSE)
  expect_true(admit(c, "fixed"))
  expect_true(admit(c, "geom"))
  expect_error(admit(c, "inid"), "block-reference")
  expect_error(admit(np_conditional_bias_control("bounded-response"), "inid"),
               "bounded-response")
  expect_error(.np_conditional_plot_interval(b, d["x"], d["y"], d[1, "x", drop = FALSE],
    d[1, "y", drop = FALSE], FALSE, "bootstrap", "default", 99L, .05, "pointwise",
    construction = "block-reference"), "requires the requested pairs law")
})
