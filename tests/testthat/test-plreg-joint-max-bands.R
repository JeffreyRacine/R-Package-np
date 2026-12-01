test_that("known-variance joint maximum bands use one displayed grid family", {
  set.seed(812)
  d <- data.frame(x = rnorm(40), z = runif(40), y = rnorm(40))
  b <- npplregbw(y ~ x | z, data = d, bws = .25, plmethod = "joint.cv",
                 bandwidth.compute = FALSE)
  fit <- npplreg(b, se = TRUE, error.variance = seq(.2, 1, length.out = 40))
  result <- plot(fit, errors = "asymptotic", band = "all", output = "data",
                 perspective = FALSE, neval = 4L, random.seed = 613L)
  for (panel in result$panels) {
    ci <- panel$intervals
    get.width <- function(band) with(ci[ci$band == band, ], upper - lower)
    expect_true(all(get.width("simultaneous") >= get.width("pointwise") - 1e-12))
    expect_true(all(get.width("bonferroni") >= get.width("simultaneous") - 1e-12))
  }
})
