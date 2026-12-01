test_that("signed scalar joint means retain negative donor mass", {
  set.seed(3109)
  d <- data.frame(z = runif(28, 0, .9), x = rnorm(28), y = rnorm(28))
  b <- npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", bws = .3,
                 ckerorder = 4L, bandwidth.compute = FALSE)
  f <- npplreg(b)
  q <- data.frame(x = c(0, .1), z = c(1.6, 1.7))
  distance <- outer(q$z, d$z, "-") / .3
  w <- dnorm(distance) * (3 - distance^2) / 2
  expect_true(all(w < 0))
  expected <- drop((w / rowSums(w)) %*% (d$y - d$x * coef(f))) + q$x * coef(f)
  expect_equal(as.double(predict(f, newdata = q)), as.double(expected), tolerance = 1e-12)
  expect_error(npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", nomad = TRUE,
                         degree.min = 0L, degree.start = 0L, degree.max = 2L,
                         ckerorder = 4L), "higher-order joint kernels")
})
