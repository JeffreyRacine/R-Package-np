test_that("validation deletion excludes the case by identity but retains ties", {
  x <- c(-.4, 0, 0, .2, .5, .9)
  y <- c(1, 0, 2, .1, 1.2, 1)
  b <- .32
  got <- .np_plot_lsq_linear_derivative(x, y, b, TRUE, TRUE, delete.case=TRUE)
  ref <- function(v) vapply(seq_along(x), function(i) {
    w <- v * exp(-.5*((x-x[i])/b)^2)
    weighted.mean(y[-i], w[-i])
  }, numeric(1))
  one <- rep(1, length(x))
  jac <- vapply(seq_along(x), function(j) {
    d <- 1e-5 * (seq_along(x)==j)
    (ref(one+d)-ref(one-d))/2e-5
  }, one)
  expect_equal(got$derivative, jac, tolerance=1e-8)
  expect_identical(diag(got$derivative), 0*one)
  expect_gt(abs(got$derivative[2,3]), 0)
  pairs <- .np_plot_lsq_linear_derivative(x, y, b, TRUE, TRUE)
  expect_identical(got$value, pairs$value)
  expect_gt(max(abs(diag(pairs$derivative))), 0)
})

test_that("global constant shift contraction agrees with direct deleted rows", {
  x <- seq(-1, 1, length.out=19)
  Y <- cbind(sin(x), 1+x^2)
  k <- 1+cos(x)
  w <- x-.1
  z <- .np_lsq_global_deleted(x, Y, 0L)
  g <- z$contract(k, w, delete.case=TRUE)
  ref <- function(j) {
    at <- setdiff(seq_along(x), j)
    sum(w[at]*(Y[j,2]-z$value[at,2])-k[at]*(Y[j,1]-z$value[at,1]))/length(at)
  }
  expect_equal(g$derivative, vapply(seq_along(x), ref, 0), tolerance=1e-13)
  expect_identical(g$scale.row, z$contract(k,w)$scale.row)
})

test_that("own deletion stays bounded on an increasingly isolated validation case", {
  x <- c(seq(-1, 0, length.out=20), 0)
  y <- sin(x)
  y[length(y)] <- 1
  for (u in seq(0,12,by=.5)) {
    x[length(x)] <- u
    z <- .np_plot_lsq_linear_derivative(x,y,1,TRUE,TRUE,delete.case=TRUE)
    expect_true(all(is.finite(z$derivative)) && max(abs(z$derivative)) <= diff(range(y)))
  }
})
