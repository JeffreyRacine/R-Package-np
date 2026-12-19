test_that("narrow local linear derivatives reproduce constants and slopes", {
  x <- data.frame(x = (seq_len(232L) %% 7L)/6)
  y <- cos(4*x$x) + x$x
  e <- x[7L,,drop = FALSE]
  h <- 0.011238872086251689
  w <- dnorm(x$x/h)
  u <- x$x - sum(w*x$x)/sum(w)
  v <- w*u/sum(w*u^2)
  b <- npregbw(xdat = x, ydat = y, regtype = "ll", bws = h,
               bandwidth.compute = FALSE)
  H <- npreghat(bws = b, txdat = x, exdat = e, output = "matrix", s = 1L)
  f <- npreg(bws = b, txdat = x, tydat = y, exdat = e, gradients = TRUE)
  expect_lt(max(abs(as.numeric(H) - v)), 1e-10)
  expect_lt(abs(sum(H)), 1e-10)
  expect_lt(abs(sum(H*x$x) - 1), 1e-10)
  expect_lt(abs(as.numeric(gradients(f)) - sum(v*y)), 1e-10)
  dyadic <- round(4096*y)/4096
  near <- 0.020675640674776296
  wn <- dnorm(x$x/near)
  un <- x$x - sum(wn*x$x)/sum(wn)
  slope <- sum(wn*un*(dyadic - dyadic[7L]))/sum(wn*un^2)
  bn <- npregbw(xdat = x, ydat = dyadic, regtype = "ll", bws = near,
                bandwidth.compute = FALSE)
  shifted <- npreg(bws = bn, txdat = x, tydat = dyadic + 2^23, exdat = e,
                   gradients = TRUE, se = FALSE)
  expect_lt(abs(as.numeric(gradients(shifted)) - slope), 1e-8)
})
