test_that("LP response bootstrap uses the corrected draw at each requested coordinate", {
  response <- matrix(c(-1, 0, 1, .3, -.6, 1.2), 3, 2)
  W <- rbind(c(.6, .5, -.1), c(.2, .3, .5))
  V <- rbind(c(.4, .4, .2), c(.2, .4, .4))
  P <- rbind(c(.75, .2, .05), c(.25, .5, .25), c(.05, .2, .75))
  ix <- c(2L, 1L, 1L, 2L)
  iy <- c(1L, 2L, 1L, 1L)
  plan <- list(weights = W, convolved.weights = W %*% P, pilot.weights = V,
               main = .5, pilot = .7, convolution = sqrt(.5^2 + .7^2),
               ix = ix, gy = c(0, .4), groups = list(which(iy == 1L), which(iy == 2L)))
  for (cdf in c(FALSE, TRUE)) {
    plan$cdf <- cdf
    got <- npRmpi:::.np_conditional_lp_response_block(list(value = response), plan)
    expected <- matrix(NA_real_, ncol(response), length(ix))
    K <- if (cdf) function(d, h) pnorm(d / h) else function(d, h) dnorm(d / h) / h
    for (b in seq_len(ncol(response))) for (j in seq_along(ix)) {
      d <- plan$gy[iy[j]] - response[, b]
      expected[b, j] <- sum(W[ix[j], ] * K(d, plan$main)) -
        sum(W[ix[j], ] * drop(P %*% K(d, plan$convolution))) + sum(V[ix[j], ] * K(d, plan$pilot))
    }
    expect_equal(got, expected, tolerance = 1e-13)
  }
})

test_that("LP response control retains only physical pilot widths", {
  h <- c(x = .25, y = .5)
  expect_identical(np_conditional_bias_control("lp-response", pilot.bandwidth = h)$pilot.bandwidth, h)
  expect_error(np_conditional_bias_control("lp-response", pilot.bandwidth = rev(h)), "named x and y")
  expect_error(np_conditional_bias_control("lp-response", pilot.bandwidth = -h), "positive")
  expect_error(np_conditional_bias_control("analytic", pilot.bandwidth = h), "requires construction")
})
