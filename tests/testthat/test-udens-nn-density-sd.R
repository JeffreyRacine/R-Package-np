test_that("density paired SD tails invert the positive estimation error", {
  draws <- matrix(c(-1,0,1,5, -2,-1,0,1, -1,-.5,0,1),nrow=3L,byrow=TRUE)
  mu <- c(.1,-.3,0)
  local <- cbind(mu,mu)
  actual <- .np_udens_nn_sd_limits(draws,mu,mu,local,.25,"pointwise",TRUE)
  for (i in seq_len(3L)) {
    err <- draws[i,]-mu[i]
    pos <- sqrt(2*mean(pmax(err,0)^2))
    neg <- sqrt(2*mean(pmin(err,0)^2))
    cut <- unname(sort(pmax(err/pos,-err/neg))[3L])
    expect_equal(as.numeric(actual$widths$pointwise[i,,1L]),c(mu[i]-pos*cut,mu[i]+neg*cut))
  }
  expect_error(.np_udens_nn_sd_limits(draws+10,mu,mu,local,.25,"simultaneous",TRUE),"one-sided")
  expect_error(.np_udens_nn_sd_limits(draws*0,mu,mu,local,.25,"simultaneous",FALSE),"variation")
})

