test_that("empirical scores cannot widen a structural CDF endpoint", {
  center <- c(0,.5,1)
  cuts <- rbind(center-.14, center-.1, center+.1, center+.14)
  score <- cbind(center-.18, center+.19)
  ans <- .np_marginal_nn_pairs_limits(center,center,cuts,.21,
    c("pointwise","simultaneous","bonferroni"),.05,score,c(TRUE,FALSE,TRUE))
  for (z in ans) {
    expect_identical(unname(z[c(1,3),1L,1L]),c(0,1))
    expect_identical(unname(z[c(1,3),2L,1L]),c(0,1))
  }
  expect_equal(unname(ans$pointwise[2L,,1L]),c(.32,.69))
})
