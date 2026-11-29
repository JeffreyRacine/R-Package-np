test_that("bounded nearest-neighbour CDF delete-one factors rerank distances at fixed support", {
  set.seed(553)
  d <- data.frame(x=2+3*runif(46L))
  for(type in c("adaptive_nn","generalized_nn")) {
    b <- npudistbw(dat=d,bws=9,bwtype=type,ckertype="gaussian",ckerbound="range",bandwidth.compute=FALSE)
    st <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic","inid",NULL)
    g <- data.frame(x=c(min(d$x),2.7,3.6,3.6,max(d$x)))
    plan <- list(sorted=sort(d$x),grid=g$x,order=order(d$x),rank=9L,ann=type=="adaptive_nn",
                 kernel="gaussian",bounded=TRUE,bounds=range(d$x))
    leave <- vapply(seq_len(nrow(d)),function(i){
      w <- rep(1L,nrow(d));w[i] <- 0L
      .np_udist_nn_pairs_value(plan,w)
    },numeric(nrow(g)))
    n <- nrow(d);se <- sqrt((n-1)/n*rowSums((leave-rowMeans(leave))^2))
    seed <- .Random.seed
    z <- .np_udist_nn_empirical_envelope(st,g,.05,99L,"pointwise")
    expect_identical(seed,.Random.seed)
    expect_identical(z$settings$draws,0L)
    expect_equal(z$se,se,tolerance=1e-12)
    expect_equal(z$settings$stochastic.family.size,4L)
    expect_true(z$intervals$pointwise[1,2,1]>z$intervals$pointwise[1,1,1])
    expect_identical(z$intervals$pointwise[3,,1],z$intervals$pointwise[4,,1])
    expect_error(.np_udist_nn_jackknife(within(plan,rank <- n)),"cannot be retained")
  }
})
