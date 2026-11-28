test_that("a temporal density uses the fitted bounds in all three resampling intervals", {
  d <- data.frame(x=seq(.02,.98,length.out=72))
  b <- npudensbw(dat=d,bws=.14,bandwidth.compute=FALSE,ckertype="uniform",ckerbound="range")
  xg <- data.frame(x=c(min(d$x),.5,max(d$x)))
  for (interval in c("pairs-percentile","symmetric-sd","asymmetric-sd")) {
    st <- .np_udens_time_group_prepare(b,d,"bias-corrected","fixed",interval,"all",4L,FALSE)
    z <- .np_with_seed(34L,.np_udist_block_reference(st,xg,.05,59L,c("pointwise","simultaneous","bonferroni")))
    expect_true(st$empirical.bounds)
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=b,tdat=d,edat=xg))))
    expect_identical(z$settings$law,"fixed")
    expect_identical(z$settings$calibration,interval)
    expect_lte(max(z$intervals$pointwise[c(1,3),1,1]),0)
  }
})
