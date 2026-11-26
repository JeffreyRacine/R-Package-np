test_that("bounded independent-pairs SD uses the requested scales and known CDF faces", {
  x <- seq(.01,.99,length.out=109L)
  d <- data.frame(x,y=plogis(1.5*x+sin(15*x)))
  grid <- data.frame(x=c(.15,.50,.80,.50),y=c(0,.35,.71,1))
  for (cdf in c(FALSE,TRUE)) {
    bw <- if(cdf) npcdistbw else npcdensbw
    b <- bw(y~x,data=d,bws=c(.12,.16),bandwidth.compute=FALSE,cykerbound="fixed",cykerlb=0,cykerub=1)
    calc <- function(method) .np_with_seed(92L,.np_conditional_bounded_response(b,x,d$y,grid,
      79L,.05,"all","bootstrap",cdf,calibration=method))
    sym <- calc("symmetric-sd")
    asym <- calc("asymmetric-sd")
    expect_identical(sym$center,asym$center)
    expect_equal(sym$se,asym$se,tolerance=0)
    expect_identical(asym$law,"inid")
    expect_identical(asym$calibration,"asymmetric-sd")
    for (scope in c("pointwise","simultaneous","bonferroni")) {
      v <- sym$bands[[scope]]
      expect_equal(v[,2L]-sym$center,sym$center-v[,1L],tolerance=1e-13)
      if (cdf) {
        for (out in list(sym,asym)) expect_equal(unname(out$bands[[scope]][c(1L,4L),]),
          matrix(c(0,1,0,1),2L),tolerance=0)
      }
    }
    expect_true(all(asym$bands$simultaneous[,1L]<=asym$bands$pointwise[,1L]))
  }
})
