test_that("bounded NN response levels retain the independently fitted conditioning supports", {
  set.seed(861)
  d <- data.frame(x=2+4*runif(105), y=runif(105))
  for (type in c("adaptive_nn","generalized_nn")) {
    for (kernel in c("epanechnikov","beta")) {
      b <- npcdistbw(y~x,data=d,regtype="lc",bwtype=type,bws=c(23,29),
                     bandwidth.compute=FALSE,cxkertype=kernel,cxkerbound="fixed",
                     cxkerlb=2,cxkerub=6,cykertype="uniform",cykerbound="range")
      seed <- .Random.seed
      expect_true(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=TRUE))
      q <- suppressWarnings(plot(b,errors="bootstrap",center="bias-corrected",band="all",
                    bootstrap="inid",interval="reference-pairs",B=99L,random.seed=123L,neval=7L,
                    bias.control=np_conditional_bias_control("nearest-pairs"),output="data"))
      f <- as.data.frame(q,panel=1,target=1,band="simultaneous")
      expect_true(all(is.finite(f$bias_corrected) & f$lower <= f$bias_corrected & f$bias_corrected <= f$upper))
      expect_identical(seed,.Random.seed)
      expect_error(.np_conditional_ann_admit(b,"bootstrap","geom","default",FALSE,FALSE,FALSE,cdf=TRUE),"nearest-pairs")
      if(kernel=="beta"){
        observed <- npcdistbw(y~x,data=d,regtype="lc",bwtype=type,bws=c(23,29),
          bandwidth.compute=FALSE,cxkertype="beta",cxkerbound="range",
          cykertype="uniform",cykerbound="range")
        expect_true(.np_conditional_ann_admit(observed,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=TRUE))
        expect_error(.np_conditional_ann_admit(observed,"bootstrap","geom","default",FALSE,FALSE,FALSE,cdf=TRUE),"nearest-pairs")
      }
    }
  }
})
