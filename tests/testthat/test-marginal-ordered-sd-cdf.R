test_that("ordered SD CDFs keep the observed law, interval and exact physical endpoints", {
  x <- seq(.01,.99,length.out=67L); d <- data.frame(x=x)
  ctl <- np_udist_bias_control("block-reference")
  for(type in c("fixed","generalized_nn","adaptive_nn")) {
    b <- npudistbw(dat=d,bwtype=type,bws=if(type=="fixed") .16 else 15L,
      ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
    for (method in c("symmetric-sd","asymmetric-sd")) {
      state <- .np_udist_plot_prepare(ctl,b,d,"bias-corrected","bootstrap","geom","all",
                                      blocklen=4L,calibration=method)
      g <- data.frame(x=c(0,.02,.5,.98,1))
      r <- .np_with_seed(48L,.np_udist_block_reference(state,g,.05,127L,c("pointwise","simultaneous","bonferroni")))
      expect_identical(r$settings$calibration,method)
      expect_equal(r$intervals$simultaneous[c(1,5),,1],cbind(lower=c(0,1),upper=c(0,1)))
      expect_true(all(r$intervals$simultaneous[,1,1]<=r$intervals$pointwise[,1,1]))
      expect_true(all(r$intervals$bonferroni[,2,1]>=r$intervals$simultaneous[,2,1]))
      expect_identical(as.character(r$resolution$calibration),rep(method,3L))
      if(method=="symmetric-sd")expect_equal(rowMeans(r$intervals$pointwise[,,1]),r$center,tolerance=1e-13)
    }
  }
  b <- npudistbw(dat=d,bws=11L,bwtype="generalized_nn",bandwidth.compute=FALSE,ckerorder=4L)
  signed <- .np_udist_plot_prepare(ctl,b,d,"bias-corrected","bootstrap","geom","all",
                                   blocklen=3L,calibration="symmetric-sd")
  expect_equal(signed$block.kernel.order,4L)
  expect_identical(signed$plot.calibration,"symmetric-sd")
  expect_error(.np_udist_plot_prepare(np_udist_bias_control("orthant-envelope"),b,d,
    "bias-corrected","bootstrap","geom","all",blocklen=3L,calibration="symmetric-sd"),"orthant-envelope")
})
