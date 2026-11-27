test_that("ordered beta NN sampling holds the range and keeps its endpoints uncertain", {
  x <- 3.2+seq(.04,.94,length.out=97)^1.25
  d <- data.frame(x)
  for (type in c("adaptive_nn","generalized_nn")) {
    b <- npudistbw(dat=d,bws=17L,bwtype=type,ckertype="beta",ckerbound="range",
                   bandwidth.compute=FALSE)
    state <- .np_udist_plot_prepare(np_udist_bias_control("block-reference"),b,d,
      "bias-corrected","bootstrap","geom","all",4L,calibration="asymmetric-sd")
    grid <- data.frame(x=c(b$ckerlb,x[30L],x[70L],b$ckerub))
    z <- .np_with_seed(746L,.np_udist_block_reference(state,grid,.05,59L,
      c("pointwise","simultaneous","bonferroni")))
    expect_equal(z$original.center,as.numeric(fitted(npudist(bws=b,tdat=d,edat=grid))))
    expect_false(state$known)
    expect_gt(z$intervals$pointwise[1,2,1],0)
    expect_lt(z$intervals$pointwise[4,1,1],1)
    expect_identical(z$settings$law,"geom")
  }
})
