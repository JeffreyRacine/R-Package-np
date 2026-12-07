test_that("exactly zero adaptive density draws retain positive-width bounds", {
  set.seed(291)
  x <- runif(125L,-1.15,1.35)
  d <- data.frame(x=x,y=rnorm(length(x),sin(2*x),.65))
  b <- npcdensbw(y~x,data=d,cxkertype="uniform",cykertype="uniform",
                 bwtype="adaptive_nn",bws=c(21L,34L),bandwidth.compute=FALSE,
                 cxkerbound="fixed",cxkerlb=-1.2,cxkerub=1.4)
  p <- suppressWarnings(plot(b,errors="bootstrap",bootstrap="inid",interval="reference-pairs",
                             center="bias-corrected",bias.control=np_conditional_bias_control("nearest-pairs"),
                             random.seed=438L,B=199L,neval=8L,xtrim=.1,ytrim=.1,
                             band="all",output="data"))
  flat <- p$inference[[1L]]$calibration_details$constant_empirical_rows
  expect_length(flat,3L)
  for (scope in c("pointwise","simultaneous","bonferroni")) {
    f <- as.data.frame(p,target=1L,panel=1L,band=scope)
    expect_equal(flat,which(f$std_error==0))
    expect_true(all(f$estimate[flat]==0 & f$bias_corrected[flat]==0))
    expect_true(all(f$lower[flat]<=0 & f$upper[flat]>0))
  }
})
