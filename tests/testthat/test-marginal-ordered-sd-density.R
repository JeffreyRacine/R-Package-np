test_that("fixed-bandwidth density ordered SD bands keep the requested scale and ranges",{
  x<-seq(.016,.986,length.out=69)
  d<-data.frame(x); g<-data.frame(x=c(0,.22,.5,.8,1))
  b<-npudensbw(dat=d,bws=.16,bandwidth.compute=FALSE,ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1)
  for(method in c("symmetric-sd","asymmetric-sd")){
    state<-.np_udens_plot_prepare(np_udens_bias_control("pilot-range"),b,d,"bias-corrected","bootstrap","geom","all",method,blocklen=5L)
    z<-.np_with_seed(45L,.np_udist_block_reference(state,g,.05,99L,c("pointwise","simultaneous","bonferroni")))
    expect_identical(z$settings$calibration,method)
    expect_true(all(z$bands$simultaneous[,2,1]>=z$bands$pointwise[,2,1]))
    expect_true(all(z$bands$bonferroni[,1,1]<=z$bands$simultaneous[,1,1]))
    expect_true(all(z$bands$pointwise[,2,1]>z$bands$pointwise[,1,1]))
    if(method=="symmetric-sd")expect_equal(rowMeans(z$bands$pointwise[,,1]),z$center,tolerance=1e-12)
  }
})

