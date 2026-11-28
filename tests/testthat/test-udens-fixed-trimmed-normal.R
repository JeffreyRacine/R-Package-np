test_that("scalar fixed density literal SD uses only two physical donor scales", {
 d<-data.frame(x=seq(-1,1,length.out=59)^3)
 g<-data.frame(x=c(-.37,-.17,.015,.29));h<-.3
 for(k in c("gaussian","epanechnikov","uniform")){
  b<-npudensbw(dat=d,bws=h,ckertype=k,bandwidth.compute=FALSE)
  st<-.np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd")
  expect_length(st$kernels,2L)
  p<-.np_udens_profile_inference(st,g,.05,99L,"pointwise")
  v<-outer(g$x,d$x,"-")/h
  fun<-switch(k,gaussian=dnorm,epanechnikov=function(z).75/sqrt(5)*pmax(0*z,1-z*z/5),uniform=function(z).5*(abs(z)<=1))
  raw<-fun(v)/h
  rows<-2*sqrt(2)*fun(sqrt(2)*v)/h-raw
  se<-apply(rows,1,sd)/sqrt(nrow(d));mu<-rowMeans(rows)
  expect_equal(p$original.center,rowMeans(raw),tolerance=1e-12)
  expect_equal(p$center,mu,tolerance=1e-12);expect_equal(p$se,se,tolerance=1e-12)
  expect_identical(p$settings$draws,0L)
  normal<-.np_plot_bias_normal(p,.05)
  expect_equal(unname(normal$bands$pmzsd[,,1]),cbind(mu-qnorm(.975)*se,mu+qnorm(.975)*se),tolerance=1e-12)
  expect_error(.np_udens_profile_inference(st,data.frame(x=-.95),.05,99L,"pointwise"),"10th and 90th")
  expect_error(.np_udens_profile_inference(st,g,.05,99L,"simultaneous"),"pointwise")
  expect_error(.np_udens_range_prepare(b,d,"bias-corrected","bootstrap","inid","pairs-percentile","pmzsd"),"pilot-range")
 }
 d<-data.frame(x=c(seq(-2,-1,length.out=35),seq(1,2,length.out=35)))
 b<-npudensbw(dat=d,bws=.08,ckertype="uniform",bandwidth.compute=FALSE)
 state<-.np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd")
 expect_error(.np_udens_profile_inference(state,data.frame(x=0),.05,99L,"pointwise"),"positive empirical donor variance")
})
