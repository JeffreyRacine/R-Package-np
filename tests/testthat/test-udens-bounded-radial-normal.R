test_that("literal scalar radial density intervals use the finite fitted bounds", {
 d<-data.frame(x=seq(.02,.98,length.out=71)^1.4)
 g<-data.frame(x=c(.16,.41,.67))
 for(k in c("uniform","epanechnikov","gaussian")) for(mode in c("fixed","range")){
  opt<-list(dat=d,bws=.19,ckertype=k,bandwidth.compute=FALSE,ckerbound=mode)
  if(mode=="fixed"){opt$ckerlb<-0;opt$ckerub<-1}
  b<-do.call(npudensbw,opt);st<-.np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd")
  ref<-function(h){
    z<-outer(g$x,d$x,"-")/h
    K<-switch(k,uniform=function(v).5*(abs(v)<1),epanechnikov=function(v).75/sqrt(5)*pmax(0*v,1-v*v/5),gaussian=dnorm)
    P<-switch(k,gaussian=pnorm,uniform=function(v)punif(v,-1,1),epanechnikov=function(v){v<-pmax(-1,pmin(1,v/sqrt(5)));.5+.25*v*(3-v*v)})
    K(z)/(h*(P((b$ckerub-g$x)/h)-P((b$ckerlb-g$x)/h)))
  }
  base<-ref(.19);A<-2*ref(.19/sqrt(2))-base
  inf<-.np_udens_profile_inference(st,g,.05,99L,"pointwise")
  expect_equal(inf$original.center,rowMeans(base),tolerance=2e-12)
  expect_equal(inf$center,rowMeans(A),tolerance=2e-12)
  expect_equal(inf$se,apply(A,1,sd)/sqrt(nrow(d)),tolerance=2e-12)
  expect_identical(inf$settings$draws,0L)
  expect_error(.np_udens_profile_inference(st,data.frame(x=min(d$x)),.05,99L,"pointwise"),"10th and 90th")
 }
 for(bounds in list(c(0,Inf),c(-Inf,1))){
  b<-npudensbw(dat=d,bws=.19,ckertype="uniform",ckerbound="fixed",ckerlb=bounds[1],ckerub=bounds[2],bandwidth.compute=FALSE)
  expect_error(.np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),"pilot-range")
 }
 b<-npudensbw(dat=d,bws=.19,ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
 expect_error(.np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),"pilot-range")
 b<-npudensbw(dat=d,bws=9L,bwtype="adaptive_nn",ckertype="epanechnikov",bandwidth.compute=FALSE)
 expect_error(.np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),"pilot-range")
})

test_that("identical signed density donors cannot supply a positive pointwise scale", {
  d <- data.frame(x=.np_with_seed(782477L, runif(160)))
  g <- data.frame(x=unname(quantile(d$x, c(.25,.5,.75))))
  wide <- npudensbw(dat=d,bws=2.51108179213637,ckertype="uniform",
                    ckerbound="range",bandwidth.compute=FALSE)
  ordinary <- npudensbw(dat=d,bws=.19,ckertype="uniform",
                        ckerbound="range",bandwidth.compute=FALSE)
  for (boot in c(FALSE, TRUE)) {
    prepare <- function(b) .np_udens_range_prepare(b,d,"bias-corrected",
      if (boot) "bootstrap" else "asymptotic",if (boot) "inid",NULL,"pmzsd")
    calculate <- function(b) .np_with_seed(488L,
      .np_udens_profile_inference(prepare(b),g,.05,99L,"pointwise"))
    expect_error(calculate(wide), "positive empirical donor variance")
    expect_true(all(calculate(ordinary)$se > 0))
  }
})
