test_that("empirical response bounds preserve uncertainty at fitted CDF extremes", {
  x <- seq(-1.1,1.2,length.out=82); y <- 4+plogis(sin(x*11)+x/2)
  d <- data.frame(x,y)
  for(type in c("adaptive_nn","generalized_nn")){
    b <- npcdistbw(y~x,data=d,bws=c(17L,15L),bandwidth.compute=FALSE,bwtype=type,cykertype="beta",cykerbound="range")
    expect_true(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=TRUE))
    expect_error(.np_conditional_ann_admit(b,"asymptotic","", "default",FALSE,FALSE,FALSE,gaussian=TRUE,cdf=TRUE),"nearest-pairs")
    expect_error(.np_conditional_ann_admit(b,"bootstrap","inid","symmetric-sd",FALSE,FALSE,FALSE,cdf=TRUE),"nearest-pairs")
    g <- data.frame(x=c(-.4,.5,0),y=c(b$cykerlb,b$cykerub,median(y)))
    z <- .np_with_seed(981L,.np_conditional_ann_inference(b,x,y,g,99L,.05,TRUE))
    expect_length(z$structural.endpoints,0L)
    expect_gt(z$bands$pointwise[1L,2L],0)
    expect_lt(z$bands$pointwise[2L,1L],1)
    expect_true(all(z$bands$simultaneous[,1L]<=z$bands$pointwise[,1L]))
    expect_true(all(z$bands$bonferroni[,2L]>=z$bands$simultaneous[,2L]))
    if(type=="generalized_nn")expect_error(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=FALSE),"nearest-pairs")
  }
})
test_that("empirical density lower spacing uses both sides of the observation", {
  x <- seq(-1,1,length.out=77); y <- exp(x+cos(11*x))
  targets <- c(min(y),median(y),max(y))
  z <- .np_conditional_density_spacing(x,y,.1,targets,rep(1L,3L),1:3,range(y),.05,3L,TRUE,estimated.hull=TRUE)
  expect_equal(z$point[c(1,3),1L],c(0,0))
  expect_equal(z$joint[c(1,3),1L],c(0,0))
  expect_true(all(z$joint[,2L]>=z$point[,2L]))
})

