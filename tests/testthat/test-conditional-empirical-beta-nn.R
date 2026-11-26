test_that("empirical response bounds preserve uncertainty at fitted CDF extremes", {
  x <- seq(-1.1,1.2,length.out=82); y <- 4+plogis(sin(x*11)+x/2)
  d <- data.frame(x,y)
  for(type in c("adaptive_nn","generalized_nn")){
    b <- npcdistbw(y~x,data=d,bws=c(17L,15L),bandwidth.compute=FALSE,bwtype=type,cykertype="beta",cykerbound="range")
    expect_true(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=TRUE))
    expect_true(.np_conditional_ann_admit(b,"asymptotic","", "default",FALSE,FALSE,FALSE,gaussian=TRUE,cdf=TRUE))
    expect_error(.np_conditional_ann_admit(b,"asymptotic","", "asymmetric-sd",FALSE,FALSE,FALSE,gaussian=TRUE,cdf=TRUE),"nearest-pairs")
    for (interval in c("symmetric-sd","asymmetric-sd")) {
      expect_true(.np_conditional_ann_admit(b,"bootstrap","inid",interval,FALSE,FALSE,FALSE,cdf=TRUE))
      expect_error(.np_conditional_ann_admit(b,"bootstrap","fixed",interval,FALSE,FALSE,FALSE,cdf=TRUE),"nearest-pairs")
    }
    g <- data.frame(x=c(-.4,.5,0),y=c(b$cykerlb,b$cykerub,median(y)))
    z <- .np_with_seed(981L,.np_conditional_ann_inference(b,x,y,g,99L,.05,TRUE))
    for (directional in c(FALSE,TRUE)) {
      s <- .np_with_seed(981L,.np_conditional_ann_inference(b,x,y,g,99L,.05,TRUE,
        paired.sd=TRUE,asymmetric=directional))
      expect_length(s$structural.endpoints,0L)
      expect_equal(s$center[1:2],c(0,1))
      expect_gt(s$bands$pointwise[1L,2L],0)
      expect_lt(s$bands$pointwise[2L,1L],1)
    }
    expect_length(z$structural.endpoints,0L)
    expect_gt(z$bands$pointwise[1L,2L],0)
    expect_lt(z$bands$pointwise[2L,1L],1)
    expect_true(all(z$bands$simultaneous[,1L]<=z$bands$pointwise[,1L]))
    expect_true(all(z$bands$bonferroni[,2L]>=z$bands$simultaneous[,2L]))
    expect_true(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=FALSE))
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


test_that("generalized beta density reuses the same paired ratios at its fitted response bounds", {
  x <- seq(-1.3,1.4,length.out=89L)
  y <- 5+plogis(sin(7*x)+x/4)
  d <- data.frame(x,y)
  opt <- list(formula=y~x,data=d,bws=c(16L,23L),bwtype="generalized_nn",cykertype="beta",bandwidth.compute=FALSE)
  b <- do.call(npcdensbw,c(opt,list(cykerbound="range")))
  twin <- do.call(npcdensbw,c(opt,list(cykerbound="fixed",cykerlb=b$cykerlb,cykerub=b$cykerub)))
  g <- expand.grid(x=c(-.9,.2,.75),y=c(b$cykerlb,median(y),b$cykerub))
  f <- function(b) .np_with_seed(143L,.np_conditional_ann_inference(b,x,y,g,99L,.05,FALSE))
  v <- f(b); w <- f(twin)
  expect_identical(v$center,w$center)
  expect_identical(v$original,w$original)
  expect_identical(v$bands,w$bands)
  expect_identical(v$se,w$se)
  expect_match(v$conditioning,"empirical response support")
  expect_length(v$structural.endpoints,0L)
  for (directional in c(FALSE,TRUE)) {
    calibration <- if (directional) "asymmetric-sd" else "symmetric-sd"
    expect_true(.np_conditional_ann_admit(b,"bootstrap","inid",calibration,FALSE,FALSE,FALSE))
    sd.fit <- function(bw) .np_with_seed(143L,.np_conditional_ann_inference(bw,x,y,g,99L,.05,FALSE,
      paired.sd=TRUE,asymmetric=directional))
    s <- sd.fit(b)
    known <- sd.fit(twin)
    expect_identical(s$bands,known$bands)
    expect_identical(s$se,known$se)
    expect_match(s$conditioning,"fitted empirical")
    expect_length(s$structural.endpoints,0L)
  }
})
