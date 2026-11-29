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

test_that("adaptive fitted-support beta density keeps a raw paired maximum in physical units", {
  x <- seq(-1,1,length.out=99); y <- 4+exp(sin(12*x)+x)
  d <- data.frame(x,y)
  b <- npcdensbw(y~x,data=d,regtype="lc",bws=c(18L,23L),bwtype="adaptive_nn",
                 bandwidth.compute=FALSE,cykertype="beta",cykerbound="range")
  g <- data.frame(x=0,y=c(b$cykerlb,median(y),b$cykerub))
  span <- b$cykerub-b$cykerlb
  u <- (y-b$cykerlb)/span
  t <- (g$y-b$cykerlb)/span
  rank <- c(.npcdhat_physical_bandwidth(b,"x"),.npcdhat_physical_bandwidth(b,"y"))
  lookup <- function(v,k) vapply(v,function(z)sort(abs(v-z))[k+1L],0.)
  rx <- lookup(x,rank[1L]); ry <- lookup(u,rank[2L])
  layer <- function(scale) {
    w <- dnorm(x/(rx*scale))/(rx*scale)
    precision <- 1/(ry*scale)^2
    vapply(t,function(at) weighted.mean(dbeta(u,1+at*precision,1+(1-at)*precision),w)/span,0.)
  }
  pilot <- 2*layer(1/sqrt(2))-layer(1)

  for (directional in c(FALSE,TRUE)) {
    z <- .np_with_seed(519L,.np_conditional_ann_inference(b,x,y,g,99L,.05,FALSE,
        paired.sd=TRUE,asymmetric=directional))
    gap <- abs(z$center-pilot)
    expect_gt(max(gap),1e-5)
    expect_gt(z$critical.raw,0)
    expect_true(all(z$bands$simultaneous[,"lower"]<=z$center-z$critical.raw-gap+1e-12))
    expect_true(all(z$bands$simultaneous[,"upper"]>=z$center+z$critical.raw+gap-1e-12))
    expect_length(z$structural.endpoints,0L)
    expect_match(z$endpoint.construction,"response spacing")
  }
})

test_that("compact conditioning with fitted beta response limits admits only qualified pairs", {
  d <- .np_with_seed(781L,{x <- runif(115L); data.frame(x=x,y=3+5*plogis(x+rnorm(115L)))})
  for (cdf in c(FALSE,TRUE)) for (kernel in c("epanechnikov","uniform")) {
    constructor <- if (cdf) npcdistbw else npcdensbw
    b <- constructor(y~x,data=d,bws=c(25L,33L),bandwidth.compute=FALSE,
      bwtype="generalized_nn",cxkertype=kernel,cykertype="beta",cykerbound="range")
    admit <- function(cal,law="inid") .np_conditional_ann_admit(b,"bootstrap",law,cal,
      FALSE,FALSE,FALSE,cdf=cdf)
    expect_true(admit("symmetric-sd"))
    expect_true(admit("asymmetric-sd"))
    expect_true(admit("default"))
    expect_error(admit("asymmetric-sd","fixed"),"nearest-pairs")
    expect_true(.np_conditional_ann_admit(b,"asymptotic","","default",FALSE,FALSE,FALSE,gaussian=TRUE,cdf=cdf))
    expect_error(.np_conditional_ann_admit(b,"asymptotic","","asymmetric-sd",FALSE,FALSE,FALSE,gaussian=TRUE,cdf=cdf),"nearest-pairs")
    g <- data.frame(x=c(.4,.4,.6),y=c(b$cykerlb,b$cykerub,median(d$y)))
    z <- .np_with_seed(710L,.np_conditional_ann_inference(b,d$x,d$y,g,99L,.05,cdf,
      paired.sd=TRUE,asymmetric=TRUE))
    expect_length(z$structural.endpoints,0L)
    expect_true(all(is.finite(z$bands$simultaneous)))
    if (cdf) expect_true(z$bands$simultaneous[1L,2L]>0 && z$bands$simultaneous[2L,1L]<1)
    pct <- .np_with_seed(710L,.np_conditional_ann_inference(b,d$x,d$y,g,99L,.05,cdf))
    expect_identical(pct$calibration,"pairs-percentile")
    expect_length(pct$structural.endpoints,0L)
    expect_true(all(pct$bands$simultaneous[,1L]<=pct$bands$pointwise[,1L]))
    if (cdf) expect_true(pct$bands$pointwise[1L,2L]>0 && pct$bands$pointwise[2L,1L]<1)
  }
})

test_that("bounded radial conditioning preserves sampling uncertainty at a fitted beta face", {
  d <- .np_with_seed(61L, {
    x <- runif(100L)
    data.frame(x=x,y=2+5*plogis(x+rnorm(length(x))))
  })
  for (type in c("generalized_nn","adaptive_nn")) {
    make <- function(k,ctor=npcdistbw) ctor(y~x,data=d,bws=c(k,23L),
      bandwidth.compute=FALSE,bwtype=type,cxkertype="epanechnikov",cxkerbound="range",
      cykertype="beta",cykerbound="range")
    b <- make(18L)
    g <- data.frame(x=c(.4,.4,.6),y=c(b$cykerlb,b$cykerub,median(d$y)))
    for (mode in c("gaussian","percentile","symmetric-sd","asymmetric-sd")) {
      gauss <- mode == "gaussian"
      cal <- if (mode %in% c("gaussian","percentile")) "default" else mode
      expect_true(.np_conditional_ann_admit(b,if (gauss) "asymptotic" else "bootstrap",
        if (gauss) "" else "inid",cal,FALSE,FALSE,FALSE,gaussian=gauss,cdf=TRUE))
      z <- .np_with_seed(46L,.np_conditional_ann_inference(b,d$x,d$y,g,99L,.05,TRUE,
        gaussian=gauss,paired.sd=cal!="default",asymmetric=mode=="asymmetric-sd"))
      expect_length(z$structural.endpoints,0L)
      expect_gt(z$bands$pointwise[1L,2L],0)
      expect_lt(z$bands$pointwise[2L,1L],1)
    }
    expect_error(.np_conditional_ann_inference(make(5L,npcdensbw),d$x,d$y,g,99L,.05,FALSE,
      paired.sd=TRUE), "response count above five")
  }
})

test_that("bounded conditioning and beta response density bands use response units", {
  d <- .np_with_seed(628L, {
    x <- rnorm(148L)
    data.frame(x=x,y=4.2+3.1*plogis(.65*x+rnorm(length(x))))
  })
  grid <- expand.grid(x=quantile(d$x,c(.2,.8)), y=quantile(d$y,c(0,.25,.8,1)))
  for (type in c("adaptive_nn","generalized_nn")) {
    for (bound in c("range","fixed")) {
      calc <- function(scale,offset) {
        y <- offset+scale*d$y
        args <- list(xdat=d["x"],ydat=data.frame(y),bwtype=type,bws=c(23,19),
          cxkertype="gaussian",cxkerbound="fixed",cxkerlb=min(d$x)-.1,cxkerub=Inf,
          cykertype="beta",cykerbound=bound,bandwidth.compute=FALSE)
        if (bound=="fixed") {
          args$cykerlb <- offset+scale*4.2
          args$cykerub <- offset+scale*7.3
        }
        b <- do.call(npcdensbw,args)
        g <- transform(grid,y=offset+scale*y)
        a <- .np_with_seed(77L,.np_conditional_ann_inference(b,d$x,y,g,99L,.05,FALSE))
        if (bound=="range") {
          expected <- if (type=="adaptive_nn") "observed response support" else "fitted empirical response support"
          expect_match(a$conditioning,expected)
        }
        lapply(a$bands,function(v) unname(v)*scale)
      }
      expect_equal(calc(1,0),calc(4,8),tolerance=5e-8)
    }
  }
})

test_that("sample and declared beta predictor bounds use the same fitted observations", {
  d <- .np_with_seed(743L,{
    x <- 2+4*runif(100)
    data.frame(x=x,y=3+5*plogis(.3*x+rnorm(100)))
  })
  for (nn in c("generalized_nn","adaptive_nn")) {
    bw <- function(dat,xb,ctor=npcdistbw,k=25L,limits=NULL) {
      args <- list(xdat=dat["x"],ydat=dat["y"],bws=c(k,21L),bwtype=nn,
        cxkertype="beta",cxkerbound=xb,cykertype="beta",cykerbound="range",
        bandwidth.compute=FALSE)
      if (xb=="fixed") {
        args$cxkerlb <- limits[1L]
        args$cxkerub <- limits[2L]
      }
      do.call(ctor,args)
    }
    a <- bw(d,"range")
    b <- bw(d,"fixed",limits=c(a$cxkerlb,a$cxkerub))
    g <- expand.grid(x=quantile(d$x,c(.15,.85)),y=c(a$cykerlb,a$cykerub))
    calc <- function(obj) .np_with_seed(382L,.np_conditional_ann_inference(
      obj,d$x,d$y,g,99L,.05,TRUE))
    expect_true(.np_conditional_ann_admit(a,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=TRUE))
    z <- calc(a)
    expect_identical(z$bands,calc(b)$bands)
    expect_length(z$structural.endpoints,0L)
    expect_true(all(z$bands$pointwise[1:2,2]>0))
    expect_true(all(z$bands$pointwise[3:4,1]<1))
    expect_error(.np_conditional_ann_inference(bw(d,"range",npcdensbw,5L),d$x,d$y,
      g,99L,.05,FALSE),"above five")
  }
})
