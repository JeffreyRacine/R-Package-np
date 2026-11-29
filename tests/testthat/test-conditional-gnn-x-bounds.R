test_that("radial generalized conditioning bounds preserve the local-constant pairs ratios", {
  x <- seq(.05,.95,length.out=51)
  d <- data.frame(x=x, y=sin(8*x)+x)
  for (family in c("npcdensbw","npcdistbw")) {
    make <- get(family)
    make.bw <- function(type, bounded) {
      args <- list(formula=y~x,data=d,regtype="lc",bws=c(13L,16L),
                   cxkertype="epanechnikov",bwtype=type,bandwidth.compute=FALSE)
      if (bounded) args <- c(args,list(cxkerbound="fixed",cxkerlb=0,cxkerub=1))
      do.call(make,args)
    }
    bounded <- make.bw("generalized_nn",TRUE)
    admit <- function(b,cal="default") .np_conditional_ann_admit(b,"bootstrap","inid",
      cal,FALSE,FALSE,FALSE,cdf=family=="npcdistbw")
    expect_true(admit(bounded))
    expect_true(admit(make.bw("adaptive_nn",TRUE)))
    expect_true(admit(bounded,"symmetric-sd"))
    expect_true(admit(bounded,"asymmetric-sd"))
    expect_error(admit(bounded,"tail-envelope"),"nearest-pairs")
    eval <- function(b,grid) .np_with_seed(218L,.np_conditional_ann_inference(b,d$x,d$y,
      grid,39L,.05,family=="npcdistbw"))
    g <- data.frame(x=c(.08,.5,.91),y=c(-.25,.3,.7))
    z <- eval(bounded,g)
    base <- eval(make.bw("generalized_nn",FALSE),g)
    if (family=="npcdistbw") {
      expect_identical(z$bands,base$bands)
    } else {
      expect_match(z$endpoint.construction,"local conditional response spacing")
      for (scope in names(z$bands)) {
        expect_true(all(z$bands[[scope]][,1L] <= base$bands[[scope]][,1L]))
        expect_true(all(z$bands[[scope]][,2L] >= base$bands[[scope]][,2L]))
      }
    }
    expect_identical(z$center,base$center)
    expect_match(z$conditioning,"normalization cancels")
    g$x[1L] <- -.1
    expect_error(eval(bounded,g),"fitted support")
  }
})

test_that("new local conditional density reference includes an entire distance tie", {
  x <- c(-1,1,-2,2,-3,3,-4,4,-5,5,-6,6,-7,7,-8,8,-9,9,-10,10,-11,11,-12,12,-13,13,-14,14,-15,15,-16,16)
  y <- sin(x)+x/15
  # 32^(2/3) rounds up to 11; both donors at distance six must be included.
  local <- y[abs(x)<=6]
  target <- c(-.6,.35,1.2)
  reference <- function(x,y) .np_conditional_density_spacing(x,y,0,target,rep(1L,3),1:3,
      c(-Inf,Inf),.05,3L,FALSE,include.ties=TRUE)$point
  a <- reference(x,y)
  expect_identical(a,reference(rev(x),rev(y)))
  k <- ceiling(sqrt(length(local)))
  radius <- vapply(target,function(t)sort(abs(local-t))[k],0)
  p <- stats::qbeta(c(.025,.975),k,length(local)-k+1L)
  expected <- outer(1/(2*radius),p)
  expected[target<=min(local) | target>=max(local),1] <- 0
  expect_equal(a,expected,tolerance=1e-13)
})

test_that("bounded radial conditioning admits iid percentiles for compact response kernels", {
  x <- seq(.05,.95,length.out=73)
  d <- data.frame(x=x,y=sin(6*x)+2*x)
  for (kernel in c("epanechnikov","uniform")) {
    for (type in c("adaptive_nn","generalized_nn")) {
      b <- npcdistbw(y~x,data=d,bws=c(19,23),bandwidth.compute=FALSE,
                     bwtype=type,cxkertype="epanechnikov",cxkerbound="range",
                     cykertype=kernel)
      accept <- function(law) .np_conditional_ann_admit(b,"bootstrap",law,"default",
                                                        FALSE,FALSE,FALSE,cdf=TRUE)
      expect_true(accept("inid"))
      expect_error(accept("wild"),"nearest-pairs")
      g <- data.frame(x=c(.31,.63),y=c(1.1,.9))
      z <- .np_with_seed(208L,.np_conditional_ann_inference(b,x,d$y,g,99L,.05,TRUE))
      expect_identical(z$law,"inid")
      expect_true(all(is.finite(unlist(z$bands))))
    }
  }
})

test_that("a fitted beta predictor range retains its numerical support with whole-line responses", {
  d <- .np_with_seed(724L,{
    x <- 2+4*runif(125)
    data.frame(x=x,y=sin(x)+rnorm(length(x)))
  })
  g <- data.frame(x=c(3.1,4.8),y=c(-.3,.65))
  for (nn in c("adaptive_nn","generalized_nn")) {
    for (kernel in c("gaussian","epanechnikov","uniform")) {
      make <- list(formula=y~x,data=d,bws=c(24,28),bandwidth.compute=FALSE,
                   bwtype=nn,cxkertype="beta",cykertype=kernel)
      fitted.bw <- do.call(npcdistbw,c(make,list(cxkerbound="range")))
      fixed.bw <- do.call(npcdistbw,c(make,list(cxkerbound="fixed",
                              cxkerlb=fitted.bw$cxkerlb,cxkerub=fitted.bw$cxkerub)))
      expect_true(.np_conditional_ann_admit(fitted.bw,"bootstrap","inid","default",
                                            FALSE,FALSE,FALSE,cdf=TRUE))
      bands <- function(b) .np_with_seed(817L,.np_conditional_ann_inference(
        b,d$x,d$y,g,99L,.05,TRUE)$bands)
      expect_identical(bands(fitted.bw),bands(fixed.bw))
    }
  }
})
