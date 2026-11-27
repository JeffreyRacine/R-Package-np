test_that("independent bounded beta response bands use the fitted finite supports", {
  d <- data.frame(x=seq(2.1,5.9,length.out=91L))
  d$y <- 3.4+.9*sin(2*d$x)
  g <- expand.grid(x=c(2.6,4.1,5.3),y=c(2,3.2,4.1,5))
  for (cdf in c(TRUE,FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    b <- make(y~x,data=d,bws=c(.46,.54),bandwidth.compute=FALSE,
              cykertype="beta",cykerbound="fixed",cykerlb=2,cykerub=5,
              cxkertype="beta",cxkerbound="fixed",cxkerlb=2,cxkerub=6)
    a <- function(method) .np_with_seed(350L,.np_conditional_bounded_response(
      b,d$x,d$y,g,99L,.05,"all",method,cdf=cdf))
    native <- fitted(fit(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"]))
    set.seed(218L)
    rng <- .Random.seed
    z <- a("asymptotic")
    p <- a("bootstrap")
    expect_equal(z$original,as.numeric(native),tolerance=1e-11)
    expect_identical(z$center,p$center)
    for (v in list(z,p)) {
      expect_true(all(v$bands$simultaneous[,1]<=v$bands$pointwise[,1]))
      expect_true(all(v$bands$simultaneous[,2]>=v$bands$pointwise[,2]))
      if(cdf) expect_equal(v$se[g$y %in% c(2,5)],rep(0,6L))
    }
    expect_identical(rng,.Random.seed)
  }
})

test_that("fixed beta predictor support reaches the bounded radial response owner", {
  d <- data.frame(x=seq(2.02,4.9,length.out=89L))
  d$y <- 2+plogis(sin(2*d$x)+cos(seq_len(nrow(d))))
  g <- expand.grid(x=c(2.36,3.33,4.61),y=c(2.23,2.58,2.76))
  ctrl <- np_conditional_bias_control("bounded-response")
  for (cdf in c(TRUE,FALSE)) for (kernel in c("gaussian","epanechnikov","uniform")) {
    make <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    args <- list(formula=y~x,data=d,bws=c(.31,.62),bandwidth.compute=FALSE,
                 cxkertype="beta",cxkerbound="range",cykertype=kernel,cykerbound="range")
    b <- do.call(make,args)
    admitted <- function(method,law) .np_conditional_control(ctrl,b,cdf,method,
        "bias-corrected","default",law,FALSE,FALSE,FALSE)
    expect_true(admitted("asymptotic",""))
    expect_true(admitted("bootstrap","inid"))
    expect_error(admitted("bootstrap","fixed"),"bounded-response")
    yfit <- fitted(fit(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"]))
    for (method in c("asymptotic","bootstrap")) {
      z <- .np_with_seed(452L,.np_conditional_bounded_response(b,d$x,d$y,g,79L,.05,"all",method,cdf))
      expect_equal(z$original,as.numeric(yfit),tolerance=2e-8)
      expect_true(all(z$bands$simultaneous[,1]<=z$bands$pointwise[,1]))
    }
  }
})

test_that("certified constant Gaussian conditioning is retained in beta PDF pairs draws", {
  x <- seq(-1,1,length.out=83L)
  y <- plogis(sin(4*x)+cos(seq_along(x)))
  g <- expand.grid(x=c(-1,0,1), y=c(.15,.6,.88))
  b <- npcdensbw(y~x,cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1,
                 bws=c(.13,1e5),bandwidth.compute=FALSE)
  flat <- .np_with_seed(81L,.np_conditional_bounded_response(b,x,y,g,99L,.05,
                                                            "all","bootstrap",cdf=FALSE))
  native <- fitted(npcdens(bws=b,txdat=data.frame(x),tydat=data.frame(y),
                           exdat=g["x"],eydat=g["y"]))
  expect_match(flat$conditioning,"native predictor weights constant")
  expect_equal(flat$original,as.numeric(native),tolerance=2e-12)
  expect_identical(flat$center[1L],flat$center[2L])
  expect_true(all(flat$bands$simultaneous[,1L]<=flat$bands$pointwise[,1L]))
  expect_error(.np_conditional_bounded_response(b,x,y,g,99L,.05,"all","asymptotic",cdf=FALSE),
               "near-constant kernel")
  expect_error(.np_conditional_bounded_response(b,x,y,g,99L,.05,"all","bootstrap",cdf=TRUE),
               "near-constant kernel")
})
