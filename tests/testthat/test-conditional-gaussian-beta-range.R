test_that("Gaussian empirical-range beta CDFs keep sampling uncertainty at fitted extrema", {
  x <- seq(-1,1,length.out=104)
  y <- 2+3*plogis(sin(seq_along(x)*.871)+x)
  for (type in c("adaptive_nn","generalized_nn")) {
    b <- npcdistbw(xdat=data.frame(x),ydat=data.frame(y),bwtype=type,regtype="lc",
      bws=c(22L,25L),bandwidth.compute=FALSE,cykertype="beta",cykerbound="range")
    g <- data.frame(x=c(-.5,-.5,0,.5,.5),
                    y=c(b$cykerlb,min(y),median(y),max(y),b$cykerub))
    expect_true(b$cykerlb < min(y) && max(y) < b$cykerub)
    expect_true(.np_conditional_control(np_conditional_bias_control("nearest-jackknife"),b,TRUE,
      "asymptotic","bias-corrected","default",NULL,FALSE,FALSE,FALSE))
    z <- .np_with_seed(81L,.np_conditional_ann_inference(b,x,y,g,99L,.05,TRUE,gaussian=TRUE,band="all"))
    expect_equal(z$original,as.numeric(fitted(npcdist(bws=b,txdat=data.frame(x),tydat=data.frame(y),
      exdat=g["x"],eydat=g["y"]))),tolerance=1e-8)
    expect_gt(z$original[2L],0)
    expect_lt(z$original[4L],1)
    expect_length(z$structural.endpoints,0L)
    expect_gt(z$bands$pointwise[1L,2L],0)
    expect_lt(z$bands$pointwise[5L,1L],1)
  }
})
