test_that("iid adaptive uniform density retains the extended predictor distance", {
  d <- data.frame(x=seq(-.9,.9,length.out=95L))
  d$y <- plogis(sin(3*d$x) + cos(seq_len(nrow(d))))
  grid <- expand.grid(x=c(-.7,.4),y=c(.2,.6))
  b <- npcdensbw(y~x,data=d,bws=c(14,183),bwtype="adaptive_nn",
    cxkertype="uniform",cykertype="uniform",cykerbound="range",bandwidth.compute=FALSE)
  call <- function(g,...) .np_conditional_ann_inference(b,d$x,d$y,g,99L,.05,FALSE,...)
  z <- .np_with_seed(41L,call(grid))
  native <- fitted(npcdens(bws=b,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"]))
  expect_equal(z$original,as.numeric(native),tolerance=1e-10)
  expect_true(all(is.finite(z$center)))
  expect_true(all(z$se>0))
  expect_error(call(data.frame(x=1,y=.3)), "observed conditioning range")
  for (directional in c(FALSE, TRUE)) {
    scaled <- .np_with_seed(41L,call(grid,paired.sd=TRUE,asymmetric=directional))
    expect_equal(scaled$original, z$original)
    expect_equal(scaled$se, z$se)
  }
  expect_error(call(grid,gaussian=TRUE), "interior unscaled")
})


test_that("iid bounded compact levels keep their extended X radius on either NN route", {
  d <- data.frame(x=seq(-.9,.9,length.out=95L))
  d$y <- plogis(sin(3*d$x)+cos(seq_len(nrow(d))))
  grid <- expand.grid(x=c(-.6,.3),y=c(.25,.65))
  for (cdf in c(FALSE,TRUE)) for (type in c("adaptive_nn","generalized_nn")) {
    make <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    b <- make(y~x,data=d,bws=c(18,185),bwtype=type,cxkertype="epanechnikov",
              cykertype="gaussian",cykerbound="fixed",cykerlb=0,cykerub=1,
              bandwidth.compute=FALSE)
    z <- .np_with_seed(193L,.np_conditional_ann_inference(b,d$x,d$y,grid,79L,.05,cdf))
    original <- fitted(fit(bws=b,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"]))
    expect_equal(z$original,as.numeric(original),tolerance=1e-9)
    expect_true(all(z$bands$simultaneous[,1L]<=z$bands$pointwise[,1L]))
    expect_error(.np_conditional_ann_inference(b,d$x,d$y,grid,79L,.05,cdf,gaussian=TRUE),
                 "interior unscaled")
  }
})
