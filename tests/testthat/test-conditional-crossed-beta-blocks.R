test_that("ordered nearest beta response distinguishes conditioning support and target", {
  d <- data.frame(x=seq(.1,.9,length.out=64),y=seq(.22,.96,length.out=64))
  control <- np_conditional_bias_control("block-reference")
  for (type in c("adaptive_nn","generalized_nn")) {
    make <- function(xkernel,bound) {
      args <- list(xdat=d["x"],ydat=d["y"],regtype="lc",bwtype=type,
        bws=c(17L,22L),bandwidth.compute=FALSE,cxkertype=xkernel,cxkerbound=bound,
        cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1)
      if (bound=="fixed") {args$cxkerlb <- 0; args$cxkerub <- 1}
      do.call(npcdensbw,args)
    }
    admit <- function(b,cdf) .np_conditional_control(control,b,cdf,"bootstrap",
      "bias-corrected","default","geom",FALSE,FALSE,FALSE)
    for (kernel in c("epanechnikov","uniform")) {
      b <- make(kernel,"none")
      expect_true(admit(b,TRUE))
      expect_true(admit(b,FALSE))
      expect_error(admit(make(kernel,"fixed"),TRUE),"block-reference")
    }
    b <- make("beta","fixed")
    expect_true(admit(b,FALSE))
    expect_true(admit(b,TRUE))
    estimated <- make("beta","range")
    expect_true(admit(estimated,FALSE))
    expect_true(admit(estimated,TRUE))
  }
})
