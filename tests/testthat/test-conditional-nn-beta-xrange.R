test_that("ordered nearest beta conditioning uses the fitted predictor support", {
  d <- data.frame(x=seq(1.2,2.8,length.out=83L))
  d$y <- cos(3*d$x)+d$x/7
  grid <- expand.grid(x=c(min(d$x),2,max(d$x)),y=c(-.7,.45,1.1))
  ctrl <- np_conditional_bias_control("block-reference")
  selection <- .np_udist_bc_block_request(d["x"],"fixed",2L)
  for (type in c("adaptive_nn","generalized_nn")) for (cdf in c(FALSE,TRUE)) {
    make <- if(cdf) npcdistbw else npcdensbw
    base <- list(xdat=d["x"],ydat=d["y"],regtype="lc",bwtype=type,bws=c(23L,28L),
                 cxkertype="beta",cykertype="gaussian",bandwidth.compute=FALSE)
    observed <- do.call(make,c(base,list(cxkerbound="range")))
    declared <- do.call(make,c(base,list(cxkerbound="fixed",cxkerlb=observed$cxkerlb,
                                         cxkerub=observed$cxkerub)))
    expect_true(.np_conditional_control(ctrl,observed,cdf,"bootstrap",
                "bias-corrected","default","fixed",FALSE,FALSE,FALSE))
    evaluate <- function(b) .np_with_seed(152L,
      .np_conditional_ann_inference(b,d$x,d$y,grid,39L,.05,cdf,block.selection=selection))
    expect_identical(evaluate(observed),evaluate(declared))
    for (kernel in c("epanechnikov", "uniform")) {
      base$cykertype <- kernel
      observed <- do.call(make,c(base,list(cxkerbound="range")))
      declared <- do.call(make,c(base,list(cxkerbound="fixed",cxkerlb=observed$cxkerlb,
                                           cxkerub=observed$cxkerub)))
      expect_true(.np_conditional_control(ctrl,observed,cdf,"bootstrap","bias-corrected",
                                          "default","fixed",FALSE,FALSE,FALSE))
      expect_identical(evaluate(observed),evaluate(declared))
    }
  }
})
