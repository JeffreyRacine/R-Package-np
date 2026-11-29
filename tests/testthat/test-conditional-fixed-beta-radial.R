test_that("fixed beta conditioning keeps its fitted support in radial response bands", {
  d <- data.frame(x=seq(-.9,.8,length.out=79L))
  d$y <- sin(4*d$x) + cos(seq_len(nrow(d)))
  grid <- expand.grid(x=c(-.9,0,.8),y=c(-.7,.1,.69))
  for (cdf in c(TRUE,FALSE)) for (k in c("gaussian","epanechnikov","uniform")) {
    make <- if (cdf) npcdistbw else npcdensbw
    args <- list(formula=y~x,data=d,bws=c(.3,.25),bandwidth.compute=FALSE,
                 cxkertype="beta",cykertype=k)
    b <- do.call(make,c(args,list(cxkerbound="range")))
    twin <- do.call(make,c(args,list(cxkerbound="fixed",cxkerlb=b$cxkerlb,cxkerub=b$cxkerub)))
    ctrl <- np_conditional_bias_control(if (cdf) "pairs-score" else "density-spacing")
    ok <- function(law) .np_conditional_control(ctrl,b,cdf,"bootstrap","bias-corrected",
                                               "symmetric-sd",law,FALSE,FALSE,FALSE)
    expect_true(ok("inid"))
    expect_error(ok("geom"))
    evalband <- function(bw) .np_with_seed(661L,
      .np_conditional_bounded_response(bw,d$x,d$y,grid,59L,.05,"all","bootstrap",cdf,
                                       density.spacing=!cdf,calibration="symmetric-sd",score.cdf=cdf))
    expect_identical(evalband(b),evalband(twin))
  }
})
