test_that("fixed radial predictor support cancels at the same conditional targets", {
  x <- seq(-.94,.89,length.out=83L)
  d <- data.frame(x, y=sin(3*x) + cos(seq_along(x)))
  grid <- expand.grid(x=c(-.94,-.3,.48,.89), y=c(-.8,.06,.75))
  for (cdf in c(FALSE, TRUE)) for (xkernel in c("gaussian","epanechnikov","uniform")) {
    ctor <- if (cdf) npcdistbw else npcdensbw
    args <- list(formula=y~x, data=d, cxkertype=xkernel, cykertype="epanechnikov",
                 bws=c(.32,.27), bandwidth.compute=FALSE)
    whole <- do.call(ctor,args)
    ctrl <- np_conditional_bias_control(if (cdf) "pairs-score" else "density-spacing")
    band <- function(bw) .np_with_seed(832L,
      .np_conditional_bounded_response(bw,d$x,d$y,grid,79L,.05,"all","bootstrap",cdf,
        density.spacing=!cdf,calibration="asymmetric-sd",score.cdf=cdf))
    target <- band(whole)
    for (limits in list(list(cxkerbound="range"),
                        list(cxkerbound="fixed",cxkerlb=-1,cxkerub=Inf),
                        list(cxkerbound="fixed",cxkerlb=-Inf,cxkerub=1),
                        list(cxkerbound="fixed",cxkerlb=-1,cxkerub=1))) {
      b <- do.call(ctor,c(args,limits))
      expect_true(.np_conditional_control(ctrl,b,cdf,"bootstrap","bias-corrected",
                                          "asymmetric-sd","inid",FALSE,FALSE,FALSE))
      expect_identical(band(b),target)
    }
  }
})
