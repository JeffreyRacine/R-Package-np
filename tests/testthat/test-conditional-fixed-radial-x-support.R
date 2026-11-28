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

test_that("Gaussian-response paired SD keeps the selected interval and conditioning mass", {
  d <- data.frame(x=seq(.01,.99,length.out=120L))
  d$y <- sin(5*d$x)+cos(seq_along(d$x))
  control <- np_conditional_bias_control("pairs-score")
  for (kernel in c("epanechnikov","uniform")) {
    b <- npcdistbw(y~x,data=d,cxkertype=kernel,cxkerbound="range",
                   bws=c(.31,.22),bandwidth.compute=FALSE)
    query <- function(interval,law="inid") .np_conditional_control(control,b,TRUE,
        "bootstrap","bias-corrected",interval,law,FALSE,FALSE,FALSE)
    for (interval in c("symmetric-sd","asymmetric-sd")) {
      expect_true(query(interval))
      expect_error(query(interval,"fixed"),"inid")
      g <- expand.grid(x=c(.21,.49,.80),y=c(-.9,.45,1.25))
      z <- .np_with_seed(832L,.np_conditional_bounded_response(b,d$x,d$y,g,99L,.05,
          "all","bootstrap",TRUE,calibration=interval,score.cdf=TRUE))
      expect_identical(z$calibration,interval)
      expect_identical(z$law,"inid")
      expect_true(all(z$se>0))
    }
  }
})
