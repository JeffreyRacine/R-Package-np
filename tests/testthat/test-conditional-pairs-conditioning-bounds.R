test_that("local-constant pairs ratios cancel the radial predictor normalizer", {
  d <- data.frame(x=seq(.01,.99,length.out=71))
  d$y <- sin(7*d$x) + cos(19*d$x)/3
  for (cdf in c(FALSE, TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    ab <- list(formula=y~x, data=d, regtype="lc", bws=c(.3,.18),
               bandwidth.compute=FALSE, cykertype="epanechnikov")
    bounded <- do.call(make,c(ab,list(cxkerbound="fixed",cxkerlb=0,cxkerub=1)))
    open <- do.call(make,ab)
    xx <- data.frame(x=c(0,.16,.65,.98,1))
    yy <- data.frame(y=c(-.7,.4,.9,-.1,.2))
    intervals <- function(b,g) .np_conditional_plot_interval(b,d[1],d[2],
       g,yy,cdf,"bootstrap","default",99L,.05,"pointwise",construction="pairs-score")
    a <- .np_with_seed(21L,suppressWarnings(intervals(open,xx)))
    b <- .np_with_seed(21L,suppressWarnings(intervals(bounded,xx)))
    expect_equal(b$err,a$err,tolerance=1e-11)
    xx$x[1L] <- -.01
    expect_error(intervals(bounded,xx),"inside the fitted conditioning support")
  }
})
