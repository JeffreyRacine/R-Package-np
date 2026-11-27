test_that("fixed beta conditioning admits compact-response iid percentile CDFs", {
  x <- seq(-.9,.9,length.out=105L)
  d <- data.frame(x=x,y=sin(4*x)+cos(13*x))
  g <- data.frame(x=c(-.59,.08,.51),y=c(.14,-.08,.27))
  control <- np_conditional_bias_control("pairs-score")
  admit <- function(b,law="inid",grad=FALSE)
    .np_conditional_control(control,b,TRUE,"bootstrap","bias-corrected","default",law,grad,FALSE,FALSE)
  for (k in c("epanechnikov","uniform")) {
    args <- list(formula=y~x,data=d,cxkertype="beta",cxkerbound="fixed",
      cxkerlb=-1,cxkerub=1,cykertype=k,bandwidth.compute=FALSE)
    at <- function(scale) do.call(npcdistbw,c(args,list(bws=c(.33,.43)*scale)))
    b <- at(1)
    expect_true(admit(b))
    expect_error(admit(b,"fixed"),"pairs-score")
    expect_error(admit(b,grad=TRUE),"pairs-score")
    z <- .np_with_seed(419L,.np_conditional_bounded_response(b,d$x,d$y,g,199L,.05,"all","bootstrap",score.cdf=TRUE))
    fit <- function(b) as.numeric(fitted(npcdist(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"])))
    expect_equal(z$center,2*fit(b)-fit(at(sqrt(2))),tolerance=2e-8)
    expect_identical(z$correction,"pairs-score")
    expect_identical(z$calibration,"pairs-percentile")
    expect_identical(z$law,"inid")
    args$cykerbound <- "range"
    expect_error(admit(at(1)),"pairs-score")
  }
})
