test_that("whole-line CDF paired SD preserves kernel, scope and option boundaries", {
  x <- seq(-1,1,length.out=71L)
  d <- data.frame(x,y=sin(3*x) + cos(seq_along(x)))
  ctrl <- np_conditional_bias_control("pairs-score")
  for (k in c("gaussian","epanechnikov","uniform")) {
    b <- npcdistbw(y~x,data=d,bws=c(.31,.26),cykertype=k,bandwidth.compute=FALSE)
    admit <- function(cal,ctl=ctrl,law="inid",proper=FALSE)
      .np_conditional_control(ctl,b,TRUE,"bootstrap","bias-corrected",cal,law,FALSE,FALSE,proper)
    expect_identical(.np_conditional_display_construction(ctrl,"asymmetric-sd",b),"pairs-score-sd")
    expect_identical(.np_conditional_display_construction(ctrl,"default",b),"pairs-score")
    expect_true(admit("symmetric-sd"))
    expect_true(admit("asymmetric-sd"))
    expect_true(admit("default"))
    expect_error(admit("symmetric-sd",law="geom"))
    expect_error(admit("asymmetric-sd",proper=TRUE))
    expect_error(admit("asymmetric-sd",np_conditional_bias_control("pairs-score",pointwise="local-wilson")))
  }
})

test_that("compact whole-line paired SD requires its qualified response and law", {
  x <- seq(-1, 1, length.out=71L)
  d <- data.frame(x, y=sin(3*x) + cos(seq_along(x)))
  control <- np_conditional_bias_control("pairs-score")
  for (xkernel in c("uniform", "epanechnikov")) {
    for (ykernel in c("uniform", "epanechnikov", "gaussian")) {
      b <- npcdistbw(y~x, data=d, bws=c(.31,.26), cxkertype=xkernel,
                     cykertype=ykernel, bandwidth.compute=FALSE)
      admit <- function(interval, law="inid")
        .np_conditional_control(control,b,TRUE,"bootstrap","bias-corrected",
                                interval,law,FALSE,FALSE,FALSE)
      if (ykernel == "gaussian") {
        expect_error(admit("symmetric-sd"), "pairs-score")
      } else {
        expect_true(admit("symmetric-sd"))
        expect_true(admit("asymmetric-sd"))
        expect_error(admit("default"), "pairs-score")
        expect_error(admit("symmetric-sd","geom"), "pairs-score")
      }
    }
  }
})
