test_that("conditional response spacings use the fitted order and bandwidth", {
  d <- data.frame(x=seq(-1,1,length.out=71L))
  d$y <- sin(5*d$x)+cos(13*d$x)
  g <- data.frame(x=c(-.8,0,.65),y=c(.32,-.15,.73))
  for (kernel in c("gaussian","epanechnikov","uniform")) for (p in if (kernel=="uniform") 2L else c(2L,4L,6L,8L)) {
    args <- list(formula=y~x, data=d, bandwidth.compute=FALSE, cykertype=kernel)
    if (kernel != "uniform") args$cykerorder <- p
    at <- function(sc) do.call(npcdensbw, c(args, list(bws=c(.29*sc^(2/p), .34*sc))))
    bw <- at(1)
    ref <- function(sc) {
      b <- at(sc)
      fitted(npcdens(bws=b,txdat=d[1],tydat=d[2],exdat=g[1],eydat=g[2]))
    }
    z <- .np_conditional_bounded_response(bw,d$x,d$y,g,99L,.05,"pointwise",
                                         "asymptotic",cdf=FALSE,density.spacing=TRUE)
    expect_equal(z$original,unname(ref(1)),tolerance=2e-11,ignore_attr=TRUE)
    expect_equal(z$center,unname(2*ref(1)-ref(sqrt(2))),tolerance=2e-11,ignore_attr=TRUE)
    expect_equal(rowMeans(z$bands$pointwise),z$center,tolerance=5e-14)
    expect_identical(z$B,0L)
  }
})
test_that("response density spacings refuse unsupported fits and resampling laws", {
  d <- data.frame(x=seq(-1,1,length.out=45L));d$y <- sin(4*d$x)
  b <- npcdensbw(y~x,data=d,bws=c(.3,.4),bandwidth.compute=FALSE)
  control <- np_conditional_bias_control("density-spacing")
  ok <- function(b, cdf=FALSE,law="inid",gradients=FALSE,calibration="default")
    .np_conditional_control(control,b,cdf,"bootstrap","bias-corrected",calibration,law,gradients,FALSE,FALSE)
  expect_true(ok(b))
  expect_error(ok(b,cdf=TRUE),"density-spacing")
  expect_error(ok(b,law="fixed"),"density-spacing")
  expect_error(ok(b,gradients=TRUE),"density-spacing")
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    second <- npcdensbw(y~x,data=d,bws=c(.3,.4),cykertype=kernel,bandwidth.compute=FALSE)
    expect_true(ok(second))
    expect_true(ok(second,calibration="symmetric-sd"))
    expect_true(ok(second,calibration="asymmetric-sd"))
    expect_error(ok(second,law="geom",calibration="symmetric-sd"),"density-spacing")
  }
  for (xkernel in c("epanechnikov", "uniform")) {
    for (ykernel in c("gaussian", "epanechnikov", "uniform")) {
      compact <- npcdensbw(y~x, data=d, bws=c(.3,.4), bandwidth.compute=FALSE,
                           cxkertype=xkernel, cykertype=ykernel)
      for (cal in c("default", "symmetric-sd", "asymmetric-sd"))
        expect_true(ok(compact, calibration=cal))
      expect_true(.np_conditional_control(control, compact, FALSE, "asymptotic",
                                          "bias-corrected", "default", "", FALSE, FALSE, FALSE))
    }
    compact <- npcdensbw(y~x, data=d, bws=c(.3,.4), bandwidth.compute=FALSE,
                         cxkertype=xkernel, cykerorder=4L)
    expect_error(ok(compact), "density-spacing")
  }
  fourth <- npcdensbw(y~x,data=d,bws=c(.3,.4),cykerorder=4L,bandwidth.compute=FALSE)
  expect_true(ok(fourth))
  for (kernel in c("gaussian", "epanechnikov")) {
    for (order in c(4L, 6L, 8L)) {
      signed <- npcdensbw(y~x, data=d, bws=c(.3,.4), bandwidth.compute=FALSE,
                          cykertype=kernel, cykerorder=order)
      expect_true(ok(signed, calibration="symmetric-sd"))
      expect_true(ok(signed, calibration="asymmetric-sd"))
      expect_error(ok(signed, law="geom", calibration="symmetric-sd"), "density-spacing")
    }
  }
  bounded.x <- npcdensbw(y~x, data=d, bws=c(.3,.4), bandwidth.compute=FALSE,
                         cxkerbound="range", cykerorder=4L)
  expect_error(ok(bounded.x, calibration="asymmetric-sd"), "density-spacing")
  b2 <- npcdensbw(y~x,data=d,bws=c(.3,.4),cykerbound="range",bandwidth.compute=FALSE)
  expect_error(ok(b2),"density-spacing")
})

test_that("density-spacing legends identify each bootstrap maximum", {
  ctrl <- np_conditional_bias_control("density-spacing")
  identifier <- function(cal) .np_conditional_display_construction(ctrl,cal)
  for (cal in c("symmetric-sd","asymmetric-sd")) {
    labels <- .np_plot_all_band_legend_labels("bootstrap",identifier(cal))
    expect_match(unname(labels["pointwise"]),"pairs SD")
    expect_match(unname(labels["simultaneous"]),"raw and standardized")
    expect_match(unname(labels["bonferroni"]),"joint envelope")
  }
  expect_match(unname(.np_plot_all_band_legend_labels("bootstrap",identifier("default"))["simultaneous"]),"conditioning-curve")
  expect_match(unname(.np_plot_all_band_legend_labels("asymptotic",identifier("default"))["simultaneous"]),"Gaussian")
})
