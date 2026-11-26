test_that("independent directional conditional NN bands match their declared domain", {
  x <- seq(.02,.98,length.out=81L)
  d <- data.frame(x,y=plogis(sin(4*x)+cos(seq_along(x))))
  ctrl <- np_conditional_bias_control("nearest-pairs")
  for (bw in c("adaptive_nn","generalized_nn")) for (cdf in c(FALSE,TRUE)) {
    for (ker in c("epanechnikov","uniform","gaussian","beta")) {
      args <- list(formula=y~x,data=d,bws=c(14L,16L),bwtype=bw,
                   cykertype=ker,bandwidth.compute=FALSE)
      if (ker=="beta") args <- c(args,list(cykerbound="fixed",cykerlb=0,cykerub=1))
      b <- do.call(if (cdf) npcdistbw else npcdensbw,args)
      admit <- function(law="inid",g=FALSE)
        .np_conditional_control(ctrl,b,cdf,"bootstrap","bias-corrected","asymmetric-sd",law,g,FALSE,FALSE)
      expect_true(admit())
      expect_error(admit("geom"))
      expect_error(admit(g=TRUE))
      expect_identical(.np_conditional_display_construction(ctrl,"asymmetric-sd",b),"nearest-directional-sd")
      expect_identical(.np_conditional_display_construction(ctrl,"symmetric-sd",b),"nearest-sd")
      if (ker=="beta") {
        b$cykerbound <- "range"
        if (cdf) {
          expect_true(admit())
          expect_identical(.np_conditional_display_construction(ctrl,"asymmetric-sd",b),"bounded-nearest-asymmetric-sd")
        } else if (bw=="generalized_nn") {
          expect_true(admit())
          expect_identical(.np_conditional_display_construction(ctrl,"asymmetric-sd",b),"nearest-directional-sd")
        } else expect_error(admit())
      }
    }
  }
  b <- npcdensbw(y~x,data=d,bws=c(5L,16L),bwtype="adaptive_nn",cykertype="beta",
                 cykerbound="fixed",cykerlb=0,cykerub=1,bandwidth.compute=FALSE)
  expect_error(.np_conditional_ann_inference(b,d$x,d$y,data.frame(x=.5,y=.4),
    99L,.05,FALSE,paired.sd=TRUE,asymmetric=TRUE),"count above five")
  lab <- .np_plot_all_band_legend_labels("bootstrap","nearest-directional-sd")
  expect_match(unname(lab["simultaneous"]),"directional standardized")
  expect_match(unname(lab["pointwise"]),"directional pairs SD")
})
