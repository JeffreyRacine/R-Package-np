test_that("ordered interior NN counts support bounded radial responses and compact conditioning", {
  d <- data.frame(x=seq(0.05,.96,length.out=80L),y=seq(2.12,4.87,length.out=80L))
  ctrl <- np_conditional_bias_control("block-reference")
  for (cdf in c(FALSE,TRUE)) for (type in c("adaptive_nn","generalized_nn")) {
    ctor <- if (cdf) npcdistbw else npcdensbw
    for (xk in c("epanechnikov","uniform")) for (yk in c("gaussian","epanechnikov","uniform")) {
      bw <- ctor(y~x,data=d,regtype="lc",bwtype=type,bws=c(18L,20L),
        bandwidth.compute=FALSE,cxkertype=xk,cykertype=yk,cxkerbound="range",
        cykerbound="fixed",cykerlb=2,cykerub=5)
      admit <- function(law,cal) .np_conditional_control(ctrl,bw,cdf,"bootstrap",
        "bias-corrected",cal,law,FALSE,FALSE,FALSE)
      expect_true(admit("geom","asymmetric-sd"))
      expect_true(admit("fixed","default"))
      expect_error(admit("inid","default"),"block-reference")
    }
  }
})
