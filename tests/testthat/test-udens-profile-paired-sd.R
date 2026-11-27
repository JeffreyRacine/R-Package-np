test_that("joint density paired SD keeps local mass and profile uncertainty", {
  d <- data.frame(x=seq(-.7,.9,length.out=92L),group=factor(rep(1:2,46L)))
  b <- npudensbw(dat=d,bws=c(.19,.21),bandwidth.compute=FALSE)
  g <- d[c(5L,28L,60L),]
  for (mode in c("symmetric-sd","asymmetric-sd")) {
    st <- .np_udens_profile_prepare(b,d,"bias-corrected","bootstrap","inid",mode,"all")
    z <- .np_with_seed(139L,.np_udens_profile_inference(st,g,.05,79L,
                           c("pointwise","simultaneous","bonferroni")))
    a <- z$intervals
    expect_identical(z$settings$law,"inid")
    expect_identical(z$settings$calibration,mode)
    expect_gt(min(z$se),0)
    expect_true(all(a$simultaneous[,1,1]<=a$pointwise[,1,1]))
    expect_true(all(a$bonferroni[,2,1]>=a$simultaneous[,2,1]))
    if (mode=="symmetric-sd") expect_equal(rowMeans(a$pointwise[,,1]),z$center)
  }
  for (law in c("fixed","geom")) {
    ordered <- .np_udens_plot_prepare(np_udens_bias_control("pilot-range"),b,d,"bias-corrected",
      "bootstrap",law,"all","symmetric-sd",blocklen=3L)
    expect_true(ordered$time.joint.density)
    expect_identical(ordered$plot.law,law)
    expect_identical(ordered$plot.block.selection$length,3L)
  }
  expect_error(.np_udens_profile_prepare(b,d,"bias-corrected","bootstrap","wild","symmetric-sd","all"),
               "pilot-range")
})
