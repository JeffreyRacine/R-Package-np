test_that("ordered joint NN density keeps the selected law, block length and original level", {
  d <- data.frame(x=seq(.01,.99,length.out=81),z=plogis(sin(1:81)+cos((1:81)/5)))
  g <- d[c(6L,24L,47L),]
  for (type in c("adaptive_nn","generalized_nn")) {
    fit <- npudensbw(dat=d,bws=c(21L,20L),bwtype=type,bandwidth.compute=FALSE)
    native <- as.numeric(fitted(npudens(bws=fit,tdat=d,edat=g)))
    for (law in c("fixed","geom")) {
      state <- .np_udens_joint_nn_prepare(fit,d,"bias-corrected","bootstrap",law,"symmetric-sd","all",5L)
      z <- .np_with_seed(243L,.np_udens_joint_nn_inference(state,g,.05,79L,c("pointwise","simultaneous","bonferroni")))
      expect_equal(z$original.center,native,tolerance=1e-8)
      expect_identical(z$settings$law,law)
      expect_equal(z$settings$block.selection$length,5)
      expect_true(z$settings$raw.critical >= 0)
      expect_true(all(z$intervals$simultaneous[,1,1]<=z$intervals$pointwise[,1,1]))
    }
  }
})
