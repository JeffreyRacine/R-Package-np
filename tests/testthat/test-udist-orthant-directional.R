test_that("directional paired CDF retains uncertainty in an empty orthant", {
  d <- data.frame(x=seq(.02,.98,length.out=80), z=seq(.98,.02,length.out=80))
  b <- npudistbw(dat=d,bws=c(.11,.13),bandwidth.compute=FALSE,ckertype="uniform",
                 ckerbound="fixed",ckerlb=c(0,0),ckerub=c(1,1))
  st <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid","asymmetric-sd")
  g <- data.frame(x=c(0,.02,.48,.48,1),z=c(.5,.02,.72,.72,1))
  z <- .np_with_seed(182L,.np_udist_orthant_inference(st,g,.05,99L,
                  c("pointwise","simultaneous","bonferroni")))
  expect_identical(z$settings$calibration,"asymmetric-sd")
  expect_identical(z$settings$stochastic.family.size,2L)
  expect_identical(z$settings$structural.endpoints,c(1L,5L))
  joint <- z$intervals$simultaneous[,,1L]
  expect_equal(joint[c(1L,5L),],rbind(c(0,0),c(1,1)),ignore_attr=TRUE)
  expect_equal(joint[3L,],joint[4L,])
  expect_gte(joint[2L,2L],1-(.05/4)^(1/nrow(d))-1e-12)
  expect_identical(z$se[2L],0)
  expect_error(.np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","fixed","asymmetric-sd"),
               "orthant-envelope")
})
