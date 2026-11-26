test_that("joint CDF Gaussian marginal widths use known support and no draws", {
  d <- data.frame(x=seq(.02,.98,length.out=60L),y=seq(.98,.02,length.out=60L))
  b <- npudistbw(dat=d,bws=c(.12,.18),bandwidth.compute=FALSE,ckertype="beta",
                 ckerbound="fixed",ckerlb=c(0,0),ckerub=c(1,1))
  st <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic","inid",NULL,"pointwise")
  g <- data.frame(x=c(0,.04,.3,.3,1),y=c(.7,.04,.7,.7,1))
  set.seed(823L); before <- .Random.seed
  q <- .np_udist_orthant_inference(st,g,.05,99L,"pointwise")
  expect_identical(before,.Random.seed)
  expect_identical(q$settings$draws,0L)
  expect_identical(q$settings$stochastic.family.size,2L)
  expect_identical(q$center[c(1L,5L)],c(0,1))
  p <- q$intervals$pointwise[,,1L]
  expect_equal(p[1L,],c(0,0),ignore_attr=TRUE)
  expect_equal(p[5L,],c(1,1),ignore_attr=TRUE)
  expect_equal(p[3L,],p[4L,])
  expect_gte(p[2L,2L],1-(.025)^(1/60))
  expect_error(.np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic","inid",NULL,"pmzsd"),
               "symmetric SD")
  st <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid","symmetric-sd")
  z <- .np_udist_orthant_inference(st,g[c(1,5),],.05,99L,"simultaneous")
  expect_identical(before,.Random.seed)
  expect_identical(z$settings$draws,0L)
})
