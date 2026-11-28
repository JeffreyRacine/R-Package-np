test_that("bounded polynomial donor rows preserve both structural limits and ties", {
  x <- c(.07,.16,.19,.19,.42,.68,.72,.97)
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    rows <- .np_finite_cdf_rows(x, c(-1,0,.28,.7,1,1.2), .23, kernel)
    expect_equal(rows[1:2, ], matrix(0,2,length(x)))
    expect_equal(rows[5:6, ], matrix(1,2,length(x)))
    expect_equal(rows[,3], rows[,4])
    expect_equal(rows, .np_finite_cdf_rows(x,c(-1,0,.28,.7,1,1.2),.23,kernel,
        .np_quad_gauss(12L)), tolerance=1e-12)
  }
})
test_that("bounded polynomial CDF preserves explicit law, scope and corrected uncertainty", {
  x <- data.frame(x = seq(.023,.974,length.out=70L)^1.4)
  b <- npudistbw(dat=x,bws=.32,bandwidth.compute=FALSE,ckerbound="fixed",ckerlb=0,ckerub=1)
  s <- .np_udist_finite_prepare(b,x,"bias-corrected","asymptotic","inid",NULL)
  g <- data.frame(x=c(0,.25,.8,1))
  z <- .np_udist_finite_inference(s,g,.05,99L,"pointwise",TRUE)
  expect_identical(z$center[c(1,4)],c(0,1))
  expect_identical(z$se[c(1,4)],c(0,0))
  expect_identical(z$settings$draws,0L)
  expect_equal(z$intervals$pointwise[,1L,1L],z$center-qnorm(.975)*z$se)
  expect_error(.np_udist_finite_prepare(b,x,"bias-corrected","bootstrap","geom","pairs-percentile"),"iid percentiles")
})
