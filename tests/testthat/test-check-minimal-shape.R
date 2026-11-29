test_that("shape projection and generated coordinates preserve their contracts without a pool", {
  # Default package checks do not open a worker pool. Exercise the coordinator
  # algebra here and the public fit/predict contract in the pooled shape suite.
  M <- rbind(c(1,1)/sqrt(2),c(1,-1)/sqrt(2))
  expect_equal(.np_shape_ldp(M,c(0,1),1L), c(1,-1)/sqrt(2))
  expect_identical(.np_shape_snap_generated(.3+.Machine$double.eps/4,.3),.3)
  expect_true(is.function(getS3method("shape.constrain","npregression")))
})
