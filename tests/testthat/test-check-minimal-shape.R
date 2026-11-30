test_that("shape projection and generated coordinates preserve their contracts without a pool", {
  # The default check exercises the public fit separately in rank-local mode.
  M <- rbind(c(1,1)/sqrt(2),c(1,-1)/sqrt(2))
  M[1,] <- 1
  result <- .np_shape_linear_projection(M,c(2,1),1L,NULL,FALSE)
  expect_equal(result$weights,1+c(1,-1)/sqrt(2))
  expect_equal(result$upper,result$lower,tolerance=1e-8)
  expect_identical(.np_shape_snap_generated(.3+.Machine$double.eps/4,.3),.3)
  expect_true(is.function(getS3method("shape.constrain","npregression")))
})

test_that("the public density restriction and prediction run in a rank-local check", {
  .npRmpi_with_local_regression({
    x <- c(-1,1)
    fit <- npudens(npudensbw(dat=x,bws=.5,bandwidth.compute=FALSE))
    curve <- shape.constrain(fit,"nonincreasing",at="grid",grid=c(0,1))
    values <- predict(curve,component=TRUE,grid=c(0,1))
    expect_s3_class(curve,"npdensity")
    expect_lt(unname(weights(curve))[2],.28)
    expect_equal(values,drop(outer(c(0,1),x,function(t,u) dnorm(t,u,.5)) %*% weights(curve))/2)
    expect_lte(abs(diff(values)-curve$shape$diagnostics$tolerance),
               curve$shape$diagnostics$roundoff)
  })
})
