test_that("finite constant adaptive uniform CDF draws retain positive tail intervals", {
  d <- .np_with_seed(291L, {
    x <- runif(125L,-1.15,1.35)
    data.frame(x=x,y=rnorm(length(x),sin(2*x),.65))
  })
  b <- npcdistbw(y~x,data=d,bwtype="adaptive_nn",regtype="lc",
    cxkertype="uniform",cykertype="uniform",bws=c(21L,34L),bandwidth.compute=FALSE)
  p <- suppressWarnings(plot(b,errors="bootstrap",center="bias-corrected",bootstrap="inid",
    interval="reference-pairs",bias.control=np_conditional_bias_control("nearest-pairs"),
    random.seed=438L,B=399L,neval=8L,xtrim=.05,ytrim=0,band="all",output="data"))
  z <- as.data.frame(p,band="pointwise",panel=1L,target=1L)
  rows <- which(z$std_error == 0)
  expect_gt(length(rows),0L)
  expect_equal(p$inference[[1]]$calibration_details$constant_empirical_rows,rows)
  expect_true(all(z$bias_corrected[rows] %in% c(0,1)))
  expect_true(all(z$upper[rows] > z$lower[rows]))
  expect_true(all(is.finite(z$std_error)))
})
