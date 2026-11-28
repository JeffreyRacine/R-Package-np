test_that("signed NN CDF primitives reproduce the fitted integrated kernel at both scales", {
  u <- c(-50, -sqrt(5), -.43, 0, .82, sqrt(5), 50)
  for (kernel in c("gaussian","epanechnikov")) for (order in c(4L,6L,8L)) {
    native <- .np_conditional_high_integral(c(0,1),u,1,kernel,order)[1L,]
    expect_equal(as.numeric(.np_udist_signed_primitive(u,kernel,order)),native,tolerance=2e-8)
    v <- .np_udist_signed_primitive(c(-Inf,Inf),kernel,order)
    expect_equal(v,c(0,1))
  }
})
test_that("higher-order NN CDF admission is confined to the explicit iid empirical envelope", {
  d <- data.frame(x=seq(-1,1,length.out=53))
  for(type in c("generalized_nn","adaptive_nn")){
    b <- npudistbw(dat=d,bwtype=type,ckertype="epanechnikov",ckerorder=6L,bws=7,bandwidth.compute=FALSE)
    prepare <- function(control,law,method="bootstrap",cal="pairs-percentile")
      .np_udist_plot_prepare(control,b,d,"bias-corrected",method,law,"all",NULL,FALSE,cal)
    st <- prepare(np_udist_bias_control("orthant-envelope"),"inid")
    expect_equal(st$kernel.order,6L)
    for (interval in c("symmetric-sd","asymmetric-sd")) {
      ss <- prepare(np_udist_bias_control("orthant-envelope"),"inid",cal=interval)
      expect_identical(ss$plot.calibration,interval)
      expect_identical(ss$kernel.order,st$kernel.order)
      expect_false(ss$known)
      expect_error(prepare(np_udist_bias_control("orthant-envelope"),"geom",cal=interval),"orthant-envelope")
    }
    expect_error(prepare(np_udist_bias_control("orthant-envelope"),"geom"),"orthant-envelope")
    expect_error(prepare(np_udist_bias_control("nearest-jackknife"),"inid","asymptotic",NULL),"second-order")
    expect_error(prepare(NULL,"inid"),"second-order")
  }
})
