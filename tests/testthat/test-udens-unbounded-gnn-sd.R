test_that("generalized-neighbour SD bands preserve the corrected density owner", {
  set.seed(317L);d <- data.frame(x=rnorm(113L))
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    b <- npudensbw(dat=d,bwtype="generalized_nn",ckertype=kernel,bws=19,bandwidth.compute=FALSE)
    args <- list(x=b,xdat=d,errors="bootstrap",bootstrap="inid",band="all",center="bias-corrected",
                 bias.control=np_udens_bias_control("nearest-pairs"),neval=9L,B=99L,random.seed=177L,output="data")
    seed <- .Random.seed
    plot.data <- function(interval) suppressWarnings(do.call(plot,c(args,list(interval=interval))))
    base <- as.data.frame(plot.data("reference-pairs"),panel=1,target=1,band="pointwise")
    for (interval in c("symmetric-sd","asymmetric-sd")) {
      z <- plot.data(interval)
      f <- as.data.frame(z,panel=1,target=1,band="simultaneous")
      expect_equal(f$bias_corrected,base$bias_corrected,tolerance=1e-13)
      expect_equal(f$std_error,base$std_error,tolerance=1e-13)
      expect_identical(z$inference[[1L]]$components$simultaneous$interval,interval)
      expect_true(all(f$lower <= f$bias_corrected & f$bias_corrected <= f$upper))
      if (interval=="symmetric-sd")
        expect_equal((f$upper+f$lower)/2,f$bias_corrected,tolerance=1e-13)
    }
    expect_identical(seed,.Random.seed)
    args$interval <- "symmetric-sd"; args$bootstrap <- "geom"
    expect_error(do.call(plot,args),"nearest-pairs")
  }
})
