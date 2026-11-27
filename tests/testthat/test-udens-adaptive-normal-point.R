test_that("central adaptive density normal intervals use the actual requested scale", {
  i <- seq_len(80L)
  d <- data.frame(x=sin(.73*i)+.012*i)
  bw <- function(kernel,type="adaptive_nn") npudensbw(dat=d,bws=17L,bwtype=type,
                      ckertype=kernel,bandwidth.compute=FALSE)
  run <- function(b,law="inid",trim=.1,interval="normal-sd") {
    a <- list(x=b,xdat=d,center="bias-corrected",neval=5L,xtrim=trim,output="data",
              interval=interval,band="pointwise",random.seed=337L)
    if(law=="inid") a <- c(a,list(errors="bootstrap",bootstrap="inid",B=199L,
                                   bias.control=np_udens_bias_control("nearest-pairs")))
    else a <- c(a,list(errors="asymptotic",bias.control=np_udens_bias_control("pilot-range")))
    do.call(plot,a)
  }
  for(kernel in c("uniform","gaussian")) for(law in if(kernel=="uniform")c("inid","gaussian")else "inid"){
    b <- bw(kernel)
    z <- run(b,law)
    v <- as.data.frame(z,target=1L,panel=1L)
    other <- as.data.frame(suppressWarnings(run(b,law,interval="symmetric-sd")),target=1L,panel=1L)
    expect_equal(v$std_error,other$std_error,tolerance=1e-12)
    expect_equal(v$bias_corrected,other$bias_corrected,tolerance=1e-12)
    expect_equal(v$lower,v$bias_corrected-qnorm(.975)*v$std_error,tolerance=1e-12)
    expect_equal(v$upper,v$bias_corrected+qnorm(.975)*v$std_error,tolerance=1e-12)
    expect_identical(z$inference[[1L]]$components$pointwise$interval,"normal-sd")
    expect_error(run(b,law,.05),"sample deciles")
  }
  expect_error(run(bw("epanechnikov")),"nearest-pairs density requires")
  expect_error(run(bw("gaussian","generalized_nn")),"nearest-pairs density requires")
  expect_error(run(bw("gaussian"),"gaussian"),"pilot-range requires")
})
