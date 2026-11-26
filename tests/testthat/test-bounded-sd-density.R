test_that("bounded NN density SD bands share their draws and preserve the requested tails", {
  x <- seq(-.91,.95,length.out=79L)^3
  d <- data.frame(x)
  bw <- npudensbw(dat=d,bws=16L,bandwidth.compute=FALSE,bwtype="adaptive_nn",
                  ckertype="gaussian",ckerbound="fixed",ckerlb=-1,ckerub=1)
  request <- list(x=bw,xdat=d,center="bias-corrected",errors="bootstrap",bootstrap="inid",
                  band="all",bias.control=np_udens_bias_control("nearest-pairs"),
                  neval=7L,B=79L,random.seed=149L,output="data")
  panels <- lapply(c("symmetric-sd","asymmetric-sd"),function(interval) {
    z <- suppressWarnings(do.call(plot,c(request,list(interval=interval))))
    expect_identical(z$inference[[1L]]$components$pointwise$interval,interval)
    w <- lapply(c("pointwise","simultaneous","bonferroni"),function(s)
      as.data.frame(z,panel=1L,target=1L,band=s))
    expect_true(all(w[[2L]]$lower<=w[[1L]]$lower & w[[2L]]$upper>=w[[1L]]$upper))
    expect_true(all(w[[3L]]$lower<=w[[2L]]$lower & w[[3L]]$upper>=w[[2L]]$upper))
    w[[1L]]
  })
  expect_identical(panels[[1L]]$bias_corrected,panels[[2L]]$bias_corrected)
  expect_identical(panels[[1L]]$std_error,panels[[2L]]$std_error)
  expect_false(identical(panels[[1L]]$lower,panels[[2L]]$lower) &&
               identical(panels[[1L]]$upper,panels[[2L]]$upper))
})
