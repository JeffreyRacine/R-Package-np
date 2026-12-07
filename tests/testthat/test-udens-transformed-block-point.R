test_that("transformed-pilot block percentiles retain both signed curves", {
  i <- seq_len(100L)
  x <- exp(.6*sin(i*.29)+.33*cos(i*.61)+i/2000)
  df <- data.frame(x)
  b <- npudensbw(dat=df,bws=.31,bandwidth.compute=FALSE,
    ckertype="uniform",ckerbound="fixed",ckerlb=0,ckerub=Inf)
  bwctl <- np_udens_bias_control("transformed-pilot")
  request <- function(law,scope="pointwise",trim=.1,blocklen=4L) {
    plot(b,xdat=df,errors="bootstrap",bootstrap=law,interval="reference-pairs",
      band=scope,center="bias-corrected",bias.control=bwctl,
      boot.control=np_boot_control(blocklen=blocklen),B=199L,neval=5L,xtrim=trim,
      random.seed=414L,output="data")
  }
  for (law in c("fixed","geom")) {
    result <- request(law)
    frame <- as.data.frame(result)
    state <- .np_udens_log_pilot_prepare(b,df,"bias-corrected","bootstrap",law,
      "pairs-percentile","pointwise",4L,FALSE)
    grid <- data.frame(x=frame$eval_1)
    d <- .np_udens_log_donors(state,grid,grid$x,NULL)
    counts <- .np_with_seed(414L,.np_block_counts_drawer(length(x),199L,4L,law)(1L,199L))
    # Positive counts reconstruct uncentered bootstrap curves. Each curve
    # gets its own empirical quantile before taking the outer envelope.
    displayed <- d$rows %*% counts/length(x)
    companion <- (d$rows-d$bias) %*% counts/length(x)
    cuts <- function(v) t(apply(v,1L,quantile,c(.025,.975),type=1L,names=FALSE))
    a <- cuts(displayed)
    z <- cuts(companion)
    expect_equal(frame$lower,pmin(a[,1L],z[,1L]),tolerance=1e-12)
    expect_equal(frame$upper,pmax(a[,2L],z[,2L]),tolerance=1e-12)
    expect_equal(frame$bias_corrected,d$center,tolerance=1e-12)
    expect_equal(frame$std_error,apply(displayed,1L,sd),tolerance=1e-12)
    expect_identical(result$inference[[1L]]$components$pointwise$interval,"reference-pairs")
    expect_identical(result$inference[[1L]]$resampling_law,law)
    expect_identical(result$inference[[1L]]$draws,199L)
  }
  expect_error(request("inid"),"half-line")
  expect_error(request("fixed","simultaneous"),"interval|supported|available")
  expect_error(request("geom",trim=0),"deciles")
})
