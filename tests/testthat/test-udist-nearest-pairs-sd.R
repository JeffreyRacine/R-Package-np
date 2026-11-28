test_that("nearest-pairs inverts the two sides and omits deterministic endpoints from the family", {
  mu <- c(0,.28,.78,1)
  pilot <- c(0,.31,.71,1)
  x <- c(-.06,-.02,-.01,0,0,.01,.02,.12,.16,.21)
  roots <- rbind(x*0,x,-x*.6,x*0)
  ans <- .np_udist_nn_sd_intervals(roots+mu,mu,pilot,c(TRUE,FALSE,FALSE,TRUE),.1,
                                     c("pointwise","simultaneous","bonferroni"),2L)
  p <- sqrt(2*mean(pmax(x,0)^2)); n <- sqrt(2*mean(pmin(x,0)^2))
  z <- quantile(pmax(x/p,-x/n),.9,type=1,names=FALSE)
  expect_equal(unname(ans$intervals$pointwise[2,,1L]),c(.28-z*p,.31+z*n))
  for (v in ans$intervals) {
    expect_equal(unname(v[1,,1]),c(0,0))
    expect_equal(unname(v[4,,1]),c(1,1))
  }
  expect_error(.np_udist_nn_sd_intervals(abs(roots)+mu,mu,pilot,
     c(TRUE,FALSE,FALSE,TRUE),.1,"pointwise",2L),"one-sided")
})
test_that("nearest-pairs records its calibration and preserves adjacent choices", {
  d <- data.frame(x=seq(.035,.95,length.out=65)^1.2)
  b <- npudistbw(dat=d,bws=8,bwtype="adaptive_nn",ckertype="beta",ckerbound="fixed",
                 ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
  ar <- list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",bootstrap="inid",B=99L,
             random.seed=512L,neval=7L,output="data",band="pointwise",
             bias.control=np_udist_bias_control("nearest-pairs"))
  set.seed(827);before <- .Random.seed
  ar$interval <- "asymmetric-sd-envelope"
  v <- suppressWarnings(do.call(plot,ar))
  expect_identical(v$inference[[1]]$components$pointwise$interval,ar$interval)
  expect_identical(.Random.seed,before)
  ar$interval <- "normal-sd"
  expect_error(do.call(plot,ar),"radial pointwise normal")
  ar$interval <- "asymmetric-sd-envelope";ar$boot.control <- np_boot_control(nonfixed="frozen")
  expect_error(do.call(plot,ar),"exact resampled radii")
})

