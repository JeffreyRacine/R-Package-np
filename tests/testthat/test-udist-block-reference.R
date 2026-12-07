test_that("dependent CDF reference keeps the selected law and uses time groups", {
  d <- data.frame(x=sin(seq(0,12,length.out=80))+.001*seq_len(80))
  b <- npudistbw(dat=d,bws=.32,bandwidth.compute=FALSE,ckertype="epanechnikov")
  ar <- list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",bootstrap="geom",
    boot.control=np_boot_control(blocklen=4),bias.control=np_udist_bias_control("block-reference"),
    interval="reference-pairs",band="all",B=99L,neval=6L,output="data",random.seed=38L)
  set.seed(101);before <- .Random.seed
  a <- suppressWarnings(do.call(plot,ar));expect_identical(before,.Random.seed)
  expect_identical(a$inference[[1]]$resampling_law,"geom")
  sc <- c("pointwise","simultaneous","bonferroni")
  v <- lapply(sc,function(t) as.data.frame(a,band=t,panel=1,target=1))
  expect_true(all(v[[1]]$lower >= v[[2]]$lower & v[[2]]$lower >= v[[3]]$lower))
  expect_true(all(v[[1]]$upper <= v[[2]]$upper & v[[2]]$upper <= v[[3]]$upper))
  ar$bootstrap <- "inid";ar$boot.control <- NULL
  expect_error(do.call(plot,ar),"fixed or geometric")
})
test_that("a block CDF family consisting of known endpoints consumes no draws", {
  d <- data.frame(x=seq(.01,.99,length.out=61L))
  b <- npudistbw(dat=d,bws=.19,bandwidth.compute=FALSE,ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1)
  st <- .np_udist_plot_prepare(np_udist_bias_control("block-reference"),b,d,
                            "bias-corrected","bootstrap","fixed","all",3L,FALSE,"pairs-percentile")
  set.seed(720L);before <- .Random.seed
  r <- .np_udist_block_reference(st,data.frame(x=c(0,1)),.05,199L,c("pointwise","simultaneous","bonferroni"))
  expect_identical(before,.Random.seed)
  expect_identical(r$settings$draws,0L)
  for(v in r$intervals)expect_equal(unname(v[,,1]),cbind(c(0,1),c(0,1)))
})
