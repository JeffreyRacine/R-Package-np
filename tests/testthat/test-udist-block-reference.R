test_that("the folded CDF direction uses the selected circular block covariance", {
  project <- .np_udist_lag_projection
  expect_null(project(1:5, 3, "fixed"))
  expect_null(project(rep(1, 16), 3, "geom"))
  expect_null(project(rep(1:2, 10), 3, "geom"))
  x <- rep(seq_len(40L), each = 2L) * c(-1, 1)
  n <- length(x)
  u <- abs(rank(x) - (n + 1)/2)
  u <- u - mean(u)
  u <- u / sqrt(sum(u^2))
  k <- abs(outer(seq_len(n), seq_len(n), "-"))
  H <- ceiling(sqrt(n))
  for (law in c("fixed", "geom")) {
    weight <- function(j) {
      b <- if (law == "fixed")
        (26 * pmax(3 - j, 0) + pmax(2 - j, 0))/n else
        (1 - j/n) * (2/3)^j
      2 * pmax(1 - j/(2*H), 0) - pmax(1 - j/H, 0) - b
    }
    v <- drop((weight(k) + weight(n - k)) %*% u)
    d <- sum(u*v)
    p <- project(x, 3, law)
    expect_gt(d, p$threshold)
    expect_equal(p$contrast, d, tolerance = 1e-11)
    expect_equal(p$direction, v/sqrt(d), tolerance = 1e-11)
  }
})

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
