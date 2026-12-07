test_that("signed adaptive density uses donor radii and preserves undefined draws", {
  x <- c(-1.7,-1.2,-.33,.1,.8,1.6,2.1,3.9)
  g <- c(-.7,.3,1.1)
  plan <- list(sorted=x, order=seq_along(x), kernel="gaussian",kernel.order=8L,
               grid=g,rank=3L,ann=TRUE)
  counts <- c(1L,0L,1L,2L,1L,2L,0L,1L)
  xx <- rep.int(x,counts)
  h <- vapply(xx,function(z)sort(abs(z-xx))[4L],0)
  layer <- function(s) {
    u <- sweep(outer(g,xx,"-"),2L,h*s,"/")
    v <- u*u
    # Use the native Gaussian8 coefficient retained by kernel.c and jksum.c.
    # The exact rational 1/48 defines a slightly different reference.
    polynomial <- 2.1875+v*(-2.1875+v*(.4375-.02083333333*v))
    rowMeans(sweep(dnorm(u)*polynomial,2L,s*h,"/"))
  }
  expect_equal(.np_udens_signed_nn_value(plan,counts,FALSE),layer(1),tolerance=1e-12)
  expect_equal(.np_udens_signed_nn_value(plan,counts),2*layer(1)-layer(2^(1/8)),tolerance=1e-12)
  expect_error(.np_udens_signed_nn_value(plan,c(8L,integer(7))),"zero or nonfinite")
})

test_that("higher-order adaptive density admits only the qualified interval and support", {
  d <- data.frame(x=sin(seq_len(81L)))
  b <- npudensbw(dat=d,bws=14,bwtype="adaptive_nn",ckertype="epanechnikov",
                 ckerorder=6L,bandwidth.compute=FALSE)
  ar <- list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",
             bias.control=np_udens_bias_control("nearest-pairs"),interval="reference-pairs",
             bootstrap="inid",band="all",neval=9L,B=99L,random.seed=14L,output="data")
  set.seed(200); before <- .Random.seed
  obj <- suppressWarnings(do.call(plot,ar))
  expect_identical(before,.Random.seed)
  z <- lapply(c("pointwise","simultaneous","bonferroni"),function(scope)
    as.data.frame(obj,target=1,panel=1,band=scope))
  expect_true(all(z[[3]]$lower<=z[[2]]$lower & z[[2]]$lower<=z[[1]]$lower &
                  z[[1]]$upper<=z[[2]]$upper & z[[2]]$upper<=z[[3]]$upper))
  expect_equal(z[[1]]$bias_corrected,fitted(npudens(bws=npudensbw(dat=d,bws=14,
    bwtype="adaptive_nn",ckertype="epanechnikov",ckerorder=8L,bandwidth.compute=FALSE),
    tdat=d,edat=data.frame(x=z[[1]]$eval_1))),tolerance=2e-8)
  for (calibration in c("symmetric-sd","asymmetric-sd")) {
    ar$interval <- calibration
    sd.plot <- suppressWarnings(do.call(plot,ar))
    panel <- as.data.frame(sd.plot,target=1,panel=1,band="simultaneous")
    expect_identical(panel$estimate,z[[2]]$estimate)
    expect_identical(panel$bias_corrected,z[[2]]$bias_corrected)
    if (calibration=="symmetric-sd")
      expect_equal(panel$upper-panel$bias_corrected,panel$bias_corrected-panel$lower)
    expect_identical(sd.plot$inference[[1]]$components$pointwise$interval,calibration)
  }
  ar$bootstrap <- "fixed"
  expect_error(do.call(plot,ar))
  expect_identical(before,.Random.seed)
})

test_that("signed generalized density ranks belong to each query across repeated donors", {
  x <- c(-1.7,-1.2,-.33,.1,.8,1.6,2.1,3.9)
  g <- c(-.7,.3,1.1)
  counts <- c(1L,0L,1L,2L,1L,2L,0L,1L)
  xx <- rep.int(x,counts)
  plan <- list(sorted=x, order=seq_along(x), grid=g, rank=3L,
               kernel="gaussian",kernel.order=4L,ann=FALSE)
  expected <- vapply(g,function(query) {
    h <- sort(abs(xx-query))[3L]
    u <- (xx-query)/h
    mean(dnorm(u)*(3-u^2)/(2*h))
  },0.)
  expect_equal(.np_udens_signed_nn_value(plan,counts,FALSE),expected,tolerance=1e-12)
  plan$grid <- x[1L]
  expect_error(.np_udens_signed_nn_value(plan,c(8L,integer(7L))),"nonfinite query radius")
})

test_that("signed ordered density reports its fitted order and requested block law", {
  d <- data.frame(x=.np_with_seed(200L,rnorm(97L)))
  for (type in c("adaptive_nn","generalized_nn")) for (kernel in c("gaussian","epanechnikov")) {
    b <- npudensbw(dat=d,bws=18L,bwtype=type,ckertype=kernel,ckerorder=4L,bandwidth.compute=FALSE)
    next.order <- npudensbw(dat=d,bws=18L,bwtype=type,ckertype=kernel,ckerorder=6L,bandwidth.compute=FALSE)
    for(law in c("fixed","geom")) {
      p <- suppressWarnings(plot(b,xdat=d,errors="bootstrap",bootstrap=law,interval="asymmetric-sd",
        center="bias-corrected",output="data",band="simultaneous",B=99L,neval=7L,random.seed=219L,
        bias.control=np_udens_bias_control("pilot-range"),boot.control=np_boot_control(blocklen=4L)))
      panel <- as.data.frame(p,panel=1L,target=1L,band="simultaneous")
      expected <- fitted(npudens(bws=next.order,tdat=d,edat=data.frame(x=panel$eval_1)))
      expect_equal(panel$bias_corrected,as.numeric(expected),tolerance=2e-8)
      expect_identical(p$inference[[1L]]$resampling_law,law)
      expect_true(all(panel$lower<=panel$bias_corrected & panel$upper>=panel$bias_corrected))
    }
  }
})
