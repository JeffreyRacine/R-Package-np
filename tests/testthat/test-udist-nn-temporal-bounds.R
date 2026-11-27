test_that("bounded time-block nearest-neighbour CDF intervals separate known and empirical endpoint uncertainty",{
  x <- seq(.015,.985,length.out=89L); d <- data.frame(x)
  for (type in c("generalized_nn","adaptive_nn")) for (mode in c("fixed","range")) {
    ar <- list(dat=d,bws=12L,bwtype=type,bandwidth.compute=FALSE,ckertype="uniform",ckerbound=mode)
    if (mode=="fixed") ar <- c(ar,list(ckerlb=0,ckerub=1))
    b <- do.call(npudistbw,ar)
    g <- data.frame(x=c(b$ckerlb,.5,b$ckerub))
    st <- .np_udist_plot_prepare(np_udist_bias_control("block-reference"),b,d,
      "bias-corrected","bootstrap","geom","all",calibration="pairs-percentile",blocklen=4L)
    z <- .np_with_seed(71L,.np_udist_block_reference(st,g,.05,59L,c("pointwise","simultaneous","bonferroni")))
    expect_equal(z$original.center,as.numeric(fitted(npudist(bws=b,tdat=d,edat=g))))
    expect_identical(z$settings$law,"geom")
    if (mode=="fixed") {
      expect_equal(z$intervals$simultaneous[c(1,3),,1],matrix(c(0,1,0,1),2),ignore_attr=TRUE)
      expect_equal(z$settings$structural.endpoints,c(1,3))
    } else {
      expect_gt(z$intervals$pointwise[1,2,1],z$intervals$pointwise[1,1,1])
      expect_lt(z$intervals$pointwise[3,1,1],1)
      expect_length(z$settings$structural.endpoints,0)
    }
  }
})

test_that("an interior ordered CDF retains representable adaptive Gaussian survival", {
  x <- seq(.1,.5,length.out=83L)
  plan <- list(sorted=x,order=seq_along(x),grid=.94,rank=6L,kernel="gaussian",
               ann=TRUE,bounded=TRUE,bounds=c(0,1),tail.pivot=median(x))
  for (weights in list(rep(1L,length(x)),rep(c(1L,2L,0L),length.out=length(x)))) {
    sample <- rep(x,weights)
    radius <- vapply(sample,function(t) sort(abs(sample-t))[7L],0)
    survival <- function(s) {
      h <- s*radius
      right <- pnorm((sample-1)/h)
      mean((pnorm((sample-.94)/h)-right)/(1-pnorm(-sample/h)-right))
    }
    target <- survival(sqrt(2))-2*survival(1)
    value <- .np_udist_nn_pairs_value(plan,weights)
    expect_gt(target,0)
    expect_identical(1+target,1)
    expect_equal(value/target,1,tolerance=2e-12)
  }
})
