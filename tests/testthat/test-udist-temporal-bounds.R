test_that("temporal CDF intervals separate known and empirical endpoint uncertainty",{
  x <- seq(.015,.985,length.out=89L); d <- data.frame(x)
  for (mode in c("fixed","range")) {
    ar <- list(dat=d,bws=.11,bandwidth.compute=FALSE,ckertype="uniform",ckerbound=mode)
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

test_that("ordered CDF donor rows retain representable upper-tail fluctuations", {
  x <- seq(.1,.6,length.out=100)
  for (kernel in c("gaussian","beta")) {
    grid <- if (kernel=="gaussian") .8 else .7
    h <- .015
    row <- .np_udist_block_cdf_layer(x,grid,h,kernel,c(0,1),TRUE)
    if (kernel=="beta") {
      reference <- pbeta(grid,1+x/h^2,1+(1-x)/h^2,lower.tail=FALSE)
    } else {
      top <- pnorm((1-x)/h,lower.tail=FALSE)
      reference <- (pnorm((grid-x)/h,lower.tail=FALSE)-top)/(pnorm(x/h)-top)
    }
    expect_gt(max(abs(row)),0)
    expect_lt(max(abs(as.double(row)+reference))/max(reference),1e-10)
  }
})
