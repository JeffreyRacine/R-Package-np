test_that("count-weighted local Gaussian likelihood agrees with literal repeated data", {
  x <- c(-4,-2.4,-.51,.12,.6,.91,2,5.2)
  at <- c(-1,.39,3.4); k <- 4L; mult <- c(1L,0L,2L,1L,1L,2L,0L,1L)
  plan <- list(sorted=x,order=seq_along(x),rank=k,grid=at,kernel="gaussian")
  actual <- .np_udens_gaussian_nn_value(plan,mult,components=TRUE)
  xx <- rep(x,mult)
  expected <- sapply(at,function(g){
    r <- sort(abs(xx-g))[k];u <- (xx-g)/r;v <- dnorm(u);s <- mean(v)/r
    a <- weighted.mean(u,v); b <- weighted.mean((u-a)^2,v)
    c(quadratic=s*exp(-a*a/(2*b))/sqrt(b),linear=s*exp(-a*a/2),original=s)
  })
  for (nm in names(actual))expect_equal(actual[[nm]],unname(expected[nm,]),tolerance=1e-12)
  bad <- plan;bad$grid <- x[1L]
  expect_error(.np_udens_gaussian_nn_value(bad,c(5L,0L,0L,0L,0L,1L,1L,1L)),"zero or nonfinite")
})
test_that("public Gaussian balloon density keeps ordinary selected-radius estimates", {
  d <- data.frame(x=seq(-2,2,length.out=85)^3)
  b <- npudensbw(dat=d,bws=17,bwtype="generalized_nn",ckertype="gaussian",bandwidth.compute=FALSE)
  args <- list(x=b,xdat=d,output="data",neval=9L,xtrim=.1)
  original <- as.data.frame(do.call(plot,args),target=1,panel=1)
  args <- c(args,list(B=99L,random.seed=23L,interval="reference-pairs",bootstrap="inid",
            center="bias-corrected",errors="bootstrap",band="all",bias.control=np_udens_bias_control("nearest-pairs")))
  set.seed(321L);save <- .Random.seed;z <- suppressWarnings(do.call(plot,args))
  p <- as.data.frame(z,band="pointwise",target=1,panel=1)
  expect_true(all(is.finite(p$bias_corrected)))
  expect_equal(p$estimate,original$estimate,tolerance=1e-12);expect_identical(save,.Random.seed)
})
