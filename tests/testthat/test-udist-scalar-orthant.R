test_that("the scalar CDF band includes the uniform empirical reference on sample-selected grids", {
  x <- data.frame(z = seq(.008,.989,length.out=67)^1.2)
  b <- npudistbw(dat=x,bws=.17,bandwidth.compute=FALSE,ckertype="epanechnikov",ckerorder=6,
                 ckerbound="fixed",ckerlb=0,ckerub=1)
  g <- data.frame(z=c(0,min(x$z),median(x$z),max(x$z),1))
  prepare <- function(b) .np_udist_orthant_prepare(b,x,"bias-corrected","bootstrap","inid","pairs-percentile")
  call <- function(b) .np_with_seed(412L,.np_udist_orthant_inference(prepare(b),g,.05,199L,
                                                 c("pointwise","simultaneous","bonferroni")))
  a <- call(b)
  fn <- ecdf(x$z)(g$z)
  eps <- sqrt(log(40)/(2*nrow(x)))
  edges <- c(1L,5L)
  for(scope in c("simultaneous","bonferroni")){
    lim <- a$intervals[[scope]][,,1L]
    expect_true(all(lim[-edges,1L] <= pmax(0,fn[-edges]-eps)))
    expect_true(all(lim[-edges,2L] >= pmin(1,fn[-edges]+eps)))
    expect_equal(unname(lim[edges,]),matrix(c(0,1,0,1),2L))
  }
  expect_equal(a$intervals$pointwise[edges,1L,1L],c(0,1))
  b <- npudistbw(dat=x,bws=.17,bandwidth.compute=FALSE,ckerbound="range")
  g <- data.frame(z=range(x$z))
  a <- call(b)
  expect_length(a$settings$structural.endpoints,0L)
  expect_true(all(a$intervals$simultaneous[,2L,1L]>a$intervals$simultaneous[,1L,1L]))
})


test_that("one-sided Gaussian high orders are refused in the scalar extension", {
  x <- data.frame(z=seq(3.1,9.9,length.out=70))
  for (order in c(6L,8L)) for (lower in c(TRUE,FALSE)) {
    b <- npudistbw(dat=x,bws=.72,bandwidth.compute=FALSE,ckertype="gaussian",
                   ckerorder=order,ckerbound="fixed",ckerlb=if(lower) 3 else -Inf,
                   ckerub=if(lower) Inf else 10)
    expect_error(.np_udist_orthant_prepare(b,x,"bias-corrected","bootstrap",
             "inid","pairs-percentile"),"one-sided fixed support")
  }
})
