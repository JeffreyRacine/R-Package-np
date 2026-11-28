test_that("higher-order fixed CDF normal intervals retain their signed two-scale donors", {
  d <- data.frame(x=seq(-1.4, 1.7, length.out=72L)^3)
  g <- data.frame(x=c(-.3, 0, .55))
  h <- .42
  for (kernel in c("gaussian", "epanechnikov")) {
    b <- npudistbw(dat=d, bws=h, ckertype=kernel, ckerorder=4, bandwidth.compute=FALSE)
    K <- if (kernel=="gaussian") function(v) pnorm(v)+.5*v*dnorm(v) else function(v) {
      z <- pmax(-sqrt(5)+0*v, pmin(sqrt(5)+0*v, v))
      .5+.75/sqrt(5)*(1.875*z-1.25*z^3/3+.175*z^5/5)
    }
    u <- outer(g$x, d$x, "-")/h
    raw <- K(u); A <- (4*raw-K(u/sqrt(2)))/3
    ct <- .np_with_seed(129L, rmultinom(99L,nrow(d),rep(1/nrow(d),nrow(d))))
    for (method in c("asymptotic","bootstrap")) {
      paired <- method=="bootstrap"
      s <- .np_udist_orthant_prepare(b,d,"bias-corrected",method,if(paired)"inid",NULL,"pmzsd")
      v <- .np_with_seed(129L,.np_udist_orthant_inference(s,g,.05,99L,"pointwise"))
      expect_equal(v$original.center,rowMeans(raw),tolerance=2e-8)
      expect_equal(v$center,rowMeans(A),tolerance=2e-8)
      ref <- if(paired)apply(A%*%ct/nrow(d),1,sd) else apply(A,1,sd)/sqrt(nrow(d))
      expect_equal(v$se,ref,tolerance=2e-8)
      expect_identical(v$settings$draws,if(paired)99L else 0L)
    }
  }
})
