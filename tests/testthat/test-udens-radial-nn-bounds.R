test_that("bounded adaptive and generalized densities normalize at their fitted owners", {
  x <- c(-.76,-.52,-.21,.03,.24,.60,.88)
  g <- c(-.93,.15,.97)
  counts <- c(2L,1L,1L,0L,1L,0L,2L)
  xx <- rep.int(x,counts)
  for (ann in c(TRUE,FALSE)) {
    plan <- list(sorted=x,order=seq_along(x),grid=g,rank=3L,kernel="gaussian",
                 ann=ann,bounds=c(-1,1))
    ref <- vapply(g,function(t) {
      owner <- if(ann)xx else rep(t,length(xx))
      h <- vapply(owner,function(v)sort(abs(xx-v))[3L+as.integer(ann)],0.)
      f <- function(scale) {
        s <- h*scale
        dnorm(t,xx,s)/(pnorm(1,owner,s)-pnorm(-1,owner,s))
      }
      mean(2*f(1)-f(sqrt(2)))
    },0.)
    expect_equal(.np_udens_nn_two_scale(plan,counts),ref,tolerance=1e-12)
    plan$grid <- x[1]
    expect_error(.np_udens_nn_two_scale(plan,c(7L,integer(6))),"zero or nonfinite")
  }
})
