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

test_that("one-sided density spacing widens complete interior windows and respects reflection", {
  x <- c(-.34,-.18,-.11,-.06,-.024,-.01,.01,.28,.41,.63,.9)
  g <- c(-.345,0,.4)
  k <- 5L
  r <- vapply(g,function(z)sort(abs(x-z))[k],0)
  base <- matrix(rep(c(.12,.42),each=3L),3)
  a <- .np_udens_directional_spacing(x,g,r,k,c(-.35,Inf),.05,base)
  expect_identical(a[1L,],base[1L,])
  expect_equal(a,.np_udens_directional_spacing(-x,-g,r,k,c(-Inf,.35),.05,base),tolerance=1e-14)
  j <- 2L
  trials <- k-1L
  offset <- x-g[j]
  inner <- abs(offset)<r[j]
  left <- sum(inner & offset<0)
  L <- stats::binom.test(left,trials,conf.level=.975)$conf.int
  prob <- stats::qbeta(c(.0125,.9875),k,length(x)-k+1)
  expect_equal(unname(a[j,]),c(min(base[j,1],prob[1]*min(L[1],1-L[2])/r[j]),
                                max(base[j,2],prob[2]*max(L[2],1-L[1])/r[j])))
})
