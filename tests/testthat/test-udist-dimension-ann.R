test_that("adaptive joint CDF deletes each sample row at fixed donor rank", {
  x <- data.frame(a=c(-2,-1,0,0,1,2,4,5), b=c(0,1,-3,2,5,1,3,4),
                  c=c(4,-1,1,0,-2,5,1,2))
  g <- data.frame(a=c(-.4,1,7), b=c(0,-1,7), c=c(.5,0,7))
  counts <- c(2,3,4)
  n <- nrow(x)
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    bw <- npudistbw(dat=x, bwtype="adaptive_nn", ckertype=kernel, bws=counts, bandwidth.compute=FALSE)
    state <- .np_udist_orthant_prepare(bw,x,"bias-corrected","asymptotic",NULL,NULL,"all")
    expect_true(state$adaptive)
    expect_equal(state$rank,counts+1)
    cdf <- switch(kernel, gaussian=pnorm, epanechnikov=.np_conditional_epan_cdf, uniform=function(z) punif(z,-1,1))
    calc <- function(data) {
      radii <- lapply(seq_along(data),function(j) vapply(data[[j]],function(z)
        sort(abs(z-data[[j]]))[counts[j]+1L],0.))
      vapply(seq_len(nrow(g)),function(i) {
        z <- lapply(seq_along(data),function(j) (g[[j]][i]-data[[j]])/radii[[j]])
        mean(2*Reduce(`*`,lapply(z,cdf))-Reduce(`*`,lapply(z,function(v)cdf(v/sqrt(2)))))
      },0.)
    }
    row <- .np_udist_dimension_ann_tile(state$donors,g,cdf)
    loo <- vapply(seq_len(n),function(i) calc(x[-i,,drop=FALSE]),numeric(nrow(g)))
    expect_equal(row$center+row$offset,calc(x),tolerance=1e-12)
    expect_equal(row$factor,-sqrt((n-1)/n)*(loo-rowMeans(loo)),tolerance=1e-12)
    single <- .np_udist_dimension_ann_tile(state$donors,g[3L,,drop=FALSE],cdf)
    expect_equal(single$factor,row$factor[3L,,drop=FALSE],tolerance=1e-12)
    expect_equal(row$count,vapply(seq_len(nrow(g)),function(i) sum(x$a<=g$a[i] & x$b<=g$b[i] & x$c<=g$c[i]),integer(1)))
    # A donor must still have its next neighbour after deletion.
    limited <- npudistbw(dat=x,bwtype="adaptive_nn",ckertype=kernel,bws=rep(n-1,3),bandwidth.compute=FALSE)
    expect_error(.np_udist_orthant_prepare(limited,x,"bias-corrected","asymptotic",NULL,NULL,"all"),"below sample size")
  }
})
