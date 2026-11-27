test_that("time-ordered beta density uses original fitted limits and physical units", {
  d <- data.frame(x=3+5*seq(.04,.94,length.out=103L)^1.3)
  for (type in c("generalized_nn","adaptive_nn")) {
    b <- npudensbw(dat=d,bwtype=type,bws=19L,ckertype="beta",ckerbound="range",
                   bandwidth.compute=FALSE)
    a <- .np_udens_time_group_prepare(b,d,"bias-corrected","geom","symmetric-sd","all",4L,FALSE)
    expect_true(a$empirical.bounds)
    expect_identical(a$bounds,c(b$ckerlb,b$ckerub))
    g <- data.frame(x=c(a$bounds[1],d$x[50L],a$bounds[2]))
    z <- .np_with_seed(731L,.np_udist_block_reference(a,g,.05,79L,
                                    c("pointwise","simultaneous","bonferroni")))
    expect_equal(z$original.center,as.double(fitted(npudens(bws=b,tdat=d,edat=g))))
    expect_equal(rowMeans(z$intervals$simultaneous[,,1L]),z$center)
    expect_true(all(z$intervals$pointwise[c(1L,3L),1L,1L]<=0))
    expect_identical(z$settings$law,"geom")
  }
})
