test_that("ordered bounded density keeps the fitted radius and support on both neighbour routes", {
  x <- seq(.06,.91,length.out=97L)^1.13
  d <- data.frame(x)
  grid <- d[c(2L,41L,90L),,drop=FALSE]
  for (type in c("adaptive_nn","generalized_nn")) for (mode in c("fixed","range")) {
    ar <- list(dat=d,bws=17L,bwtype=type,ckertype="uniform",ckerbound=mode,bandwidth.compute=FALSE)
    if (mode=="fixed") ar <- c(ar,list(ckerlb=0,ckerub=1))
    b <- do.call(npudensbw,ar)
    state <- .np_udens_time_group_prepare(b,d,"bias-corrected","fixed","symmetric-sd","all",4L,FALSE)
    z <- .np_with_seed(325L,.np_udist_block_reference(state,grid,.05,79L,c("pointwise","simultaneous","bonferroni")))
    expect_identical(state$empirical.bounds,mode=="range")
    expect_equal(z$original.center,as.double(fitted(npudens(bws=b,tdat=d,edat=grid))))
    expect_equal(rowMeans(z$intervals$simultaneous[,,1]),z$center)
    expect_true(all(z$se>0))
    expect_identical(z$settings$law,"fixed")
  }
})
