test_that("joint time-block density bands preserve the row profile and requested scopes", {
  x <- seq(.04,.96,length.out=101L)
  d <- data.frame(x=x,group=factor(rep(letters[1:3],length.out=length(x))))
  b <- npudensbw(dat=d,bws=c(.15,.21),bandwidth.compute=FALSE)
  ctl <- np_udens_bias_control("pilot-range")
  expect_error(.np_udens_time_group_prepare(b,d,"bias-corrected","fixed","pairs-percentile","all",NULL,TRUE),
               "explicit block length")
  g <- d[c(2L,39L,39L,75L,97L),,drop=FALSE]
  for (method in c("pairs-percentile","symmetric-sd","asymmetric-sd")) {
    state <- .np_udens_plot_prepare(ctl,b,d,"bias-corrected","bootstrap","geom","all",method,5L)
    value <- .np_with_seed(291L,.np_udist_block_reference(state,g,.05,79L,c("pointwise","simultaneous","bonferroni")))
    expect_identical(value$settings$stochastic.family.size,4L)
    expect_identical(value$settings$law,"geom")
    expect_equal(value$original.center,as.numeric(fitted(npudens(bws=b,tdat=d,edat=g))),tolerance=1e-12)
    v <- value$bands$simultaneous[,,1L]; small <- value$bands$pointwise[,,1L]
    expect_identical(unname(v[2L,]),unname(v[3L,]))
    expect_true(all(v[,1L]<=small[,1L] & v[,2L]>=small[,2L]))
    if (method=="symmetric-sd") expect_equal(rowMeans(v),value$center,tolerance=1e-13)
  }
})
