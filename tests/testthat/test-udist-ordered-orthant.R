test_that("time-block CDFs distinguish joint thresholds from structural support faces", {
  v <- seq(.04,.95,length.out=97L)
  d <- data.frame(a=v,b=rev(v),category=ordered(rep(1:3,length.out=length(v))))
  b <- npudistbw(dat=d,bws=c(.13,.16,.12),ckertype="beta",ckerbound="fixed",
                 ckerlb=c(0,0),ckerub=c(1,1),bandwidth.compute=FALSE)
  ctl <- np_udist_bias_control("block-reference")
  state <- .np_udist_plot_prepare(ctl,b,d,"bias-corrected","bootstrap","fixed","all",4L,
                                   calibration="symmetric-sd")
  g <- d[c(3,13,13,51,97),]
  g$a[1] <- 0
  g$a[2:3] <- g$b[2:3] <- .06
  g$category[2:3] <- levels(g$category)[1L]
  g$a[5] <- g$b[5] <- 1
  g$category[5] <- tail(levels(d$category),1L)
  z <- .np_with_seed(280L,.np_udist_block_reference(state,g,.05,99L,c("pointwise","simultaneous","bonferroni")))
  expect_identical(z$settings$structural.endpoints,c(1L,5L))
  expect_identical(z$settings$stochastic.family.size,2L)
  expect_equal(z$center[c(1,5)],c(0,1))
  expect_equal(z$intervals$simultaneous[2,,1],z$intervals$simultaneous[3,,1])
  expect_gt(z$intervals$pointwise[2,2L,1L],0)
  all.faces <- .np_with_seed(281L,.np_udist_block_reference(state,g[c(1,5),],.05,99L,"pointwise"))
  expect_equal(all.faces$settings$draws,0)
  expect_equal(unname(all.faces$intervals$pointwise[,,1]),cbind(c(0,1),c(0,1)))
  expect_error(.np_udist_plot_prepare(ctl,b,d,"bias-corrected","bootstrap","fixed","all",
                                      calibration="symmetric-sd"),"explicit block length")
})
