test_that("the positive-mixture median selector admits only its fitted domain", {
  d <- data.frame(x=seq(-1,1,length.out=61))
  d$y <- sin(seq_len(nrow(d))) + d$x
  b <- npcdistbw(y~x,data=d,bws=c(.4,.5),bwscaling=FALSE,bandwidth.compute=FALSE)
  expect_true(.np_plot_quantile_root_eligible(b,.5))
  for (tau in list(.25,.75,c(.25,.5))) expect_false(.np_plot_quantile_root_eligible(b,tau))
  for (field in c("type","cxkertype","cykertype","cxkerbound","cykerbound","cxkerorder","cykerorder","xndim")) {
    other <- b
    other[[field]] <- switch(field,type="generalized_nn",cxkertype="epanechnikov",
       cykertype="epanechnikov",cxkerbound="fixed",cykerbound="fixed",cxkerorder=4L,cykerorder=4L,xndim=2L)
    expect_false(.np_plot_quantile_root_eligible(other,.5))
  }
  p <- npcdistbw(y~x,data=d,regtype="lp",degree=1L,bernstein.basis=TRUE,
                  bws=c(.4,.5),bwscaling=FALSE,bandwidth.compute=FALSE)
  expect_false(.np_plot_quantile_root_eligible(p,.5))
})
