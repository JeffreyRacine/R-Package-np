test_that("time-group density rows match the signed fixed smoother in the original row order", {
  x <- sin(seq_len(64)*1.7) + seq_len(64)/103
  d <- data.frame(x); g <- data.frame(x=c(-.7,.25,.8))
  h <- .34
  b <- npudensbw(dat=d,bws=h,bandwidth.compute=FALSE)
  make <- function(law,L) .np_udens_plot_prepare(np_udens_bias_control("pilot-range"),
    b,d,"bias-corrected","bootstrap",law,"all","pairs-percentile",blocklen=L)
  for (law in c("fixed","geom")) {
    st <- make(law,4L)
    expect_identical(st$plot.block.selection$length,4L)
    v <- .np_udens_time_group_rows(st,g)
    K <- function(s) dnorm(outer(g$x,d$x,"-")/(h*s))/(h*s)
    near <- K(1/sqrt(2)); J <- 2*near-K(1)
    expect_equal(v$original.center,rowMeans(K(1)),tolerance=1e-13)
    expect_equal(v$center,rowMeans(J),tolerance=1e-13)
    expect_equal(v$factor,(J-rowMeans(J))/nrow(d),tolerance=1e-13)
    expect_equal(v$pilot,2*K(.5)-near,tolerance=1e-13)
  }
  expect_error(make("fixed",nrow(d)),"no resampling variation")
})

