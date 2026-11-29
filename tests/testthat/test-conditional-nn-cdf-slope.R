test_that("interior nearest-neighbour CDF slopes respect the fitted derivative and support", {
  n <- 100L
  x <- seq(-.9,.9,length.out=n)
  y <- plogis(sin(2*x)+cos(seq_len(n)))
  d <- data.frame(x,y)
  grid <- data.frame(x=c(-.5,.2,.2,.4,.1), y=c(.3,.6,.6,0,1))
  for (type in c("adaptive_nn","generalized_nn")) {
    b <- npcdistbw(y~x,data=d,bws=c(20,26),bwtype=type,
                   cykertype="gaussian",cykerbound="fixed",cykerlb=0,cykerub=1,
                   bandwidth.compute=FALSE)
    call <- function(g,band="all") .np_with_seed(291L,
      .np_cdf_nn_slope_inference(b,x,y,g,99L,.05,band))
    z <- call(grid)
    nat <- gradients(npcdist(bws=b,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"],gradients=TRUE))
    expect_equal(z$original,as.numeric(nat),tolerance=1e-9)
    expect_identical(z$se[4:5],c(0,0))
    expect_identical(z$center[4:5],c(0,0))
    for (s in c("pointwise","simultaneous","bonferroni")) {
      expect_equal(z$bands[[s]][2,],z$bands[[s]][3,])
      expect_true(all(z$bands[[s]][4:5,]==0))
    }
    plain <- call(grid[1:2,,drop=FALSE])
    expect_equal(plain$bands$simultaneous,z$bands$simultaneous[1:2,,drop=FALSE])
    expect_identical(call(grid[4:5,,drop=FALSE])$B,0L)
    expect_equal(call(grid,"pointwise")$bands$pointwise,z$bands$pointwise)
    expect_error(call(data.frame(x=min(x),y=.4)),"sample deciles")
  }
})
