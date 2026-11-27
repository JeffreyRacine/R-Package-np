test_that("time blocks retain the conditioning support of the fitted LC model", {
  x <- .1+seq(0,.8,length.out=111L)^1.3
  d <- data.frame(x,y=sin(8*x)+x/9)
  full.grid <- expand.grid(x=c(.1,.4,.8),y=c(-.5,.1,.7))
  for (kernel in c("gaussian","epanechnikov","uniform")) for (cdf in c(FALSE,TRUE)) for (type in c("adaptive_nn","generalized_nn")) {
    constructor <- if(cdf) npcdistbw else npcdensbw
    estimator <- if(cdf) npcdist else npcdens
    b <- constructor(y~x,data=d,bws=c(18L,22L),bwtype=type,regtype="lc",
      cxkertype=kernel,cxkerbound="fixed",cxkerlb=0,cxkerub=1,bandwidth.compute=FALSE)
    g <- full.grid
    if (kernel == "uniform" && type == "adaptive_nn") {
      selection <- .np_udist_bc_block_request(d["x"],"geom",4L)
      expect_error(.np_with_seed(849L,.np_conditional_ann_inference(b,d$x,d$y,g,79L,.05,cdf,
        band="all",block.selection=selection,paired.sd=TRUE)), "unresolved conditioning mass")
      g <- expand.grid(x=c(.3,.4,.5),y=c(-.5,.1,.7))
    }
    original <- fitted(estimator(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"]))
    selection <- .np_udist_bc_block_request(d["x"],"geom",4L)
    a <- .np_with_seed(849L,.np_conditional_ann_inference(b,d$x,d$y,g,79L,.05,cdf,
      band="all",block.selection=selection,paired.sd=TRUE))
    expect_equal(a$original,as.numeric(original),tolerance=1e-8)
    expect_identical(a$law,"geom")
    expect_equal(rowMeans(a$bands$simultaneous),a$center,tolerance=1e-13)
    expect_true(all(a$bands$bonferroni[,1L]<=a$bands$simultaneous[,1L]))
  }
})

