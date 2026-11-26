test_that("bounded-response time blocks retain the fitted extended X radius", {
  x <- seq(.02,.97,length.out=113L)
  y <- 2+.5*sin(5*x)+x
  d <- data.frame(x,y)
  grid <- expand.grid(x=c(.08,.45,.9),y=c(1.9,2.6,3.5))
  sel <- .np_udist_bc_block_request(d["x"],"geom",4L)
  for (type in c("adaptive_nn","generalized_nn")) {
    cdf <- type=="generalized_nn"
    bw <- if(cdf) npcdistbw else npcdensbw
    fit <- if(cdf) npcdist else npcdens
    b <- bw(y~x,data=d,bws=c(17L,225L),bandwidth.compute=FALSE,
      bwtype=type,regtype="lc",cykerbound="fixed",cykerlb=1,cykerub=5)
    z <- .np_with_seed(335L,.np_conditional_ann_inference(b,x,y,grid,59L,.05,cdf,block.selection=sel))
    v <- fitted(fit(bws=b,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"]))
    expect_equal(z$original,as.numeric(v),tolerance=1e-10)
    expect_identical(z$law,"geom")
    expect_true(all(z$bands$simultaneous[,1L] <= z$bands$pointwise[,1L]))
    expect_error(.np_conditional_ann_inference(b,x,y,grid,59L,.05,cdf),"interior unscaled")
    b <- bw(y~x,data=d,bws=c(225L,17L),bandwidth.compute=FALSE,
      bwtype=type,regtype="lc",cykerbound="fixed",cykerlb=1,cykerub=5)
    expect_error(.np_conditional_ann_inference(b,x,y,grid,59L,.05,cdf,block.selection=sel),"interior unscaled")
  }
})
