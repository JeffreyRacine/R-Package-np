test_that("ordered beta response CDFs distinguish known endpoints from fitted sample extrema", {
  d <- data.frame(x=seq(-1,1,length.out=104))
  d$y <- 2+3*plogis(cos(seq_len(nrow(d))*.97)+sin(2*d$x))
  targets <- data.frame(x=c(0,0,.2,.5),y=c(2,5,3.55,4.91))
  selection <- list(law="fixed",length=4L)
  for(type in c("generalized_nn","adaptive_nn")) {
    b <- npcdistbw(y~x,data=d,bwtype=type,bws=c(28L,24L),bandwidth.compute=FALSE,
                   cykertype="beta",cykerbound="fixed",cykerlb=2,cykerub=5)
    z <- .np_with_seed(914L,.np_conditional_ann_inference(b,d$x,d$y,targets,79L,.05,TRUE,
                                   block.selection=selection,paired.sd=TRUE))
    native <- fitted(npcdist(bws=b,txdat=d["x"],tydat=d["y"],exdat=targets["x"],eydat=targets["y"]))
    expect_equal(z$original,as.numeric(native),tolerance=2e-8)
    expect_identical(z$structural.endpoints,1:2)
    expect_identical(z$grid,targets)
    expect_true(all(z$se[1:2]==0))
    r <- npcdistbw(y~x,data=d,bwtype=type,bws=c(28L,24L),bandwidth.compute=FALSE,
                   cykertype="beta",cykerbound="range")
    g <- data.frame(x=c(0,0),y=range(d$y))
    ans <- .np_with_seed(811L,.np_conditional_ann_inference(r,d$x,d$y,g,79L,.05,TRUE,block.selection=selection))
    expect_length(ans$structural.endpoints,0L)
    expect_gt(ans$bands$pointwise[1L,2L],0)
    expect_lt(ans$bands$pointwise[2L,1L],1)
  }
})
