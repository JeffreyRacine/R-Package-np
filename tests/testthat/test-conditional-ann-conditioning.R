test_that("the adaptive conditioning kernel attaches its radius to each donor", {
  x <- c(.05,.17,.36,.58,.69,.87,.96)
  y <- c(-.3,1.1,.42,-.7,.9,.26,-.2)
  g <- c(.26,.74)
  p <- list(x=x,y=y,ox=order(x),oy=order(y),gx=g,gy=c(-.4,.6),
            rank=c(3L,3L),kernel="gaussian",cdf=TRUE,physical.span=1,
            index=as.matrix(expand.grid(ix=1:2,iy=1:2)))
  ct <- c(0L,2L,1L,1L,1L,0L,2L)
  d <- .np_conditional_ann_donors(p,ct)
  xx <- rep(x,ct); yy <- rep(y,ct)
  rx <- vapply(xx,function(q)sort(abs(xx-q))[4L],0)
  ry <- vapply(yy,function(q)sort(abs(yy-q))[4L],0)
  H <- vapply(p$gy,function(t)pnorm((t-yy)/ry),numeric(length(yy)))
  for (kernel in c("beta","epanechnikov","uniform")) {
    p$conditioning.kernel <- kernel
    weight <- vapply(g,function(q) switch(kernel,
      beta=dbeta(xx,1+q/rx^2,1+(1-q)/rx^2),
      epanechnikov=.75/sqrt(5)*pmax(0,1-((xx-q)/rx)^2/5)/rx,
      uniform=.5*(abs(xx-q)<rx)/rx),numeric(length(xx)))
    ref <- crossprod(sweep(weight,2,colSums(weight),"/"),H)
    expect_equal(.np_conditional_ann_layer(p,d,1),drop(ref[p$index]),tolerance=1e-12)
  }
})

