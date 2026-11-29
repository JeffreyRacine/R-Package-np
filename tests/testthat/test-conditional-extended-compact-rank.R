test_that("ordered compact conditioning uses the fitted extended radius on the observed range", {
  d <- data.frame(x=seq(-.9,.9,length.out=75L))
  d$y <- sin(4*d$x)+.13*cos(seq_len(nrow(d)))
  target <- expand.grid(x=c(-.8,.45),y=c(-.4,.5))
  sel <- list(law="fixed",length=3L)
  for (type in c("adaptive_nn","generalized_nn")) for (cdf in c(TRUE,FALSE)) {
    choose <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    bw <- choose(y~x,data=d,bws=c(12,132),bwtype=type,bandwidth.compute=FALSE,
                 cxkertype=if (cdf) "uniform" else "epanechnikov")
    call <- function(g) .np_conditional_ann_inference(bw,d$x,d$y,g,79L,.05,cdf,block.selection=sel)
    result <- .np_with_seed(651L,call(target))
    actual <- fitted(fit(bws=bw,txdat=d["x"],tydat=d["y"],exdat=target["x"],eydat=target["y"]))
    expect_equal(result$original,as.numeric(actual),tolerance=1e-8)
    expect_error(call(data.frame(x=1,y=0)),"observed conditioning range")
    expect_error(.np_conditional_ann_inference(bw,d$x,d$y,target,79L,.05,cdf),"interior unscaled")
  }
})

test_that("bounded radial responses preserve the extended conditioning radius", {
  d <- data.frame(x=seq(-.9,.9,length.out=75L))
  d$y <- sin(4*d$x)+.13*cos(seq_len(nrow(d)))
  target <- expand.grid(x=c(-.8,.45),y=c(-.4,.5))
  sel <- list(law="geom",length=3L)
  for (type in c("adaptive_nn","generalized_nn")) for (cdf in c(TRUE,FALSE)) {
    ctor <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    build <- function(counts) ctor(y~x,data=d,bws=counts,bwtype=type,bandwidth.compute=FALSE,
      cxkertype=if (cdf) "uniform" else "epanechnikov",cykertype="uniform",cykerbound="range")
    bw <- build(c(12,132))
    run <- function(b,g) .np_conditional_ann_inference(b,d$x,d$y,g,79L,.05,cdf,block.selection=sel)
    z <- .np_with_seed(651L,run(bw,target))
    actual <- fitted(fit(bws=bw,txdat=d["x"],tydat=d["y"],exdat=target["x"],eydat=target["y"]))
    expect_equal(z$original,as.numeric(actual),tolerance=1e-8)
    expect_error(run(bw,data.frame(x=1,y=0)),"observed conditioning range")
    expect_error(run(build(c(132,132)),target),"interior unscaled")
  }
})
