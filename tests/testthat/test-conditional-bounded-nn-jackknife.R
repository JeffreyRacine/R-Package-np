test_that("bounded conditional Gaussian pointwise intervals preserve population face semantics", {
  x <- seq(.02,.98,length.out=79L)
  y <- plogis(sin(13*x)+x/3)
  d <- data.frame(x,y)
  for (type in c("adaptive_nn","generalized_nn")) for (support in c("fixed","range")) {
    a <- list(formula=y~x,data=d,bwtype=type,bws=c(16L,18L),bandwidth.compute=FALSE,
              cxkertype="epanechnikov",cykertype="gaussian",cykerbound=support)
    if (support=="fixed") { a$cykerlb <- 0; a$cykerub <- 1 }
    b <- do.call(npcdistbw,a)
    grid <- data.frame(x=rep(.4,3),y=c(b$cykerlb,median(y),b$cykerub))
    before <- .np_with_seed(832L,{
      state <- .Random.seed
      z <- .np_conditional_ann_inference(b,x,y,grid,99L,.05,TRUE,gaussian=TRUE,band="pointwise")
      list(z=z,same=identical(state,.Random.seed))
    })
    expect_true(before$same)
    expect_identical(before$z$B,0L)
    expect_identical(before$z$law,"gaussian")
    expect_equal(before$z$se[c(1L,3L)],c(0,0))
    at <- before$z$bands$pointwise
    expect_equal(rowMeans(at),before$z$center)
    if (support=="range") expect_gt(at[1L,2L],0)
    else expect_equal(unname(at[c(1L,3L),]),rbind(c(0,0),c(1,1)))
  }
})
