test_that("radial generalized conditioning bounds preserve the local-constant pairs ratios", {
  x <- seq(.05,.95,length.out=51)
  d <- data.frame(x=x, y=sin(8*x)+x)
  for (family in c("npcdensbw","npcdistbw")) {
    make <- get(family)
    make.bw <- function(type, bounded) {
      args <- list(formula=y~x,data=d,regtype="lc",bws=c(13L,16L),
                   cxkertype="epanechnikov",bwtype=type,bandwidth.compute=FALSE)
      if (bounded) args <- c(args,list(cxkerbound="fixed",cxkerlb=0,cxkerub=1))
      do.call(make,args)
    }
    bounded <- make.bw("generalized_nn",TRUE)
    admit <- function(b,cal="default") .np_conditional_ann_admit(b,"bootstrap","inid",
      cal,FALSE,FALSE,FALSE,cdf=family=="npcdistbw")
    expect_true(admit(bounded))
    expect_error(admit(make.bw("adaptive_nn",TRUE)),"nearest-pairs")
    expect_error(admit(bounded,"symmetric-sd"),"nearest-pairs")
    eval <- function(b,grid) .np_with_seed(218L,.np_conditional_ann_inference(b,d$x,d$y,
      grid,39L,.05,family=="npcdistbw"))
    g <- data.frame(x=c(.08,.5,.91),y=c(-.25,.3,.7))
    z <- eval(bounded,g)
    base <- eval(make.bw("generalized_nn",FALSE),g)
    expect_identical(z$bands,base$bands)
    expect_identical(z$center,base$center)
    expect_match(z$conditioning,"normalization cancels")
    g$x[1L] <- -.1
    expect_error(eval(bounded,g),"fitted support")
  }
})
