test_that("ordered fixed beta intervals use the fitted density and signed CDF in physical units", {
  x <- seq(2.04,5.97,length.out=98)
  y <- 2+3*plogis(sin(seq_along(x))+.35*(x-4))
  g <- data.frame(x=c(2.5,3.8,4.3,5.4),y=c(2.4,median(y),4.1,4.8))
  law <- list(law="fixed",length=3L)
  for (cdf in c(TRUE,FALSE)) {
    fitbw <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    b <- fitbw(xdat=data.frame(x),ydat=data.frame(y),regtype="lc",bwtype="fixed",
      bws=c(.44,.62),bandwidth.compute=FALSE,cxkertype="beta",cykertype="beta",
      cxkerbound="fixed",cykerbound="fixed",cxkerlb=2,cxkerub=6,cykerlb=2,cykerub=5)
    expect_true(.np_conditional_control(np_conditional_bias_control("block-reference"),b,cdf,
      "bootstrap","bias-corrected","default","fixed",FALSE,FALSE,FALSE))
    z <- .np_with_seed(82L,.np_conditional_time_reference(b,x,y,g,99L,.05,"all",law,cdf))
    native <- fitted(fit(bws=b,txdat=data.frame(x),tydat=data.frame(y),exdat=g["x"],eydat=g["y"]))
    expect_equal(z$original,as.numeric(native),tolerance=1e-8)
    expect_true(all(is.finite(z$bands$simultaneous)))
    expect_true(all(z$bands$simultaneous[,1]<=z$bands$pointwise[,1]))
    expect_true(all(z$bands$simultaneous[,2]>=z$bands$pointwise[,2]))
  }
})

test_that("fixed ordered beta response bands preserve radial predictor support", {
  d <- data.frame(x=seq(-.94,.89,length.out=83L))
  d$y <- 2 + plogis(sin(2.4*d$x) + cos(seq_len(nrow(d))))
  grid <- expand.grid(x=c(-.8,-.2,.68),y=c(2.2,2.6,2.8))
  ctrl <- np_conditional_bias_control("block-reference")
  for (cdf in c(TRUE,FALSE)) for (kernel in c("gaussian","epanechnikov","uniform")) {
    make <- if (cdf) npcdistbw else npcdensbw
    args <- list(formula=y~x,data=d,bws=c(.3,.32),bandwidth.compute=FALSE,
                 cxkertype=kernel,cykertype="beta",cykerbound="fixed",cykerlb=2,cykerub=3)
    whole <- do.call(make,args)
    bounded <- do.call(make,c(args,list(cxkerbound="range")))
    choose <- function(bw,law) .np_conditional_control(ctrl,bw,cdf,"bootstrap",
        "bias-corrected","asymmetric-sd",law,FALSE,FALSE,FALSE)
    for (law in c("fixed","geom")) {
      expect_true(choose(bounded,law))
      sel <- .np_udist_bc_block_request(d["x"],law,4L)
      bands <- function(bw) .np_with_seed(75L,.np_conditional_time_reference(
          bw,d$x,d$y,grid,59L,.05,"all",sel,cdf,"asymmetric-sd"))
      expect_identical(bands(bounded),bands(whole))
    }
    expect_error(choose(bounded,"inid"),"block-reference requires")
    nearest <- args
    nearest$bws <- c(17,23)
    nearest$bwtype <- "adaptive_nn"
    nearest$cxkerbound <- "range"
    expect_error(choose(do.call(make,nearest),"geom"),"block-reference requires")
  }
})
