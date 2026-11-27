test_that("ordered nearest beta response distinguishes conditioning support and target", {
  d <- data.frame(x=seq(.1,.9,length.out=64),y=seq(.22,.96,length.out=64))
  control <- np_conditional_bias_control("block-reference")
  for (type in c("adaptive_nn","generalized_nn")) {
    make <- function(xkernel,bound) {
      args <- list(xdat=d["x"],ydat=d["y"],regtype="lc",bwtype=type,
        bws=c(17L,22L),bandwidth.compute=FALSE,cxkertype=xkernel,cxkerbound=bound,
        cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1)
      if (bound=="fixed") {args$cxkerlb <- 0; args$cxkerub <- 1}
      do.call(npcdensbw,args)
    }
    admit <- function(b,cdf) .np_conditional_control(control,b,cdf,"bootstrap",
      "bias-corrected","default","geom",FALSE,FALSE,FALSE)
    for (kernel in c("epanechnikov","uniform")) {
      b <- make(kernel,"none")
      expect_true(admit(b,TRUE))
      expect_true(admit(b,FALSE))
      expect_true(admit(make(kernel,"fixed"),TRUE))
    }
    b <- make("beta","fixed")
    expect_true(admit(b,FALSE))
    expect_true(admit(b,TRUE))
    estimated <- make("beta","range")
    expect_true(admit(estimated,FALSE))
    expect_true(admit(estimated,TRUE))
  }
})

test_that("bounded predictors retain fitted nearest-neighbour ownership for beta responses", {
  d <- data.frame(x=seq(-.96,.94,length.out=85L))
  d$y <- 2+plogis(cos(4*d$x)+sin(seq_len(nrow(d))))
  grid <- expand.grid(x=c(-.7,-.1,.61),y=c(2.2,2.45,2.65))
  control <- np_conditional_bias_control("block-reference")
  for (cdf in c(TRUE,FALSE)) for (type in c("adaptive_nn","generalized_nn")) {
    make <- if (cdf) npcdistbw else npcdensbw
    fit <- if (cdf) npcdist else npcdens
    create <- function(counts) make(y~x,data=d,bws=counts,bwtype=type,bandwidth.compute=FALSE,
        cxkertype="epanechnikov",cxkerbound="fixed",cxkerlb=-1,cxkerub=Inf,cykertype="beta",cykerbound="range")
    bw <- create(c(18L,25L))
    sel <- list(law="geom",length=3L)
    chosen <- function(l) .np_conditional_control(control,bw,cdf,"bootstrap","bias-corrected",
                                                 "symmetric-sd",l,FALSE,FALSE,FALSE)
    expect_true(chosen("geom"))
    expect_error(chosen("inid"),"block-reference")
    calc <- function(b,g) .np_with_seed(278L,.np_conditional_ann_inference(
        b,d$x,d$y,g,79L,.05,cdf,paired.sd=TRUE,block.selection=sel))
    out <- calc(bw,grid)
    actual <- fitted(fit(bws=bw,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"]))
    expect_equal(out$original,as.numeric(actual),tolerance=2e-8)
    expect_error(calc(bw,data.frame(x=-1.2,y=2.55)),"fitted support")
    if (!cdf) expect_error(calc(create(c(4L,25L)),grid),"above five")
  }
})
