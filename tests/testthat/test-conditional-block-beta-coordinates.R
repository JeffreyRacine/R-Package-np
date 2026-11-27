test_that("ordered beta conditioning references are invariant to units of X", {
  u <- c(.125,.25,.5,.75,.875)
  x <- seq(1/128,127/128,length.out=64)
  y <- sin(4*x) + x/3
  g <- expand.grid(x=u,y=c(.2,.5,1))
  sel <- .np_udist_bc_block_request(data.frame(x),"geom",4L)
  for (cdf in c(FALSE,TRUE)) for (generalized in c(FALSE,TRUE)) {
    reference <- function(lo,span) {
      physical <- g
      physical$x <- lo + span*g$x
      plan <- list(x=x,y=y,gx=u,index=cbind(match(g$x,u),match(g$y,unique(g$y))),
                   cdf=cdf,rank=c(20L,17L),conditioning.kernel="beta")
      .np_conditional_nn_time_reference(plan,physical,sel,.05,.05/nrow(g),TRUE,generalized)
    }
    expect_identical(reference(-3,8),reference(0,1))
  }
})

test_that("beta conditioning is restricted to the qualified block-band response and support", {
  x <- seq(.02,.98,length.out=80)
  d <- data.frame(x,y=sin(4*x)+x)
  choose <- function(type, ykernel, support) {
    b <- npcdistbw(y~x,data=d,regtype="lc",bwtype=type,cxkertype="beta",
      cxkerbound=support,cxkerlb=if(support=="fixed")0,cxkerub=if(support=="fixed")1,
      cykertype=ykernel,bws=if(type=="fixed")c(.2,.1)else c(14L,18L),bandwidth.compute=FALSE)
    .np_conditional_control(np_conditional_bias_control("block-reference"),b,TRUE,
      "bootstrap","bias-corrected","default","fixed",FALSE,FALSE,FALSE)
  }
  for (type in c("adaptive_nn","generalized_nn"))
    expect_true(choose(type,"gaussian","fixed"))
  expect_true(choose("generalized_nn","uniform","fixed"))
  expect_true(choose("adaptive_nn","gaussian","range"))
  expect_true(choose("fixed","gaussian","fixed"))
})

test_that("fixed ordered beta conditioning uses the fitted support for radial responses", {
  d <- data.frame(x=seq(2.1,4.8,length.out=80L))
  d$y <- sin(d$x) + cos(seq_len(nrow(d)))
  grid <- expand.grid(x=c(2.3,3.8),y=c(-.2,.2))
  control <- np_conditional_bias_control("block-reference")
  for (cdf in c(FALSE,TRUE)) for (kernel in c("gaussian","epanechnikov","uniform")) {
    ctor <- if (cdf) npcdistbw else npcdensbw
    args <- list(formula=y~x,data=d,bws=c(.32,.36),bandwidth.compute=FALSE,
                 cxkertype="beta",cykertype=kernel)
    b <- do.call(ctor,c(args,list(cxkerbound="range")))
    fixed <- do.call(ctor,c(args,list(cxkerbound="fixed",cxkerlb=b$cxkerlb,cxkerub=b$cxkerub)))
    admit <- function(bw,law,cal) .np_conditional_control(control,bw,cdf,"bootstrap",
      "bias-corrected",cal,law,FALSE,FALSE,FALSE)
    expect_error(admit(b,"inid","default"),"block-reference")
    for (law in c("fixed","geom")) {
      sel <- .np_udist_bc_block_request(d["x"],law,4L)
      for (cal in c("default","symmetric-sd","asymmetric-sd")) expect_true(admit(b,law,cal))
      interval <- function(bw) .np_with_seed(56L,.np_conditional_time_reference(
        bw,d$x,d$y,grid,59L,.05,"all",sel,cdf,"asymmetric-sd"))
      expect_identical(interval(b),interval(fixed))
    }
  }
})

test_that("fixed beta conditioning respects bounded radial response faces", {
  d <- data.frame(x=seq(.02,.98,length.out=83L))
  d$y <- .2+.5*plogis(sin(4*d$x)+cos(seq_len(nrow(d))))
  grid <- expand.grid(x=c(.1,.45,.89),y=c(0,.36,.62,1))
  ctrl <- np_conditional_bias_control("block-reference")
  for (cdf in c(TRUE,FALSE)) for (kernel in c("gaussian","epanechnikov","uniform")) {
    make <- if (cdf) npcdistbw else npcdensbw
    args <- list(formula=y~x,data=d,bws=c(.28,.31),bandwidth.compute=FALSE,
        cxkertype="beta",cxkerbound="range",cykertype=kernel,cykerbound="fixed",cykerlb=0,cykerub=1)
    bw <- do.call(make,args)
    admit <- function(b,l) .np_conditional_control(ctrl,b,cdf,"bootstrap","bias-corrected","default",l,FALSE,FALSE,FALSE)
    for (l in c("fixed","geom")) expect_true(admit(bw,l))
    sel <- .np_udist_bc_block_request(d["x"],"geom",4L)
    z <- .np_with_seed(374L,.np_conditional_time_reference(bw,d$x,d$y,grid,79L,.05,"all",sel,cdf))
    fit <- if (cdf) npcdist else npcdens
    native <- fitted(fit(bws=bw,txdat=d["x"],tydat=d["y"],exdat=grid["x"],eydat=grid["y"]))
    expect_equal(z$original,as.numeric(native),tolerance=2e-8)
    if (cdf) {
      faces <- grid$y %in% c(0,1)
      for (v in z$bands) {
        expect_equal(as.numeric(v[faces,1]),grid$y[faces])
        expect_equal(as.numeric(v[faces,2]),grid$y[faces])
      }
    }
    args$bwtype <- "generalized_nn"
    args$bws <- c(17L,23L)
    nearest <- do.call(make,args)
    expect_true(admit(nearest,"geom"))
    expect_error(admit(nearest,"inid"),"block-reference")
    args$bwtype <- "adaptive_nn"
    expect_true(admit(do.call(make,args),"fixed"))
  }
})
