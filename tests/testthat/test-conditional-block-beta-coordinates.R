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
  expect_error(choose("generalized_nn","uniform","fixed"),"block-reference requires")
  expect_error(choose("adaptive_nn","gaussian","range"),"block-reference requires")
  expect_error(choose("fixed","gaussian","fixed"),"block-reference requires")
})
