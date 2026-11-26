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
