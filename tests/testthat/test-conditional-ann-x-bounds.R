test_that("adaptive bounded conditioning divides by each repeated donor's kernel mass", {
  x <- c(.02,.08,.19,.44,.52,.77,.96)
  y <- c(-.7,.15,-.31,.4,.85,-.18,.91)
  plan <- list(x=x,y=y,ox=order(x),oy=order(y),gx=c(.04,.88),gy=c(-.25,.61),
               rank=c(3L,3L),conditioning.bounds=c(0,1),conditioning.kernel="gaussian",
               kernel="gaussian",cdf=TRUE,index=cbind(1:2,1:2))
  counts <- c(2L,1L,1L,0L,1L,0L,2L)
  donors <- .np_conditional_ann_donors(plan,counts)
  expanded.x <- rep.int(x,counts)
  expanded.y <- rep.int(y,counts)
  radius <- function(v) vapply(v,function(t)sort(abs(v-t))[4L],0)
  for(scale in c(1,sqrt(2))) {
    hx <- radius(expanded.x)*scale
    hy <- radius(expanded.y)*scale
    mass <- stats::pnorm(1,expanded.x,hx)-stats::pnorm(0,expanded.x,hx)
    value <- vapply(1:2,function(i) {
      w <- stats::dnorm(plan$gx[i],expanded.x,hx)/mass
      sum(w*stats::pnorm(plan$gy[i],expanded.y,hy))/sum(w)
    },0)
    expect_equal(.np_conditional_ann_layer(plan,donors,scale),value,tolerance=1e-13)
    open <- plan
    open$conditioning.bounds <- NULL
    expect_gt(max(abs(value-.np_conditional_ann_layer(open,donors,scale))),1e-4)
  }
})
