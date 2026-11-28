test_that("adaptive beta response uses the fitted PDF and integrated-CDF orientations", {
  y <- c(.11,.19,.32,.51,.79,.91)
  x <- c(-.89,-.66,-.21,.37,.85,1.32)
  grid <- data.frame(x=c(-.2,0,.5),y=c(0,.25,1))
  d <- data.frame(x=x,y=3+5*y);g <- grid;g$y<-3+5*g$y
  b <- npcdistbw(y~x,data=d,bwtype="adaptive_nn",cykertype="beta",cykerbound="fixed",
                 cykerlb=3,cykerub=8,bws=c(4L,4L),bandwidth.compute=FALSE)
  # Check deterministic layers against an independent repeated-frame calculation;
  # small bootstrap samples can have a genuinely undefined predictor radius.
  val <- function(cdf) {
    p <- list(x=x,y=y,ox=order(x),oy=order(y),gx=grid$x,gy=grid$y,index=cbind(1:3,1:3),
              rank=c(4L,4L),cdf=cdf,kernel="beta",physical.span=5)
    donor <- .np_conditional_ann_donors(p,rep.int(1L,6L))
    fit <- .np_conditional_ann_layer(p,donor,1)
    ref <- vapply(1:3,function(j){
      w <- dnorm((grid$x[j]-x)/donor$rx)/donor$rx; t <- grid$y[j]; h <- donor$ry
      f <- if(cdf)pbeta(t,1+y/h^2,1+(1-y)/h^2)else dbeta(y,1+t/h^2,1+(1-t)/h^2)/5
      sum(w*f)/sum(w)
    },numeric(1))
    expect_equal(fit,ref,tolerance=1e-13)
    if (cdf) expect_equal(fit[c(1,3)],c(0,1),tolerance=1e-14)
  }
  expect_true(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE))
  val(TRUE);val(FALSE)
})
