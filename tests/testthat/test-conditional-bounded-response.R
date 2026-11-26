test_that("bounded conditional CDF layers reproduce independently truncated donor probabilities", {
  y <- c(.02,.11,.3,.6,.89);x <- c(-.8,-.45,-.1,.3,.68)
  gx <- c(-.38,.39);gy <- c(0,.37,.81,1)
  g <- expand.grid(ix=1:2,iy=1:4)
  h <- c(.33,.22)
  for (kernel in c("gaussian","epanechnikov","uniform")){
    P <- switch(kernel,gaussian=pnorm,epanechnikov=function(u){v<-pmin(1,pmax(-1,u/sqrt(5)));.5+.75*v-.25*v^3},uniform=function(u)pmax(0,pmin(1,.5+u/2)))
    z <- .np_conditional_bounded_layer(x,y,gx,gy,g$ix,g$iy,h,c(0,1),kernel)
    expected <- vapply(seq_len(nrow(g)),function(j){
      w <- dnorm((gx[g$ix[j]]-x)/h[1]);w<-w/sum(w)
      py <- (P((gy[g$iy[j]]-y)/h[2])-P(-y/h[2]))/(P((1-y)/h[2])-P(-y/h[2]))
      sum(w*py)
    },0)
    expect_equal(z$mean,expected,tolerance=2e-13)
    expect_equal(colSums(z$factor),numeric(nrow(g)),tolerance=1e-13)
    expect_true(all(z$factor[,g$iy%in%c(1L,4L)]==0))
  }
})
test_that("known bounded probabilities and frozen empirical extrema have different intervals", {
  d<-data.frame(x=seq(.01,.99,length.out=55L),y=seq(.01,.99,length.out=55L))
  grid<-data.frame(x=c(.45,.55),y=range(d$y))
  a<-list(formula=y~x,data=d,bws=c(.16,.21),bandwidth.compute=FALSE,cykertype="epanechnikov")
  for(mode in c("range","fixed")){
    aa<-a;aa$cykerbound<-mode
    if(mode=="fixed"){aa$cykerlb<-min(d$y);aa$cykerub<-max(d$y)}
    b<-do.call(npcdistbw,aa)
    ctl<-np_conditional_bias_control("bounded-response")
    expect_true(.np_conditional_control(ctl,b,TRUE,"asymptotic","bias-corrected","default","inid",FALSE,FALSE,FALSE))
    expect_error(.np_conditional_control(ctl,b,TRUE,"bootstrap","bias-corrected","default","geom",FALSE,FALSE,FALSE),"bounded-response")
    a0<-.np_conditional_bounded_response(b,d$x,d$y,grid,199L,.05,"pointwise","asymptotic")
    v<-a0$bands$pointwise
    if(mode=="range")expect_true(all(v[,2]>v[,1]))else expect_equal(unname(v),cbind(c(0,1),c(0,1)))
    expect_identical(a0$B,0L)
  }
})

