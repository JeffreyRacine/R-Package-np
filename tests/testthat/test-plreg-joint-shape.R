test_that("joint shape restrictions reproduce the weighted public fit", {
 set.seed(71413);n<-38L
 d<-data.frame(z=sort(runif(n)),x=rnorm(n));d$y<-.4*d$x+2*d$z+sin(9*d$z)+rnorm(n,sd=.12)
 b<-npplregbw(y~x|z,data=d,bws=.2,regtype="ll",bandwidth.compute=FALSE,plmethod="joint.cv")
 fit<-npplreg(b);grid<-seq(.08,.92,length.out=8L)
 for(type in c("inactive","active","derivative")){
  args<-switch(type,inactive=list(lower=-100),active=list(constraint="nondecreasing"),derivative=list(bounds=list(list(s=1L,lower=0))))
  sc<-do.call(npshape,c(list(object=fit,at="grid",grid=grid),args))
  wt<-weights(sc); f<-npplreg(b,tydat=d$y*wt)
  stopifnot(length(wt)==n,max(abs(fitted(sc)-fitted(f)))<1e-7,
            abs(coef(sc)-coef(f))<1e-8,max(abs(residuals(sc)-(d$y-fitted(f))))<1e-7)
  expected<-predict(f,newdata=d[1:8,]); stopifnot(max(abs(expected-predict(sc,newdata=d[1:8,])))<1e-7)
  g<-predict(sc,component=TRUE,grid=grid)
  if(type=="inactive")stopifnot(max(abs(wt-1))<1e-8)
  if(type=="active")stopifnot(all(diff(g)> -1e-7))
  if(type=="derivative"){
    deriv<-predict(sc,component=TRUE,grid=grid,gradient.order=1L)
    step<-1e-5
    a<-predict(f,type="g",ezdat=data.frame(z=grid+step));b0<-predict(f,type="g",ezdat=data.frame(z=grid-step))
    stopifnot(max(abs(deriv-(a-b0)/(2*step)))<2e-5,min(deriv)> -1e-7)
  }
  if (type == "active") {
    expect_error(stats::update(sc), "constrained")
    expect_error(stats::update(sc$bws, evaluate = FALSE), "constrained")
  }
  expect_true(all(is.finite(wt)))
 }
})
