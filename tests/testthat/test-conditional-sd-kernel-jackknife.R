test_that("conditional nearest-jackknife uses the fitted compact or beta predictor for each deletion", {
  x <- 2+sort(plogis(seq(-3.53,3.51,length.out=67L)))
  y <- -2+5*plogis(sin(11*x)+cos(17*x))
  d <- data.frame(x,y)
  g <- data.frame(x=c(2.15,2.47,2.83), y=c(-.8,.5,1.8))
  for (type in c("adaptive_nn","generalized_nn")) for (kernel in c("uniform","beta")) {
    b <- npcdistbw(y~x,data=d,bwtype=type,bws=c(14L,16L),bandwidth.compute=FALSE,
      cxkertype=kernel,cxkerbound="fixed",cxkerlb=2,cxkerub=3,
      cykertype="epanechnikov")
    control <- np_conditional_bias_control("nearest-jackknife")
    expect_true(.np_conditional_control(control,b,TRUE,"asymptotic","bias-corrected",
      "default","",FALSE,FALSE,FALSE))
    full <- .np_conditional_ann_inference(b,x,y,g,59L,.05,TRUE,gaussian=TRUE,band="pointwise")
    leave <- vapply(seq_along(x),function(i) {
      fit <- function(scale) {
        xx <- x[-i]; yy <- y[-i]
        distance <- abs(outer(xx,g$x,"-"))
        nr <- function(v,t,k) vapply(t,function(z)sort(abs(v-z))[k],0)
        adaptive <- type=="adaptive_nn"
        hx <- scale*if(adaptive)nr(xx,xx,17L)else nr(xx,g$x,16L)
        hy <- scale*if(adaptive)nr(yy,yy,15L)else nr(yy,g$y,14L)
        hx <- matrix(hx,length(xx),nrow(g),byrow=!adaptive)
        hy <- matrix(hy,length(xx),nrow(g),byrow=!adaptive)
        if(kernel=="beta") {
          at <- matrix(g$x-2,length(xx),nrow(g),byrow=TRUE)
          W <- dbeta(xx-2,1+at/hx^2,1+(1-at)/hx^2)
        } else {
          W <- .5*(distance<hx)/hx
          if(adaptive) W <- W/((pmin(3,xx+hx)-pmax(2,xx-hx))/(2*hx))
        }
        z <- -outer(yy,g$y,"-")/(sqrt(5)*hy)
        v <- pmax(z*0-1,pmin(z*0+1,z))
        colSums(W*(.5+.25*v*(3-v^2)))/colSums(W)
      }
      2*fit(1)-fit(sqrt(2))
    },numeric(nrow(g)))
    expect_equal(full$se,sqrt((length(x)-1)/length(x)*rowSums((leave-rowMeans(leave))^2)),tolerance=1e-10)
    expect_identical(full$B,0L)
    expect_error(.np_conditional_control(control,b,TRUE,"bootstrap","bias-corrected","default","inid",FALSE,FALSE,FALSE),"nearest-jackknife")
  }
})
