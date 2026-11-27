test_that("log-distance smoothing uses the fitted physical operator on each donor", {
  log.x <- log(c(.12,.45,.9,1.6,3.2))
  t <- .72
  h <- .27
  b <- .36
  rule <- .np_udens_q6_rule(12L)
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    r <- switch(kernel,gaussian=Inf,epanechnikov=sqrt(5),uniform=1)
    pdf <- switch(kernel,gaussian=dnorm,epanechnikov=function(z) .75/r*pmax(0,1-(z/r)^2),
                  uniform=function(z) .5*(abs(z)<1))
    area <- integrate(pdf,-min(t/h,r),r)$value
    gold <- vapply(log.x,function(a) {
      lim <- if (is.infinite(r)) c(-10,10) else pmin(10,pmax(-10,(log(pmax(0,t+c(-r,r)*h))-a)/b))
      if (lim[1]>=lim[2]) return(0.)
      integrate(function(z) dnorm(z)*pdf((t-exp(a+b*z))/h)/(h*area),
                lim[1],lim[2],rel.tol=1e-10,abs.tol=1e-12)$value
    },0.)
    actual <- .np_udens_log_convolution(log.x,b,t,h,kernel,rule)
    expect_equal(actual,gold,tolerance=1e-9)
    expect_equal(.np_udens_log_convolution(log.x+log(13),b,13*t,13*h,kernel,rule)*13,
                 actual,tolerance=1e-10)
  }
})

test_that("the transformed-pilot bands retain the displayed center and the original normal interval",{
  i <- seq_len(81L)
  x <- exp(sin(i*.55)+.34*cos(i*.23))
  make <- function(values,k,lower,upper)
    npudensbw(dat=data.frame(x=values),bws=.29,bandwidth.compute=FALSE,
              ckertype=k,ckerbound="fixed",ckerlb=lower,ckerub=upper)
  C <- np_udens_bias_control("transformed-pilot")
  expect_identical(np_udens_bias_control("l"),np_udens_bias_control("legacy"))
  draw <- function(b,v,control,scope="all",trim=.1){
    z <- list(x=b,xdat=data.frame(x=v),errors="asymptotic",interval="symmetric-sd",band=scope,
              center="bias-corrected",bias.control=control,neval=5L,xtrim=trim,random.seed=419L,output="data")
    if(scope %in% c("simultaneous","all"))z$gaussian.draws <- 95L
    suppressWarnings(do.call(plot,z))
  }
  for(k in c("gaussian","epanechnikov","uniform")){
    bw <- make(x,k,0,Inf)
    pd <- draw(bw,x,C)
    ref <- as.data.frame(draw(bw,x,np_udens_bias_control("pilot-range")),band="pointwise")
    point <- as.data.frame(pd,band="pointwise");sim <- as.data.frame(pd,band="simultaneous")
    bon <- as.data.frame(pd,band="bonferroni")
    expect_equal(point$bias_corrected,ref$bias_corrected,tolerance=1e-12)
    expect_equal(point$std_error,ref$std_error,tolerance=1e-12)
    expect_true(all(point$upper-point$bias_corrected+1e-14 >= qnorm(.975)*point$std_error))
    expect_true(all(sim$lower<=point$lower & sim$upper>=point$upper))
    expect_true(all(bon$lower<=sim$lower & bon$upper>=sim$upper))
    expect_identical(as.data.frame(draw(bw,x,C,"pointwise"))$upper,point$upper)
    expect_identical(as.data.frame(draw(bw,x,C,"bonferroni"))$lower,bon$lower)
    flip <- as.data.frame(draw(make(-x,k,-Inf,0),-x,C),band="simultaneous")
    expect_equal(rev(flip$upper),sim$upper,tolerance=1e-10)
    expect_equal(rev(flip$lower),sim$lower,tolerance=1e-10)
  }
  expect_error(draw(make(x,"gaussian",0,Inf),x,C,trim=0),"deciles")
  expect_error(draw(make(x,"gaussian",0,5),x,C),"half-line")
})
