test_that("bounded density moments use distinct query and donor normalizations", {
  for(bounds in list(c(0,1),c(0,Inf),c(-Inf,1))){
    y <- c(.06,.55,.9); t <- .15; h <- .27
    mass <- function(a,s) pnorm((bounds[2L]-a)/s)-pnorm((bounds[1L]-a)/s)
    m <- .np_conditional_trunc_density_moments(t,y,h,bounds,mass(y,h))
    ref <- vapply(y,function(v){
      # Integrate on donor-standardized coordinates at fixed finite cutoffs.
      w <- function(u) dnorm(u)/mass(v,h)
      f <- function(u) dnorm(t,v+h*u,h/sqrt(2))/mass(t,h/sqrt(2))
      g <- function(u) dnorm(t,v+h*u,h)/mass(t,h)
      integ <- function(fun) integrate(function(u)fun(u)*w(u),
        max(-12,(bounds[1L]-v)/h),min(12,(bounds[2L]-v)/h),rel.tol=1e-11)$value
      a <- integ(f); b <- integ(g)
      c(a,b,integ(function(u)(f(u)-a)^2),integ(function(u)(g(u)-b)^2),integ(function(u)(f(u)-a)*(g(u)-b)))
    },numeric(5L))
    expect_equal(t(do.call(cbind,unname(m))),ref,tolerance=5e-11,ignore_attr=TRUE)
  }
})
test_that("known-response pointwise conditional densities retain the fitted units and scope", {
 i <- seq_len(83L);d <- data.frame(x=.5+.45*sin(.37*i),y=.51+.48*cos(.23*i))
 b <- function(dd,scale=1,side=c(0,1)) npcdensbw(y~x,data=dd,bws=c(scale*.17,.12),
   cxkerbound="fixed",cxkerlb=0,cxkerub=1,cykerbound="fixed",cykerlb=side[1L],cykerub=side[2L],bandwidth.compute=FALSE)
 run <- function(model,band="pointwise",interval="normal-sd") plot(model,errors="asymptotic",center="bias-corrected",
   band=band,interval=interval,bias.control=np_conditional_bias_control("smoothed-density"),
   neval=4L,xtrim=.1,ytrim=.1,output="data")
 for(side in list(c(0,1),c(-Inf,1),c(0,Inf))){
   bw<-b(d,side=side);p<-run(bw);v<-as.data.frame(p)
   native<-fitted(npcdens(bws=bw,txdat=d["x"],tydat=d["y"],exdat=data.frame(x=v$eval_1),eydat=data.frame(y=v$eval_2)))
   expect_equal(v$estimate,native,tolerance=5e-10)
   expect_equal(v$lower,v$bias_corrected-qnorm(.975)*v$std_error,tolerance=2e-12)
   expect_equal(v$upper,v$bias_corrected+qnorm(.975)*v$std_error,tolerance=2e-12)
   dd<-transform(d,y=3*y+4);w<-as.data.frame(run(b(dd,3,3*side+4)))
   expect_equal(3*w$bias_corrected,v$bias_corrected,tolerance=1e-11)
   expect_equal(3*w$std_error,v$std_error,tolerance=1e-11)
   for(s in c("simultaneous","bonferroni","all"))expect_error(run(bw,s,"symmetric-sd"),"asymptotic pointwise")
 }
})
