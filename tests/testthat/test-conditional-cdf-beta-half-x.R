test_that("conditional beta CDF pointwise normal intervals use the specified half-line", {
  t <- seq(0.05, 2.05, length.out=61L)
  d <- data.frame(x=t, y=4 + 3*plogis(cos(5*t)+sin(19*t)))
  fit <- function(domain, scale=1, response="fixed") {
    dat <- d
    if (domain=="upper") dat$x <- -d$x
    args <- list(formula=y~x, data=dat, bws=scale*c(.44,.52),
                 bandwidth.compute=FALSE, cykertype="beta", cykerbound=response,
                 cxkerbound=if(domain=="range") "range" else "fixed")
    if (response=="fixed") {args$cykerlb<-4; args$cykerub<-7}
    if (domain!="range") {args$cxkerlb<-if(domain=="upper") -Inf else 0; args$cxkerub<-if(domain=="upper")0 else Inf}
    do.call(npcdistbw,args)
  }
  draw <- function(b,method="asymptotic",sc="pointwise") {
    args <- list(x=b,errors=method,center="bias-corrected",band=sc,interval=if(method=="bootstrap")"reference-pairs"else"normal-sd",
                 bias.control=np_conditional_bias_control("smoothed-variance"),xtrim=.1,ytrim=.1,neval=5L,output="data")
    if(method=="bootstrap") args<-c(args,list(bootstrap="inid",B=99L,random.seed=803L))
    as.data.frame(suppressWarnings(do.call(plot,args)))
  }
  L<-draw(fit("lower")); U<-draw(fit("upper"))
  ord<-order(-U$eval_1,U$eval_2); l<-order(L$eval_1,L$eval_2)
  expect_equal(L$std_error[l],U$std_error[ord],tolerance=5e-10)
  expect_equal(L$lower[l],U$lower[ord],tolerance=5e-10)
  expect_equal(L$upper-L$bias_corrected,qnorm(.975)*L$std_error,tolerance=1e-11)
  native<-function(scale) fitted(npcdist(bws=fit("lower",scale),txdat=d["x"],tydat=d["y"],exdat=data.frame(x=L$eval_1),eydat=data.frame(y=L$eval_2)))
  expect_equal(L$estimate,native(1),ignore_attr=TRUE,tolerance=5e-10)
  expect_equal(L$bias_corrected,2*native(1)-native(sqrt(2)),ignore_attr=TRUE,tolerance=5e-10)
  expect_error(draw(fit("lower"),"bootstrap","simultaneous"),"known finite beta response")
  expect_error(draw(fit("upper"),"bootstrap","simultaneous"),"known finite beta response")
  expect_error(draw(fit("range")),"smoothed-variance requires")
  expect_error(draw(fit("lower",response="range")),"smoothed-variance requires")
})
