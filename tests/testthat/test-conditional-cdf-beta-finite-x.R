test_that("beta CDF pairs bands admit declared finite intervals for both coordinates", {
  i <- seq_len(61L)
  d <- data.frame(x=7+1.3*sin(.31*i), y=4+3*plogis(cos(.51*i)+.5*sin(.31*i)))
  fit <- function(xmode="fixed", ymode="fixed", lower=5) {
    a <- list(formula=y~x,data=d,cykertype="beta",bws=c(.44,.52),bandwidth.compute=FALSE,
              cxkerbound=xmode,cykerbound=ymode)
    if (xmode=="fixed") {a$cxkerlb<-lower; a$cxkerub<-9}
    if (ymode=="fixed") {a$cykerlb<-4; a$cykerub<-7}
    do.call(npcdistbw,a)
  }
  draw <- function(b, sc="simultaneous") {
    a <- list(x=b,center="bias-corrected",bias.control=np_conditional_bias_control("smoothed-variance"),
              xtrim=.1,ytrim=.1,neval=5L,band=sc,output="data")
    if (sc=="simultaneous") a <- c(a,list(errors="bootstrap",bootstrap="inid",interval="reference-pairs",B=199L,random.seed=153L))
    else a <- c(a,list(errors="asymptotic",interval="normal-sd"))
    suppressWarnings(do.call(plot,a))
  }
  b <- fit()
  v <- as.data.frame(draw(b))
  g <- data.frame(x=v$eval_1,y=v$eval_2)
  f <- fitted(npcdist(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"]))
  wide <- npcdistbw(y~x,data=d,bws=sqrt(2)*c(.44,.52),bandwidth.compute=FALSE,
                    cxkerbound="fixed",cxkerlb=5,cxkerub=9,cykertype="beta",cykerbound="fixed",cykerlb=4,cykerub=7)
  fw <- fitted(npcdist(bws=wide,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"]))
  expect_equal(v$estimate,f,tolerance=1e-10,ignore_attr=TRUE)
  expect_equal(v$bias_corrected,2*f-fw,tolerance=1e-10,ignore_attr=TRUE)
  expect_true(all(is.finite(v$lower) & v$lower<=v$upper))
  expect_equal(v$std_error,as.data.frame(draw(b,"pointwise"))$std_error,tolerance=1e-11)
  expect_error(draw(fit(xmode="range")),"known finite beta response")
  expect_error(draw(fit(ymode="range")),"known finite beta response")
  expect_error(draw(fit(lower=-Inf)),"known finite beta response")
  expect_true(all(is.finite(as.data.frame(draw(fit(ymode="range"),"pointwise"))$std_error)))
})
