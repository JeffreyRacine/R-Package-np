test_that("interior conditional density uses the finer corrected center and shared pilot variance", {
  j <- seq_len(64L)
  d <- data.frame(x=sin(j*.67), y=cos(j*.41)+.6*sin(j*.67))
  hx <- .39; hy <- .31
  bw <- npcdensbw(y~x,data=d,bws=c(hy,hx),bandwidth.compute=FALSE)
  gx <- data.frame(x=c(-.25,.05,.31)); gy <- data.frame(y=c(.13,-.17,.2))
  got <- .np_conditional_smooth_density(bw,d["x"],d["y"],gx,gy,.05)
  calc <- function(scale) {
    b <- npcdensbw(y~x,data=d,bws=c(hy,hx)*scale,bandwidth.compute=FALSE)
    fitted(npcdens(bws=b,txdat=d["x"],tydat=d["y"],exdat=gx,eydat=gy))
  }
  expect_equal(got$original,unname(calc(1)),tolerance=2e-10,ignore_attr=TRUE)
  expect_equal(got$center,unname(2*calc(1/sqrt(2))-calc(1)),tolerance=2e-10,ignore_attr=TRUE)
  weight <- function(at,h,loo=FALSE) {
    Q <- dnorm(outer(d$x,at,"-")/h)
    if (loo) diag(Q) <- 0
    sweep(Q,2,colSums(Q),"/")
  }
  P <- t(weight(d$x,hx,TRUE))
  sd.ref <- vapply(seq_len(nrow(gx)),function(k) {
    a <- drop(weight(gx$x[k],hx/sqrt(2))); b <- drop(weight(gx$x[k],hx))
    t <- gy$y[k]; f <- hy/sqrt(2); g <- hy
    e <- drop(P%*%dnorm(t,d$y,sqrt(hy^2+f^2))); u <- drop(P%*%dnorm(t,d$y,sqrt(hy^2+g^2)))
    prod <- function(f,g) { s <- sqrt(f^2+g^2); drop(P%*%(dnorm(0,sd=s)*dnorm(t,d$y,sqrt(hy^2+(f*g/s)^2)))) }
    v <- 4*a^2*(prod(f,f)-e^2)+b^2*(prod(g,g)-u^2)-4*a*b*(prod(f,g)-e*u)
    sqrt(sum(v+(2*a*(e-sum(a*e))-b*(u-sum(b*u)))^2))
  },numeric(1))
  expect_equal(got$se,sd.ref,tolerance=2e-12,ignore_attr=TRUE)
  expect_equal(got$bands$pmzsd[,1L],got$center-qnorm(.975)*sd.ref,tolerance=2e-12,ignore_attr=TRUE)
  expect_identical(got$B,0L)
  expect_error(.np_conditional_smooth_density(bw,d["x"],d["y"],data.frame(x=min(d$x)),data.frame(y=0),.05),"sample deciles")
})

test_that("the density plot accepts its explicit pointwise construction", {
  d <- data.frame(x=sin(seq_len(80)*.47),y=cos(seq_len(80)*.37))
  bw <- npcdensbw(y~x,data=d,bws=c(.36,.31),bandwidth.compute=FALSE)
  p <- plot(bw,center="bias-corrected",errors="asymptotic",interval="normal-sd",
            band="pointwise",bias.control=np_conditional_bias_control("smoothed-density"),
            neval=3L,xtrim=.1,ytrim=.1,output="data")
  f <- as.data.frame(p)
  expect_equal(nrow(f),9L)
  expect_equal(f$lower,f$bias_corrected-qnorm(.975)*f$std_error,tolerance=1e-12)
  expect_identical(p$inference[[1L]]$draws,0L)
})


test_that("joint density bands share the pointwise scale and the requested coordinates", {
  j <- seq_len(88L)
  d <- data.frame(x=sin(j*.47),y=cos(j*.37)+.25*sin(j*.47))
  bw <- npcdensbw(y~x,data=d,bws=c(.36,.31),bandwidth.compute=FALSE)
  call <- function(band,interval,...) plot(bw,center="bias-corrected",errors="asymptotic",
    band=band,interval=interval,bias.control=np_conditional_bias_control("smoothed-density"),
    neval=3L,xtrim=.1,ytrim=.1,random.seed=142L,output="data",...)
  literal <- as.data.frame(call("pointwise","normal-sd"))
  point <- as.data.frame(call("pointwise","symmetric-sd"))
  expect_identical(point$lower,literal$lower)
  bon <- as.data.frame(call("bonferroni","symmetric-sd"))
  expect_equal(bon$upper,literal$bias_corrected+qnorm(1-.025/9)*literal$std_error,tolerance=1e-12)
  together <- suppressWarnings(call("all","symmetric-sd",gaussian.draws=95L))
  sim <- as.data.frame(together,band="simultaneous")
  expect_identical(as.data.frame(together,band="pointwise")$lower,literal$lower)
  expect_identical(as.data.frame(together,band="bonferroni")$upper,bon$upper)
  expect_true(all(sim$upper>=point$upper & sim$upper<=bon$upper))
  expect_identical(together$inference[[1L]]$draws,95L)
  expect_equal(together$inference[[1L]]$grid_size,9)
  expect_error(call("bonferroni","symmetric-sd",gaussian.draws=99L),"Gaussian draws")
})
