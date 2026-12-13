test_that("frozen IV regularizers expose separate case-based level and slope errors", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  w <- seq(-1,1,length.out=28L)
  z <- .7*w+.23*sin(seq_along(w))
  y <- cos(1.4*z)+.2*sin(seq_along(w))
  at <- c(.3,-.5,.3)
  tikh <- list(bw.E.y.w=.45,bw.E.E.y.w.z=.51,bw.E.phi.w=.41,
               bw.E.E.phi.w.z=.53,alpha=.07,alpha.iter=.07)
  land <- list(bw.E.y.w=.45,bw.E.y.z=.51,bw.resid.w=matrix(.41),
               bw.resid.fitted.w.z=matrix(.53),norm.index=1L)
  for (method in c("Tikhonov","Landweber-Fridman")) {
    h <- if(method=="Tikhonov") tikh else land
    old <- npregiv(y,z,w,bw=h,method=method,regtype="ll",zeval=at)
    fit <- npregiv(npregivbw(old),se=TRUE)
    expect_equal(fitted(fit),fitted(old),tolerance=1e-11)
    expect_error(se(old),"not computed")
    expect_true(all(se(fit)>0))
    expect_true(all(gradients(fit,se=TRUE)>0))
    expect_true(any(gradients(fit)<0))
    expect_equal(fit$phi.eval.se[c(1L,3L)],rep(fit$phi.eval.se[1L],2))
    ref <- .np_iv_if_prepare(npregivbw(old))(at,FALSE)
    expect_equal(as.numeric(fit$phi.eval.se),sqrt(rowSums(ref$scores^2)),tolerance=1e-9)
    expect_equal(rowSums(ref$scores),rep(0,3L),tolerance=1e-9)
    saved <- plot(old,errors="asymptotic",band="pointwise",output="data")
    expect_error(plot(old,errors="asymptotic",center="bias-corrected",output="data"),
                 "weaker-instrument validation failed")
    intervals <- saved$panels[[1L]]$intervals
    expect_equal(intervals$upper-intervals$lower,
      2*qnorm(.975)*as.numeric(fit$phi.eval.se)[order(at)], tolerance=1e-10)
  }
})

test_that("IV asymptotic plot records its conditioning and comparison family", {
  z <- seq(-1, 1, length.out=40L)
  w <- z + .23*sin(2.1*seq_along(z))
  x <- cos(2*z)
  y <- sin(2*z) + .21*cos(3*w)
  bw <- list(bw.E.y.w=c(.5,.4), bw.E.y.z=c(.5,.4),
    bw.resid.w=matrix(c(.43,.4),1L), bw.resid.fitted.w.z=matrix(c(.52,.41),1L),
    norm.index=1L)
  f <- npregiv(y~z|w|x,data=data.frame(y,z,w,x),bw=bw,regtype="ll")
  plotdata <- plot(f,errors="asymptotic",plot.vars="z",neval=7L,
    band="bonferroni",output="data")
  expect_equal(as.numeric(plotdata$request$conditioning$x), median(x))
  expect_equal(unname(plotdata$inference$iv_asymptotic$critical), qnorm(1-.05/14))
})

test_that("IV uncertainty accessors identify the requested partial order", {
  z <- seq(-1, 1, length.out=33L)
  w <- z + .19*sin(1.8*seq_along(z))
  y <- z^2 + .12*cos(4*w)
  h <- list(bw.E.y.w=.5,bw.E.E.y.w.z=.48,bw.E.phi.w=.44,
    bw.E.E.phi.w.z=.53,alpha=.08,alpha.iter=.08)
  f <- npregiv(y,z,w,method="Tikhonov",bw=h,regtype="lp",degree=2L,se=TRUE)
  expect_equal(as.numeric(gradients(f,se=TRUE,gradient.order=2L)),as.numeric(f$phi.deriv.2.se))
  expect_error(gradients(f,se=TRUE,gradient.order=3L),"at most second")
  expect_error(gradients(f,se=TRUE,newdata=z),"stored training rows")
})

test_that("equal slopes do not erase a recorded Landweber iterate mismatch", {
  z <- seq(-1,1,length.out=24L)
  w <- z+.09*cos(seq_along(z))
  h <- list(bw.E.y.w=.5,bw.E.y.z=.5,bw.resid.w=matrix(.4),
    bw.resid.fitted.w.z=matrix(.48),norm.index=1L)
  fit <- suppressWarnings(npregiv(rep(0,length(z)),z,w,bw=h,regtype="lc"))
  fit$norm.stop <- c(0,0)
  expect_null(.np_iv_fit_se(fit)[["phi.deriv.1.se"]])
  expect_error(plot(fit,gradients=TRUE,errors="asymptotic",output="data"),
               "different Landweber updates")
})
