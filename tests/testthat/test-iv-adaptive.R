test_that("IV estimators select once and retain the selected response operator", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE),add=TRUE)
  w <- seq(-1,1,length.out=28L)
  z <- .7*w+.23*sin(seq_along(w))
  y <- cos(1.4*z)+.2*sin(seq_along(w))
  at <- c(.3,-.5,.3)
  for (d in c(FALSE,TRUE)) {
    est <- if (d) npregivderiv else npregiv
    tune <- if (d) npregivderivbw else npregivbw
    hat <- if (d) npregivderivhat else npregivhat
    expect_error(est(y,z,w,method="Tikhonov"),"tikhonov")
    expect_error(tune(y,z,w,stop.on.increase=FALSE),"iterate.max")
    expect_error(tune(y,z,w,iterate.Tikhonov=FALSE),"alpha")
    expect_error(est(y,z,w,method="tikhonov",alpha=.1,regularization="adaptive"),"alpha")
    b <- tune(y,z,w,nmulti=1L,iterate.max=2L)
    expect_identical(b$method,"landweber-fridman")
    expect_true(b$selection$truncated)
    expect_false(b$selection$compared)
    expect_equal(b$selection$value,2)
    bounded <- tune(y,z,w,nmulti=1L,ckerbound="range")
    expect_true(bounded$selection$compared)
    expect_identical(bounded$dots$ckerbound,"range")
    expect_error(est(bounded,se=TRUE),"fixed kernel support bounds")
    for (method in c("landweber-fridman","tikhonov")) {
      b <- tune(y,z,w,nmulti=1L,method=method)
      k <- b$selection
      expect_identical(k$rule,"adaptive")
      expect_true(k$compared)
      ok <- k$gap<=2*k$bound | lower.tri(k$gap,diag=TRUE)
      expect_identical(which(apply(ok,1L,all))[1L],k$index)
      fit <- est(b,zeval=at,se=TRUE)
      expect_identical(tune(fit)$selection,k)
      expect_true(all(is.finite(se(fit))))
      h <- hat(b,zeval=at,output="operator")
      response <- drop(h$apply(y))+h$offset()
      expect_equal(as.numeric(response),as.numeric(if (d) fit$phi.prime.eval else fit$phi.eval),tolerance=1e-8)
      expect_equal(sum(response*at),sum(y*h$transpose(at)),tolerance=1e-8)
      expect_true(inherits(plot(fit,errors="asymptotic",output="data"),"np_plot_data"))
    }
  }
  path <- list(bw.E.y.w=.8,bw.E.y.z=.4,bw.resid.w=matrix(1.2),
               bw.resid.fitted.w.z=matrix(.3),norm.index=2L)
  expect_error(npregiv(y,z,w,bw=path,alpha=.1),"alpha conflicts")
  expect_error(npregiv(y,z,w,bw=path,iterate.max=1L),"below the selected iteration")
})
