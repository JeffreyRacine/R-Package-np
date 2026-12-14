test_that("IV estimators select once and retain the selected response operator", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE),add=TRUE)
  w <- seq(-1,1,length.out=28L)
  z <- .7*w+.23*sin(seq_along(w))
  y <- cos(1.4*z)+.2*sin(seq_along(w))
  at <- c(.3,-.5,.3)
  profile <- factor(z>0)
  control <- ordered(w>0)
  initial <- as.numeric(profile)+as.numeric(control)
  row <- which(duplicated(data.frame(profile,control)))[1L]
  conflict <- initial
  conflict[row] <- conflict[row]+1
  for (solver in c("landweber-fridman","tikhonov")) {
    expect_error(npregiv(y,profile,w,x=control,method=solver,starting.values=conflict),
                 "starting.values must agree")
    expect_error(npregivbw(y~profile|w|control,
                 data=data.frame(y,profile,control,w),method=solver,starting.values=conflict),
                 "starting.values must agree")
  }
  # A different value of the exogenous control permits a different start.
  level <- npregiv(y,profile,w,x=control,starting.values=initial,
                   nmulti=1L,iterate.max=1L)
  expect_equal(as.numeric(level$starting.values.phi),initial)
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
      expected <- k$noise
      if (method=="tikhonov") {
        energy <- 0
        for (j in seq.int(2L,length(k$grid))) {
          energy <- energy+k$noise[j-1L,j]^2
          expected[,j] <- pmax(k$noise[,j],sqrt(energy))
        }
      }
      expect_equal(k$bound,expected,tolerance=1e-14)
      ok <- k$gap<=2*k$bound | lower.tri(k$gap,diag=TRUE)
      expect_identical(which(apply(ok,1L,all))[1L],k$index)
      fit <- est(b,zeval=at,se=TRUE)
      expect_identical(tune(fit)$selection,k)
      replacement <- est(y=2*y,bws=b)
      expect_true(replacement$selection[["response.replaced"]])
      expect_identical(replacement$selection[names(k)],k)
      expect_identical(tune(replacement)$selection,replacement$selection)
      expect_identical(b$selection,k)
      expect_output(print(summary(replacement)),"original response",fixed=TRUE)
      expect_equal(replacement$phi,2*fit$phi,tolerance=1e-8)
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

  # A second instrument can be nearly irrelevant. Verify the empirical
  # derivative against global least squares on a pooled Gaussian window.
  saved.options <- options(np.largeh=TRUE,np.largeh.rel.tol=1e-3)
  on.exit(options(saved.options),add=TRUE)
  x <- data.frame(w=w,second=cos(seq_along(w)))
  h <- npregbw(xdat=x,ydat=y,bws=c(80,1e7),regtype="ll",bandwidth.compute=FALSE)
  observed <- c(4L,11L,4L)
  X <- cbind(1,as.matrix(x))
  H <- X[observed,]%*%solve(crossprod(X),t(X))
  residual <- y-drop(qr.fitted(qr(X),y))
  stage <- .np_iv_ad_regression(list(family="npregivderiv",smoothing=list(degree=1L)))
  .np_iv_ad_local({
    M <- stage(x,x[observed,,drop=FALSE],h,0L)
    expect_equal(as.numeric(M$panel(seq_along(y))(y)),
                 as.numeric(sweep(H,2L,residual,"*")),tolerance=1e-10)
    options(np.largeh=FALSE)
    N <- stage(x,x[observed,,drop=FALSE],h,0L)
    expect_gt(max(abs(N$rows(seq_along(observed))-H)),1e-7)
  })

  .np_iv_ad_local({
    # Pin the raw zero-ridge failure independently of platform rounding.
    # Both the level and the slope reusing its inverse need certification.
    stage <- .np_iv_glp_stage
    environment(stage) <- list2env(list(.np_iv_factor_at=function(...) {
      function(i) list(ridge=0,inverse=diag(1e26,2L))
    }),parent=environment(stage))
    x <- data.frame(x=1:8+0.0)
    at <- x[c(4L,5L),,drop=FALSE]
    cert <- function(h,g,cache,check=TRUE)
      stage(x,at,h,1L,g,1L,list(),cache,rows.only=TRUE,certify.response=check)
    cache <- new.env(parent=emptyenv())
    cache$remaining <- Inf
    expect_error(cert(.11,0L,cache,FALSE),"singular to working precision")
    for (g in 0:1) {
      H <- cert(.11,g,cache)(1:2)
      expect_equal(as.numeric(H%*%x$x),if (g) c(1,1) else at$x,tolerance=1e-12)
      expect_equal(rowSums(H),rep(1-g,2),tolerance=1e-12)
    }
    expect_error(cert(.001,0L,cache)(1:2),"cannot resolve a bounded local-linear")
    expect_error(cert(.001,1L,cache)(1:2),"cannot resolve a bounded local-linear")
  })

  .np_iv_ad_local({
    # Force an admissible positive step to test differentiation away from
    # a rank boundary. The reference solves the perturbed problem anew.
    x <- data.frame(z=c(-1,-.7,-.2,.1,.5,.8,1))
    y <- sin(2*x$z)
    n <- nrow(x)
    at <- x[c(3L,5L),,drop=FALSE]
    h <- .41
    lambda <- 1/n
    local.stage <- .np_iv_ad_regression
    env <- new.env(parent=environment(local.stage))
    env$.np_iv_factor_at <- function(grams,grid,identity) {
      force(grams)
      force(identity)
      function(i) list(inverse=solve(grams[,,i]+lambda*identity),ridge=lambda)
    }
    env$.np_iv_glp_stage <- .np_iv_glp_stage
    environment(env$.np_iv_glp_stage) <- env
    environment(local.stage) <- env
    fit <- local.stage(list(family="npregiv",smoothing=list(degree=1L)))
    X <- W.lp(xdat=x,degree=1L)
    K <- dnorm(outer(x$z,at$z,"-")/h)/h
    for (g in 0:1) {
      H <- fit(x,at,h,g)
      E <- W.lp(xdat=x,exdat=at,degree=1L,gradient.vec=if (g) 1L)
      trial <- function(i,d) {
        w <- rep(1,n)
        w[i] <- 1+d
        vapply(1:2,function(j) {
          k <- K[,j]*w/mean(w)
          b <- solve(crossprod(X,X*k)+diag(lambda,2L),crossprod(X,k*y))
          a <- sum(E[j,]*b)
          if (g) a else (1-lambda)*a+lambda*sum(k*y)/sum(k)
        },numeric(1))
      }
      expect_equal(drop(H$rows(1:2)%*%y),trial(1L,0),tolerance=1e-11)
      fd <- vapply(seq_len(n),function(i)
        (trial(i,1e-5)-trial(i,-1e-5))/2e-5,numeric(2))
      S <- H$panel(seq_len(n))(y)
      expect_lt(max(abs(S-fd)),1e-8)
      expect_lt(max(abs(rowSums(S))),1e-12)
      expect_equal(H$panel(c(3,1,3))(y),S[,c(3,1,3)],tolerance=1e-12)
    }
  })
})
