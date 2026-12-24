test_that("IV polynomial case scores use the requested terms and retained coordinates", {
  .np_iv_ad_local({
    n <- 58L
    i <- seq_len(n)
    x <- data.frame(z=4+.7*sin(i)+i/n)
    y <- cos(i)
    h <- .51
    for (degree in c(1L,2L,3L,5L)) for (bernstein in c(FALSE,TRUE)) {
      s <- list(family="npregiv",smoothing=list(degree=degree),
                path=list(bw.E.y.z=h),dots=list(bernstein.basis=bernstein))
      if (bernstein && degree>1L) s$projection <- "ranked"
      op <- .np_iv_ad_regression(s)(x,x,h,0L,"z")
      expect_equal(op$terms,degree+1L)
      # Independent centered monomial QR, in the same polynomial space.
      donor <- c(4L,8L,13L,25L)
      d <- op$panel(donor)(y)
      for (j in c(which.min(x$z),which.max(x$z),26L)) {
        z <- x$z-x$z[j]
        X <- outer(z,0:degree,"^")
        sw <- sqrt(dnorm(z/h)/h)
        f <- qr(X*sw,LAPACK=TRUE)
        H <- sw*drop(qr.Q(f)%*%forwardsolve(t(qr.R(f)),X[j,f$pivot]))
        residual <- y-drop(X%*%qr.coef(f,sw*y))
        expect_lt(max(abs(op$rows(j)-H)),1e-9)
        expect_lt(max(abs(d[j,]-(H*residual)[donor])),1e-9)
      }
    }
  })
})

test_that("IV calibration retains zero-ridge LOO, training means and leverage", {
  .np_iv_ad_local({
    x <- data.frame(z=7+sin(1:81)+(1:81)/160)
    y <- sin(1:81)+cos((1:81)/4)
    h <- .38
    at <- c(1L,which.max(x$z),which.min(x$z))
    controls <- list(bandwidth.divide=TRUE,ukertype="liracine",okertype="liracine")
    for (degree in c(2L,4L,6L)) {
      W <- .np_iv_level_design(list(bernstein.basis=FALSE),xdat=x,degree=degree)
      get <- .np_iv_calibration_cache()
      fit <- get(x,W,controls)
      expect_identical(fit,get(x,W,controls))
      for (loo in c(FALSE,TRUE)) {
        value <- fit(h,y,at,loo=loo,trace=!loo)
        for (j in seq_along(at)) {
          delta <- x$z-x$z[at[j]]
          wt <- dnorm(delta/h)/h
          if (loo) wt[at[j]] <- 0
          f <- qr(outer(delta,0:degree,"^")*sqrt(wt),LAPACK=TRUE)
          expect_lt(abs(value$fit[j]-qr.coef(f,y*sqrt(wt))[1]),1e-9)
          if (!loo) expect_lt(abs(value$lev[j]-sum(qr.Q(f)[at[j],]^2)),1e-9)
        }
      }
    }
  })
})

test_that("wide tensor case scores use the weighted design of the fit", {
  .np_iv_ad_local({
    u <- seq(-1,1,length.out=14L)
    x <- expand.grid(z=u,w=u)
    W <- .np_iv_level_design(list(basis="tensor",bernstein.basis=FALSE),
                             xdat=x,degree=c(9L,10L))
    j <- c(1L,58L,88L)
    e <- x[j,]
    E <- W[j,]
    f <- .np_iv_glp_frame(W)
    y <- sin(seq_len(nrow(x)))
    h <- .4
    kernel <- function(k)
      dnorm(outer(x$z,e$z[k],"-")/h)*dnorm(outer(x$w,e$w[k],"-")/h)/h^2
    m <- .np_iv_glp_dual(x,e,10L,0L,W,E,kernel,f,FALSE,new.env(),NULL)
    a <- .np_iv_glp_scores(.np_iv_ad_rows(nrow(x),nrow(e),m$rows),m,NULL,0L,FALSE)
    scores <- a$panel(seq_len(nrow(x)))(y)
    expect_gt(ncol(W),101L)
    for (k in seq_along(j)) {
      sw <- sqrt(drop(kernel(k)))
      Q <- qr.Q(qr(f$X*sw,LAPACK=TRUE))
      # The fitted residual in square-root-weighted coordinates.
      r <- y*sw-drop(Q%*%crossprod(Q,y*sw))
      ref <- drop(Q%*%Q[j[k],])*r/sw[j[k]]
      expect_lt(max(abs(scores[k,]-ref)),1e-10)
    }
  })
})

test_that("a zero-mass penalised IV row retains its own score", {
  .np_iv_ad_local({
    i <- seq_len(58L)
    x <- data.frame(z=4+.7*sin(i)+i/58)
    s <- list(family="npregiv",smoothing=list(degree=2L),
              path=list(bw.E.y.z=.51),dots=list(bernstein.basis=FALSE))
    a <- .np_iv_ad_regression(s)(x,data.frame(z=c(4,38)),.51,0L,"z")
    expect_equal(max(abs(a$rows(2L))),0)
    score <- a$panel(1:5)(cos(i))
    expect_true(all(is.finite(score)))
    expect_equal(max(abs(score[2L,])),0)
    expect_gt(max(abs(score[1L,])),0)
  })
})

test_that("IV categorical slices and contrasts distinguish omissions from invalid laws", {
  i <- seq_len(60L)
  f <- npregiv(cos(.5*i)+i%%7,z=factor(i%%3),w=ordered(i%%5),
               x=factor(i%%2),nmulti=1L,iterate.max=4L)
  for (grad in c(FALSE,TRUE)) {
    show <- function(...) plot(f,output="data",gradients=grad,...)
    expect_identical(show()$request$errors,"none")
    expect_identical(show(errors="asymptotic")$panels,
                     show(errors="asymptotic",center="estimate")$panels)
    a <- suppressWarnings(show(errors="bootstrap",B=17L))
    b <- suppressWarnings(show(errors="bootstrap",B=17L,bootstrap="inid",center="estimate"))
    expect_identical(a$request$bootstrap,"inid")
    expect_identical(a$panels,b$panels)
    expect_error(show(errors="bootstrap",B=17L,bootstrap=NULL),"bootstrap")
  }
})

test_that("local calibration resolves a complete span without an unstable global transformation", {
  .np_iv_ad_local({
    n <- 96L
    x <- data.frame(z=seq(-1,1,length.out=n))
    y <- cos(x$z)+.13*cos(seq_len(n))
    controls <- list(bandwidth.divide=TRUE,ukertype="liracine",okertype="liracine")
    p <- 16L
    W <- .np_iv_level_design(list(bernstein.basis=FALSE),xdat=x,degree=p)
    h <- .05
    at <- c(45L,49L)
    frame <- .np_iv_calibration_frame(x,W,controls)
    for (loo in c(FALSE,TRUE)) {
      ans <- frame(h,y,at,loo,!loo)
      for (i in seq_along(at)) {
        k <- at[i]
        t <- (x$z-x$z[k])/h
        w <- dnorm(t)/h
        if (loo) w[k] <- 0
        # Independent Hermite recurrence in bandwidth units.
        H <- matrix(1,n,p+1L)
        H[,2] <- t
        for (j in 2:p) H[,j+1L] <- (t*H[,j]-sqrt(j-1)*H[,j-1L])/sqrt(j)
        f <- qr(H*sqrt(w),LAPACK=TRUE)
        expect_lt(abs(ans$fit[i]-sum(H[k,]*qr.coef(f,y*sqrt(w)))),1e-12)
        if (!loo) expect_lt(abs(ans$lev[i]-sum(qr.Q(f)[k,]^2)),1e-12)
      }
    }
    expect_error(frame(.00001,y,at,TRUE,FALSE),"unregularized")
  })
})

test_that("the pointwise IV empirical order fits the full grid without changing the request", {
  options0 <- options(np.plot.wild.chunk.size=16L)
  on.exit(options(options0),add=TRUE)
  span <- .np_iv_ordinary_span(1655,1647,1655,9999L,"sd","pointwise",.05)
  expect_true(span>=2 && span<9999L)
  expect_equal(attr(span,"retained"),500)
  expect_equal(attr(span,"direction"),1)
  expect_equal(.np_iv_ordinary_span(40,15,15,9999L,"sd","pointwise",.05),9999)
  for (b in c("simultaneous","all","bonferroni"))
    expect_error(.np_iv_ordinary_span(1655,1647,1655,9999L,"sd",b,.05),"memory")
  expect_error(.np_iv_ordinary_span(1655,1647,1655,9999L,"percentile","pointwise",.05),"memory")
})

test_that("the IV marginal accumulator reproduces finite draws including ties", {
  test <- function(alpha, sz) {
    B <- 53L
    i <- seq_len(B)
    draws <- cbind(i%%9L, i/13+sin(i), (i%%4L)^2)
    mu <- c(3,0,2)
    k <- as.integer(quantile(i,1-alpha,type=1L,names=FALSE))
    span <- structure(sz,retained=min(k,B-k+1L),direction=if(B-k+1L<=k)1 else -1)
    req <- list(B=B,interval="sd",band="pointwise",alpha=alpha,bootstrap="inid")
    # Supply exactly the same deterministic rows to both reductions.
    next.row <- 0L
    local.draw <- function(n,count,B,law,block,refit,context,label) {
      stopifnot(next.row==context$offset)
      idx <- next.row+seq_len(B)
      next.row <<- next.row+B
      draws[idx,,drop=FALSE]
    }
    f <- .np_iv_ordinary_limits
    environment(f) <- list2env(list(.np_plot_structural_refit_draws=local.draw),
                              parent=environment(f))
    x <- f(list(response=i),mu,mu,FALSE,req,span,NULL,1L,1L)
    y <- .np_plot_structural_boot_bounds(draws,mu,"pointwise","symmetric-sd",alpha)
    expect_equal(next.row,B)
    expect_lt(max(abs(x$se/y$se-1)),1e-12)
    expect_lt(max(abs(x$bands[[1L]]-y$bands[[1L]])/(1+abs(y$bands[[1L]]))),1e-12)
    expect_identical(x$resolution,y$resolution)
  }
  test(.05,13L)
  test(.8,7L)
})
