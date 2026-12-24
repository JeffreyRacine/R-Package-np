test_that("Higher-order Tikhonov uses the recorded projection throughout", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  w <- seq(-1, 1, length.out=65L)
  z <- .7*w + .23*sin(seq_along(w))
  y <- cos(1.4*z) + .2*sin(seq_along(w))
  at <- c(.31,-.51,.31)
  h <- list(bw.E.y.w=.45, bw.E.E.y.w.z=.51, bw.E.phi.w=.41,
            bw.E.E.phi.w.z=.53, alpha=.07, alpha.iter=.05)
  f <- npregiv(y,z,w,bw=h,method="tikhonov",regtype="lp",
               degree=2L,zeval=at,se=TRUE)
  s <- unserialize(serialize(npregivbw(f), NULL))
  expect_identical(s[["projection"]], "ranked")
  expect_true(all(is.finite(se(f))))
  replay <- npregiv(s)
  expect_equal(replay$phi, f$phi, tolerance=1e-10)
  for (q in 0:2) {
    A <- npregivhat(s,zeval=at,s=q)
    value <- if (!q) f$phi.eval else f[[paste0("phi.deriv.eval.",q)]]
    expect_equal(as.numeric(A %*% y), as.numeric(value), tolerance=1e-9)
    expect_equal(as.numeric(crossprod(A,at)),
      as.numeric(npregivhat(s,zeval=at,s=q,output="transpose",y=at)),tolerance=1e-9)
  }
  bands <- plot(f,errors="asymptotic",band="pointwise",output="data")
  ci <- bands$panels[[1L]]$intervals
  expect_equal(as.numeric(ci$upper-ci$lower),
               2*qnorm(.975)*as.numeric(f$phi.eval.se)[order(at)],tolerance=1e-9)
  refit <- function(bw)
    npregiv(y,z,w,bw=bw,method="tikhonov",regtype="lp",degree=2L,zeval=at)
  s$projection <- NULL
  previous <- npregiv(s)
  expect_null(npregivbw(previous)[["projection"]])
  restored <- refit(previous)
  expect_null(npregivbw(restored)[["projection"]])
  expect_equal(restored$phi,previous$phi,tolerance=1e-10)
  expect_identical(npregivbw(refit(f))[["projection"]],"ranked")
  expect_identical(npregivbw(refit(s$path))[["projection"]],"ranked")
})

test_that("An IV ridge cannot create local polynomial support", {
  expect_error(.np_iv_rank_local(c(0,0,1,1,2),0,c(1,1,1,1,0),2L,TRUE),
               "resolved, unregularized")
  expect_error(.np_iv_rank_local(c(0,1,2),0,c(0,0,0),2L,TRUE),
               "resolved, unregularized")
  expect_true(.np_iv_rank_local(c(0,1,2),0,c(1e-90,1e-30,1),2L,TRUE))
})

test_that("Fixed-branch IV influence differentiates the penalty and its intercept", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  # Seven support counts in the saved CollegeDistance regression example.
  x <- data.frame(z=rep(12:18,c(886L,251L,203L,236L,356L,93L,24L)))
  at <- data.frame(z=c(12L,18L))
  n <- nrow(x)
  y <- (x$z-14)^2 + sin(seq_len(n))
  h <- .2196416772015336
  owner <- .np_iv_rank_owner(2L)
  check <- function() {
    op <- .np_iv_rank_score_stage(x,at,h,2L,owner)
    ridge <- owner$get(x,at,h,0L)$ridge
    X <- W.lp(x,degree=2L)
    v <- as.numeric(x$z %in% c(13L,17L))
    for (order in 0:2) {
      E <- W.lp(x,at,degree=2L,gradient.vec=if (order) order)
      g <- if (order==2L) -1L else order
      H <- op$rows(g)
      expect_lt(max(abs(H[,1L]-H[,2L])),1e-12)
      expect_lt(max(abs(H[,n-1L]-H[,n])),1e-12)
      scores <- op$score(y,g)
      expect_lt(max(abs(rowSums(scores))),1e-7)
      expect_lt(max(abs(op$score(rep(1,n),g))),1e-7)
      for (j in which(ridge>0)) {
        K <- stats::dnorm((x$z-at$z[j])/h)/h
        steps <- round(n*ridge[j]/max(colSums(X^2*K)))
        estimate <- function(e) {
          w <- K*(1+e*v)
          G <- crossprod(X,w*X)
          lambda <- steps*max(diag(G))/n
          rhs <- crossprod(X,w*y)
          rhs[1L] <- rhs[1L]+lambda*sum(w*y)/sum(w)
          drop(E[j,] %*% solve(G+diag(lambda,3L),rhs))
        }
        difference <- (estimate(.001)-estimate(-.001))/.002
        expect_lt(abs(sum(v*scores[j,])-difference),1e-7)
      }
    }
  }
  .np_plot_with_local_compiled_eval(check())
})

test_that("The wide-bandwidth IV loss retains literal Gaussian weights", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  x <- data.frame(x=seq(-1,1,length.out=65L))
  y <- sin(x$x*3)
  X <- cbind(1,x$x,x$x^2)
  h <- 60
  residual <- vapply(seq_along(y),function(i) {
    w <- stats::dnorm((x$x-x$x[i])/h)
    w[i] <- 0
    y[i]-drop(X[i,] %*% stats::lm.wfit(X,y,w)$coefficients)
  },numeric(1))
  cv <- function() .np_iv_rank_cv(x,y,h,2L,"cv.ls")
  expect_equal(.np_plot_with_local_compiled_eval(cv()), mean(residual^2), tolerance=1e-9)
})

test_that("IV deletion maps share exact ties and keep responses separate", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  old <- options(np.messages=FALSE,np.objective.cache=TRUE)
  on.exit(options(old),add=TRUE)
  x <- data.frame(x=rep(12:18,c(886L,251L,203L,236L,356L,93L,24L)))
  n <- nrow(x)
  v <- seq_len(n)
  y <- sin(v/10) + x$x
  h <- 1.5
  memo <- new.env(parent=emptyenv())
  cv <- function(z,h,bucket=NULL) .np_iv_rank_cv(x,z,h,2L,"cv.ls",bucket)
  baseline <- cv(y,h,memo)
  expect_identical(baseline,cv(y,h))
  expect_identical(length(memo$designs),1L)
  before <- memo$designs[[1L]]$left
  changed <- cv(y*y,h,memo)
  expect_identical(before,memo$designs[[1L]]$left)
  expect_identical(changed,cv(y*y,h))
  expect_true(abs(changed-baseline)>0.1)
  invisible(cv(y,h+.Machine$double.eps,memo))
  expect_equal(memo$designs[[1L]]$left,before-1)
  # Independently delete one occurrence per site, applying the exchange
  # identity to the other responses at that site.
  loss <- numeric(n)
  for (z in unique(x$x)) {
    ids <- which(x$x==z)
    X <- cbind(1,x$x-z,(x$x-z)^2)
    w <- stats::dnorm((x$x-z)/h)
    w[ids[1L]] <- 0
    beta <- stats::lm.wfit(X,y,w)$coefficients
    multiplier <- w[ids[2L]]*solve(crossprod(X,w*X))[1L,1L]
    loss[ids] <- (y[ids]-beta[1L]-multiplier*(y[ids[1L]]-y[ids]))^2
  }
  expect_equal(baseline,mean(loss),tolerance=1e-10)
  options(np.objective.cache=FALSE)
  cold <- new.env(parent=emptyenv())
  expect_identical(cv(y,h,cold),baseline)
  expect_null(cold$designs)
})

test_that("IV training reuse preserves donor order and score contributions", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  x <- data.frame(x=rep(seq(0,1,length.out=61L),72L))
  at <- x[c(1L,7L,54L,1L),,drop=FALSE]
  owner <- .np_iv_rank_owner(2L)
  reduced <- owner$get(x,at,.15,0L,training=TRUE)
  direct <- owner$get(x,at,.15,0L)
  expect_true(identical(reduced,direct,num.eq=FALSE))
  entries <- environment(owner$get)$blocks
  expect_identical(entries[[1L]]$donor,match(x$x,unique(x$x)))
  expect_identical(dim(entries[[1L]]$H),c(61L,61L))
  x <- data.frame(x=rep(1:7,20L))
  n <- nrow(x)
  v <- sin(seq_len(n))
  ids <- c(9L,7L,35L,4L)
  J <- outer(v,ids,"*")
  build <- function(a) .np_iv_rank_score_stage(x,a,1.2,2L,owner)
  repeated <- .np_iv_rank_stream(n,x,build)
  original <- .np_iv_stream(n,n,function(i) build(x[i,,drop=FALSE]))
  for (g in c(0L,1L,-1L))
    expect_equal(repeated(v,g,ids,J),original(v,g,ids,J),tolerance=1e-10)
  expect_identical(repeated(v,left=t(J)),original(v,left=t(J)))
})

test_that("A small ranked IV cache can span multiple kernel tiles", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  old <- options(np.messages=FALSE, np.tree=FALSE, np.profile.compress=FALSE)
  on.exit(options(old), add=TRUE)
  w0 <- seq(-1, 1, length.out=65L)
  z0 <- .7*w0 + .23*sin(seq_along(w0))
  i <- rep(seq_along(w0), 2L)
  w <- w0[i]
  z <- z0[i]
  y <- cos(1.4*z) + .2*sin(seq_along(w))
  # 130 squared fits in the cache, but requires more than one 128-column tile.
  s <- npregivbw(y=y, z=z, w=w, method="tikhonov", regtype="lp",
                 degree=2L, bwmethod="cv.aic", nmulti=1L, random.seed=42L)
  expect_identical(s[["projection"]], "ranked")
  phi <- as.numeric(npregiv(s)$phi)
  expect_length(phi, 130L)
  expect_true(all(is.finite(phi)))
  expect_equal(phi[seq_along(w0)], phi[65L+seq_along(w0)], tolerance=1e-10)
})
