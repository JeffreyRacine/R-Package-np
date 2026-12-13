test_that("IV score and response actions preserve rectangular panels", {
  ns <- asNamespace("npRmpi")
  x <- seq(-.9,.96,length.out=129L)
  at <- seq(-.5,.7,length.out=133L)
  v <- cos(x)
  cases <- c(129L,1L,17L,1L)
  J <- cbind(v,-v,x,x/2)
  left <- rbind(at,at^2)
  dense <- ns$.np_iv_if_stage(x,at,.31,1L)
  stage <- ns$.np_iv_stream(length(x),length(at),
    function(i) ns$.np_iv_if_stage(x,at[i],.31,1L),x,at,.31,1L)
  for (g in 0:1) {
    got <- stage(v,g,cases,unname(J),-1)
    expect_equal(got[[1]],drop(dense$rows(g)%*%v),tolerance=1e-12)
    expect_equal(got[[2]],dense$score(v,g,cases)-dense$rows(g)%*%unname(J),tolerance=1e-12)
    adj <- stage(v,g,left=unname(left))
    expect_equal(adj[[1]],unname(left)%*%dense$rows(g),tolerance=1e-12)
    expect_equal(adj[[2]],unname(left)%*%dense$score(v,g),tolerance=1e-12)
  }
  K <- outer(x,at,function(u,w) exp(-(u-w)^2))
  W <- cbind(1,x)
  C <- cbind(1,at)
  H <- tcrossprod(C,W)*t(K)
  apply <- function(j) .Call(ns$C_np_iv_weight_product,K,W,C,unname(J),j)
  expect_equal(apply(NULL),H%*%unname(J),tolerance=1e-12)
  expect_equal(apply(cases),H[,cases]-H%*%unname(J),tolerance=1e-12)
  expect_error(apply(c(1L,2L,3L,0L)),"response column")
})

test_that("IV instrument compression preserves the full shifted equation", {
  ns <- asNamespace("npRmpi")
  old <- options(np.categorical.compress=TRUE)
  on.exit(options(old),add=TRUE)
  g <- rep(1:3,13L)
  z <- seq(-1,1,length.out=length(g))
  w <- data.frame(w=factor(g))
  d <- list(ukertype="liracine")
  a <- ns$.np_iv_profiles(w,data.frame(z),1L,d)
  expect_identical(a$index,1:3)
  Z <- exp(-outer(z,z,"-")^2)
  Z <- Z/rowSums(Z)
  V <- outer(1:3,g,"==")/13
  R <- ns$.np_iv_collapse(Z,a)
  M <- ns$.np_iv_profile_system(a,V,R,norm(Z,"1"),.07)
  full <- solve(.07*diag(length(g))+V[g,]%*%Z,sin(1:3)[g])
  expect_equal(drop(R%*%solve(M,sin(1:3))),drop(Z%*%full),tolerance=1e-12)
  expect_null(ns$.np_iv_profile_system(a,V,R,norm(Z,"1"),1e-12))
  options(np.categorical.compress=FALSE)
  expect_null(ns$.np_iv_profiles(w,data.frame(z),1L,d))
})

test_that("IV grid panels use a common observation multiplier stream", {
  ns <- asNamespace("npRmpi")
  x <- c(seq(0,1,length.out=513),1)
  B <- cbind(1,x,sin(x))
  f <- function(i) list(value=x[i],scores=B[i,,drop=FALSE])
  got <- suppressWarnings(ns$.np_iv_grid_limits(x,3L,f,.05,"all",203L,42L))
  ref <- suppressWarnings(ns$.np_with_seed(42L,ns$.np_plot_structural_gaussian(
    list(center=x[1:513],rows=B[1:513,,drop=FALSE],residual=rep(1,3)),.05,"all",203L)))
  expect_equal(got$limits,ref,tolerance=1e-12)
  B[514,2] <- 3
  expect_error(ns$.np_iv_grid_limits(x,3L,f,.05,"pointwise",203L,42L),"distinct case")
})

test_that("IV donor integration uses the original quadrature and anchor", {
  ns <- asNamespace("npRmpi")
  z <- sin(seq_len(131L))
  g <- ns$.np_quadrature_prepare(z)
  rhs <- cbind(z,z^2,cos(z))
  shift <- c(0,.13,-1)
  fast <- function(order) .Call(ns$C_np_iv_integrate,rhs,order,g$dx,shift)
  ref <- sweep(ns$.np_iv_integrator(z)(rhs),2L,shift,"+")
  expect_equal(fast(g$order),ref,tolerance=1e-14)
  expect_error(fast(rep(1L,length(z))),"integration order")
  at <- c(z,seq(-.5,.6,length.out=773L))
  op <- ns$.np_iv_direct_marginal(z,at,.37,list())
  a <- op(z,cases=c(3L,4L))
  b <- op(z^2,cases=c(3L,4L))
  expect_identical(a,op(z,cases=c(3L,4L)))
  ref <- ns$.np_iv_direct_adjoint(z,at,.37,list())
  expect_equal(b[[2]],ref$score(z^2,c(3L,4L)),tolerance=1e-12)
})

test_that("IV panels retain the scalar ridge choices across tile boundaries", {
  ns <- asNamespace("npRmpi")
  I <- diag(2L)
  G <- matrix(c(1,.24,.24,1),2L)
  cells <- array(G,c(2L,2L,515L))
  cells[2L,2L,512L] <- 0
  cells[2L,2L,513L] <- -2
  grid <- c(0,.01,.1,1)
  at <- ns$.np_iv_factor_at(cells,grid,I)
  for (i in c(1L,512L,513L,515L,2L))
    expect_identical(at(i),ns$.np_iv_glp_inverse(cells[,,i],grid,I))
  expect_error(.Call(ns$C_np_iv_gram_inverses,cells,0L),"Gram dimensions")
  expect_error(.Call(ns$C_np_iv_tikh_retry,G,0),"ridge dimensions")
  G[2L,2L] <- -.19
  ridge <- 0
  works <- function(r) tryCatch(chol2inv(chol(chol(G+r*I)))[1L,1L]!=0,
                                error=function(e) FALSE)
  while (!works(ridge)) ridge <- ridge + 1/37
  expect_identical(.Call(ns$C_np_iv_tikh_retry,G,1/37),ridge)
})

test_that("IV repeated profiles require exact ties and preserve donor identity", {
  ns <- asNamespace("npRmpi")
  prior <- options(np.categorical.compress=TRUE)
  on.exit(options(prior),add=TRUE)
  i <- seq_len(129L)
  z <- data.frame(z=seq(-1,1,length.out=length(i)))
  w <- data.frame(w=factor(i%%4L))
  d <- list(ukertype="liracine")
  h <- list(bw.E.y.w=.18,bw.E.phi.w=.14,bw.E.E.phi.w.z=.53,alpha.iter=.07)
  s <- list(design=list(z=z,w=w),response=cos(z$z)+.1*as.integer(w$w),
            smoothing=list(degree=0L),path=h,dots=d)
  packet <- ns$.np_iv_profile_primal(s)
  expect_false(is.null(packet))
  if (!identical(getOption("matprod"),"internal"))
    expect_identical(dim(packet$moments),c(20L,129L))
  ref <- packet
  ref$moments <- NULL
  cases <- c(3L,15L,1L,129L)
  score <- function(o) ns$.np_iv_profile_influence(s,o,cases,
                     list(phi=o$phi))$phi
  expect_equal(score(packet),score(ref),tolerance=1e-12)
  a <- ns$.np_iv_profiles(data.frame(x=as.numeric(i%%4L)),z,0L,list())
  expect_identical(a$index,1:4)
  expect_null(ns$.np_iv_profiles(z,z,0L,list()))
  b <- ns$.np_iv_profiles(w,data.frame(z=factor(i%%3L)),0L,d)
  expect_identical(b$structural$index,c(3L,1L,2L))
  options(np.categorical.compress=FALSE)
  expect_null(ns$.np_iv_profiles(w,z,0L,d))
})

test_that("Joint IV profiles preserve factor tuples and compression choices", {
  old <- options(np.categorical.compress=TRUE)
  on.exit(options(old),add=TRUE)
  i <- 0:127
  x <- factor(i %% 2L)
  z <- data.frame(z=ordered(i %% 3L), x=x)
  w <- data.frame(w=factor((i %/% 2L) %% 2L), x=x)
  d <- list(ukertype="liracine",okertype="liracine")
  g <- .np_iv_profiles(w,z,0L,d)
  expect_identical(g$count,rep(32L,4L))
  expect_identical(z$z[g$structural$index[g$structural$group]],z$z)
  expect_identical(z$x[g$structural$index[g$structural$group]],x)
  expect_true(is.function(.np_iv_profile_cv(z,sin(i),"cv.ls",1e100)))
  expect_null(.np_iv_profile_cv(z,as.numeric(x),"cv.ls",1e100))
  options(np.categorical.compress=FALSE)
  expect_null(.np_iv_profiles(w,z,0L,d))
  expect_null(.np_iv_profile_cv(z,sin(i),"cv.ls",1e100))
})

test_that("Categorical IV compression retains individual donors and the deleted loss", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  old <- options(np.messages=FALSE, np.categorical.compress=TRUE)
  on.exit(options(old), add=TRUE)
  i <- 0:131
  z <- ordered((i %/% 4L) %% 3L)
  x <- factor((i %/% 2L) %% 2L)
  w <- factor((i + i %/% 4L) %% 2L)
  y <- sin(i/8) + cos(i/19)
  design <- data.frame(z,x)
  h <- c(.21,.19)
  H <- h[1L]^abs(outer(as.integer(z),as.integer(z),"-")) *
    h[2L]^outer(as.integer(x),as.integer(x),"!=")
  L <- H / rowSums(H)
  diag(H) <- 0
  H <- H / rowSums(H)
  ls <- .np_iv_profile_cv(design,y,"cv.ls",1e100)
  aic <- .np_iv_profile_cv(design,y,"cv.aic",1e100)
  expect_equal(ls(h),mean((y-H%*%y)^2),tolerance=1e-10)
  tr <- sum(diag(L))
  expect_equal(aic(h),log(mean((y-L%*%y)^2)) +
    (length(i)+tr)/(length(i)-tr-2),tolerance=1e-10)
  expect_identical(ls(c(0,.1)),1e100)
  sparse <- design
  sparse$x <- factor(c(3L,as.integer(x)[-1L]))
  expect_null(.np_iv_profile_cv(sparse,y,"cv.ls",1e100))
  expect_null(.np_iv_profile_cv(design,y+1e8,"cv.aic",1e100))
  path <- list(bw.E.y.w=h,bw.E.E.y.w.z=h,bw.E.phi.w=h,
               bw.E.E.phi.w.z=h,alpha=.08,alpha.iter=.08)
  fit <- function() npregiv(y,z,w,x=x,bw=path,method="Tikhonov",
    regtype="lp",degree=0L,ukertype="liracine",okertype="liracine",se=TRUE)
  f <- fit()
  b <- npregivbw(f)
  shared <- .np_iv_profile_primal(b)
  expect_identical(dim(shared$V),c(4L,length(i)))
  expect_identical(length(shared$profiles$structural$index),6L)
  at <- c(7L,1L,21L,7L)
  A <- npregivhat(b,zeval=z[at],xeval=x[at])
  expect_equal(drop(A%*%y),as.numeric(f$phi[at]),tolerance=1e-10)
  weak <- b
  weak$path$alpha.iter <- 1e-6
  expect_null(.np_iv_profile_primal(weak))
  options(np.categorical.compress=FALSE)
  expect_null(.np_iv_profile_cv(design,y,"cv.ls",1e100))
  expect_null(.np_iv_profile_primal(b))
  plain <- fit()
  expect_equal(f$phi,plain$phi,tolerance=1e-10)
  expect_equal(se(f),se(plain),tolerance=1e-10)
})
