test_that("Bounded Tikhonov solves preserve ordered stages and frozen reuse", {

  w <- seq(-1,1,length.out=96L)
  z <- .7*w+.23*sin(seq_along(w))
  y <- cos(1.4*z)+.2*sin(seq_along(w))
  at <- c(.31,-.51,.31)
  h <- list(bw.E.y.w=.45,bw.E.E.y.w.z=.51,bw.E.phi.w=.41,
            bw.E.E.phi.w.z=.53,alpha=.07,alpha.iter=.05)
  dense <- npregiv(y,z,w,bw=h,method="Tikhonov",zeval=at,se=TRUE)
  frozen <- npregivbw(dense)
  expect_false("tikhonov.solver" %in% names(frozen$controls))
  expect_false(.np_iv_mf_selected(frozen))
  expect_false(.np_iv_mf_needed(362L, TRUE))
  expect_true(.np_iv_mf_needed(363L, TRUE))
  expect_false(.np_iv_mf_needed(1024L))
  expect_true(.np_iv_mf_needed(1025L))
  expect_true(.np_iv_mf_needed(100000L))
  expect_false(.np_iv_mf_needed(1024L, TRUE, 0L, categorical=TRUE))
  expect_true(.np_iv_mf_needed(1025L, TRUE, 0L, categorical=TRUE))
  expect_false(.np_iv_mf_needed(2048L, TRUE, 2L))
  expect_true(.np_iv_mf_needed(2049L, TRUE, 2L))
  expect_true(.np_iv_mf_needed(1025L, FALSE, 3L))
  W <- data.frame(w=w)
  Z <- data.frame(z=z)
  E <- data.frame(z=at)
  op <- .np_iv_mf_operator(frozen,Z,W,E,0L,1L)
  A <- npregivhat(frozen,zeval=at)
  Y <- cbind(y,rev(y),1e-100*y)
  L <- matrix(c(1,-2,.2),ncol=1L)
  expect_equal(unname(op$apply(Y)),unname(A %*% Y),tolerance=1e-8)
  expect_equal(op$apply(Y)[,3]*1e100,dense$phi.eval,tolerance=1e-8)
  expect_equal(op$transpose(L),crossprod(A,L),tolerance=1e-8)
  expect_equal(npregiv(y=rev(y),bws=frozen)$phi.eval,drop(A %*% rev(y)),tolerance=1e-8)
  stage <- .np_iv_mf_stage(W,bws=.45,p=1L)
  expect_error(.np_iv_mf_system(stage,stage,1e-10),"conditioning screen")
})

test_that("matrix-free Tikhonov exercises uncompressed products in both directions", {
  n <- 110L
  M <- diag(seq(.4,1.1,length.out=n))
  M[cbind(seq_len(n-1L),2:n)] <- .2
  stage <- function(A) .np_iv_mf_project(list(n=n,m=n,rows=function(i) A[i,,drop=FALSE]))
  system <- .np_iv_mf_system(stage(M),stage(diag(n)),.2)
  expect_null(system$K)
  b <- cbind(sin(seq_len(n)),cos(seq_len(n)),0)
  for (reverse in c(FALSE,TRUE)) {
    x <- .np_iv_mf_solve(system,b,reverse)
    z <- if (reverse) crossprod(M,x) else M %*% x
    expect_lt(max(abs(z+.2*x-b)),1e-10)
    expect_equal(x[,3L],numeric(n))
  }
  singular <- .np_iv_mf_system(stage(diag(-.2,n)),stage(diag(n)),.2)
  expect_error(.np_iv_mf_solve(singular,b),"did not converge")
})
