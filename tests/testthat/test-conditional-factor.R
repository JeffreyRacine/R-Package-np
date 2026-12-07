test_that("conditional Gaussian factors preserve accurate seeded bases and the PSD gate", {
  raw <- function(C) {
    e <- eigen(C,symmetric=TRUE)
    sweep(e$vectors,2L,sqrt(pmax(e$values,0)),`*`)
  }
  for (C in list(matrix(4),diag(c(2,3)),tcrossprod(c(1,2,3)))) {
    s <- sqrt(diag(C))
    expect_identical(.np_conditional_factor(C,s),raw(C))
  }
  expect_error(.np_conditional_factor(matrix(c(1,2,2,1),2),c(1,1)),
               "not positive semidefinite")
})

test_that("conditional Gaussian covariance survives disparate calibration scales", {
  # Deterministic Gram matrix, including a tile boundary and small directions.
  t <- seq_len(69L)
  X <- cbind(1,sin(t),cos(t),sin(t/3))
  s <- 10^seq(-12,0,length.out=length(t))
  C <- tcrossprod(X*s)
  a <- sqrt(diag(C))
  F <- .np_conditional_factor(C,a)
  expect_lt(max(abs(tcrossprod(F/a)-stats::cov2cor(C))),sqrt(.Machine$double.eps))
  # A slice maximum can make a tiny marginal discrepancy immaterial.
  big <- rep(max(a),length(a))
  e <- eigen(C,symmetric=TRUE)
  old <- sweep(e$vectors,2L,sqrt(pmax(e$values,0)),`*`)
  expect_identical(.np_conditional_factor(C,big),old)
  # Off-diagonal damage alone must be detected.
  expect_false(.np_conditional_factor_ok(diag(2),matrix(c(1,1,0,0),2),c(1,1)))
})

test_that("conditional factor verification covers both orientations across tiles", {
  n <- 257L
  F <- diag(n)
  scale <- rep(1, n)
  expect_true(.np_conditional_factor_ok(F, F, scale))
  C <- F
  C[1L,n] <- 0.001
  expect_false(.np_conditional_factor_ok(C, F, scale))
  expect_false(.np_conditional_factor_ok(t(C), F, scale))
  C[n,1L] <- C[1L,n]
  expect_false(.np_conditional_factor_ok(C, F, scale))
})

test_that("conditional maxima preserve complete draws and full Gaussian coordinates", {
  for (m in c(1L, 7L)) {
    F <- diag(seq_len(m), nrow=m)
    scale <- seq_len(m) / 3
    for (n in c(1L, 127L, 128L, 129L)) {
      value <- matrix(sin(seq_len(m*n)), m, n)
      value[,1L] <- 0
      task <- list(start=1L, bsz=n, value=value)
      full <- .np_conditional_root_block(task, list(factor=F), "gaussian")
      reduced <- .np_conditional_root_block(task, list(factor=F, scale=scale),
                                             "gaussian-maximum")
      expect_identical(full, t(F %*% value))
      expect_identical(reduced, matrix(apply(abs(t(full))/scale, 2L, max), ncol=1L))
    }
  }
})
