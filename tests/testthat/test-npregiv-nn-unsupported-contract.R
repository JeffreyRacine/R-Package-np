test_that("regression stages retain training occurrences and external queries", {
  if (!spawn_mpi_slaves(1L)) skip("requires a private MPI pool")
  on.exit(close_mpi_slaves(force=TRUE),add=TRUE)
  u <- seq_len(36L)
  z <- data.frame(z=sin(.7*u)+u/20)
  y <- sin(u/6)
  at <- c(8L,2L,8L)
  for (type in c("generalized_nn","adaptive_nn")) {
    bw <- npregbw(xdat=z,ydat=y,bws=9,bwtype=type,bandwidth.compute=FALSE,regtype="ll")
    H <- .np_iv_ad_local(.np_iv_local_rows(z,z[at,,drop=FALSE],bw,0L,at))
    G <- .np_iv_ad_local(.np_iv_local_rows(z,z[at,,drop=FALSE],bw,0L))
    expect_equal(drop(H$rows(1:3)%*%y),as.numeric(fitted(npreg(bw,txdat=z,tydat=y)))[at],tolerance=1e-8)
    ex <- npreghat(bw,txdat=z,exdat=z[at,,drop=FALSE])
    expect_equal(as.numeric(G$rows(1:3)),as.numeric(ex),tolerance=1e-8)
    if (type=="generalized_nn") expect_gt(max(abs(H$rows(1:3)-G$rows(1:3))),1e-5)
  }
})

test_that("IV degree roles select only the continuous coordinates", {
  q <- seq_len(36L)
  z <- data.frame(z=q,o=ordered(q%%3))
  x <- data.frame(x=sin(q))
  w <- data.frame(w=cos(q))
  d <- .np_iv_degree_map(c(w=1L,x=0L,z=2L),z,w,x)
  expect_identical(d$z,c(2L,0L))
  expect_identical(d$w,c(1L,0L))
  expect_error(.np_iv_degree_map(c(z=2L,o=1L,x=0L),z,w,x),"continuous")
})

test_that("raw IV table rank and contrast estimability are distinct", {
  z <- factor(c(rep(1:3,c(5,3,2)),rep(1:3,c(2,3,5))))
  w <- factor(rep(1:2,each=10))
  test <- function(a) {
    d <- list(z=a,w=w)
    .np_iv_effect_support(list(design=d,effects=.np_iv_effect_schema(d)))
  }
  expect_identical(test(z)$rank,2L)
  expect_identical(test(z)$contrasts$z$estimable,c(TRUE,FALSE,TRUE))
  expect_false(any(test(ordered(z))$contrasts$z$estimable))
})

test_that("the IV bandwidth guard preserves lazy unrelated arguments", {
  guard <- get(".np_iv_require_fixed_bandwidth", envir = environment(npregiv))
  expect_null(guard())
  expect_null(guard(bwtype = "fixed"))
  expect_null(guard(bwtype = "f"))
  expect_null(guard(ckertype = stop("forced")))
  expect_null(guard(stop("unnamed argument forced")))
})
