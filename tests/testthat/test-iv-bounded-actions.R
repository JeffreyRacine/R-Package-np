test_that("score integration preserves tied abscissae and the original anchor", {
  z <- c(.51, .03, .51, .44, .51, .21, .88, .03)
  x <- cbind(sin(z), cos(z), z^2)
  original <- .np_iv_ad_integral(z)
  step <- .np_iv_ad_steps(z, original)
  expect_identical(step(x), original(x))
  expect_identical(step(x, TRUE), original(x, TRUE))
  x[3, 2] <- 3
  expect_error(step(x), "inconsistent")
  expect_error(original(x), "inconsistent")
})

test_that("one streamed tile supplies the donor columns and both products", {
  n <- 67L
  m <- 11L
  mat <- outer(seq_len(m), seq_len(n), function(i, j) cos(i + j))
  calls <- 0L
  h <- list(n=n, m=m, rows=function(i) {
    calls <<- calls + 1L
    mat[i, , drop=FALSE]
  }, panel=function(cases, columns) {
    expect_identical(columns, mat[, cases, drop=FALSE])
    function(u) columns * rep(u[cases], each=m)
  })
  rhs <- list(mat[rep(1:11, length.out=n), rep(3:10, 4), drop=FALSE],
              mat[rep(1:11, length.out=n), 1:3, drop=FALSE])
  j <- 33:67
  u <- sin(seq_len(n))
  z <- .np_iv_tied_apply(h, rhs, j, u)
  expect_identical(calls, 1L)
  expected <- mat[, j] * rep(u[j], each=m) + cbind(mat %*% rhs[[1L]], mat %*% rhs[[2L]])
  expect_identical(z, expected)
})

test_that("paired BH moments use the original order at a partial tile", {
  gl <- .np_bh_gl(16L)
  a <- rep_len(c(0, .125, .5, .875, 1), 4097L)
  b <- a + (0.5 - a) / 8
  h <- 0.25
  t <- rep_len(gl$t, length(a))
  w <- rep_len(gl$wt, length(a))
  expect_identical(.np_bh_kernel(t, a, h, TRUE, pair=b, weight=w),
                   w * .np_bh_kernel(t, a, h, TRUE) * .np_bh_kernel(t, b, h, TRUE))
  expected <- .np_bh_pair(a[1:5], b[1:5], h, gl, FALSE)
  expect_identical(.np_bh_pair(a, b, h, gl, FALSE), rep_len(expected, length(a)))
})

test_that("both BH quadrature orders preserve one-row tails after a full tile", {
  for (nodes in c(16L, 24L)) {
    gl <- .np_bh_gl(nodes)
    h <- .125
    # Every pair overlaps strictly inside the same middle segment.
    # The first and last donors differ, including at the tile boundary.
    a <- seq(.38, .62, length.out = floor(65536 / nodes) + 1L)
    b <- rev(a)
    left <- pmax(a, b) - h
    dx <- pmin(a, b) + h - left
    expect_true(all(dx > 0 & left > h & left + dx < 1 - h))
    ref <- numeric(length(a))
    for (k in seq_along(gl$t)) {
      t <- left + dx * gl$t[k]
      ref <- ref + gl$wt[k] * .np_bh_kernel(t, a, h, TRUE) *
        .np_bh_kernel(t, b, h, TRUE)
    }
    expect_identical(.np_bh_pair(a, b, h, gl, FALSE), dx * ref)
  }
})

test_that("near ties use the first ordinate and preserve the empirical anchor", {
  z <- c(.4, .1, .4, .8, .4, .1, .7)
  original <- .np_iv_ad_integral(z)
  step <- .np_iv_ad_steps(z, original)
  for (width in c(1L, 2L, 32L)) {
    y <- outer(z, seq_len(width), "+")
    y[3L, ] <- y[3L, ] + 1e-9
    expect_identical(step(y), original(y))
    expect_identical(step(y), original(y[match(z, z), , drop = FALSE]))
    expect_identical(step(y, TRUE), original(y, TRUE))
  }
})
