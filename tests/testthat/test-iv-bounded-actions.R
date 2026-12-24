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

test_that("unbound and bound scalar products preserve row tiles and ridge donors", {
  n <- 514L
  x <- seq(-1, 1, length.out = n)
  at <- seq(-.9, .9, length.out = 137L)
  make <- function(g) {
    force(g)
    function(i) outer(at[i], x, function(a,b) (a + b + g) / n)
  }
  # Exercise the actual exceptional-row score at a specified positive ridge.
  X <- cbind(1, x)
  j <- c(2L, 135L)
  A <- solve(crossprod(X) + diag(.01, 2L))
  ridge <- .np_iv_ad_level_ridge(list(X=X, i=j, lambda=c(.01,.01),
    inverse=array(A, c(2L, 2L, 2L)), kernel=function(i) rep(1, n),
    mass=rep(n, 2L), level=cbind(1, at[j]), gradient=cbind(c(0,0), c(1,1))))
  pos <- function() ridge
  H <- .np_iv_ad_scalar(x, at, 1L, 0L, make, pos)
  u <- sin(x)
  ids <- c(1:95, 514L, 99:114)
  du <- lapply(.np_iv_chunks(ids, 32L), function(i) outer(x, i, "*"))
  expect_gt(length(at), .np_iv_mf_width(n))
  expected <- H$panel(ids)(u) +
    do.call(cbind, lapply(du, function(v) .np_iv_ad_action(H, v)))
  expect_identical(.np_iv_tied_apply(H, du, ids, u), expected)
  H$panel <- H$bind(u)
  expect_identical(.np_iv_tied_apply(H, du, ids, u), expected)
  G <- .np_iv_ad_scalar(x, at, 1L, 1L, make, pos)
  expect_error(.np_iv_tied_apply(G, du, ids, u), "gradient rows")
  expect_identical(G$bind(u)(ids)(u), G$panel(ids)(u))
})

test_that("uniform knots with many occurrences preserve the direct integral", {
  z <- rep(c(4, 2, 0, 3, 1) / 4, c(19, 3, 249, 7, 236))
  y <- outer(z, seq_len(32L), function(a,b) sin(a*b))
  reference <- .np_iv_ad_integral(z)
  expect_identical(.np_iv_ad_steps(z, reference)(y), reference(y))
})

test_that("paired BH products reject missing or incompatible second factors", {
  x <- c(.25, .5)
  w <- rep(.5, 2L)
  expect_error(.np_bh_kernel(x, x, .2, TRUE, pair=x), "quadrature tile")
  expect_error(.np_bh_kernel(x, x, .2, FALSE, pair=x, weight=w), "quadrature tile")
  expect_error(.np_bh_kernel(x, x, .2, TRUE, 4L, x, w), "quadrature tile")
  expect_error(.np_bh_kernel(x, x, .2, TRUE, pair=x[1], weight=w), "quadrature tile")
  expect_error(.np_bh_kernel(x, x, .2, TRUE, pair=x, weight=w[1]), "quadrature tile")
})

test_that("tied workspace includes the full donor batch and primal bank", {
  expect_identical(.np_iv_tied_width(), 128L)
  expect_identical(.np_iv_ad_bank_limit(), 300000)
  bytes <- .np_iv_tied_bytes(2048L, 64L)
  expect_identical(bytes, 61 * 1024^2 + 8 * (4 * 2048 + 300000))
  expect_lt(bytes, 64 * 1024^2)
})

test_that("full-grid work stays bounded and leaves short tails intact", {
  n <- 513:2048
  width <- vapply(n, .np_iv_tied_span, integer(1))
  expect_true(all(width <= 512L & width <= n/2 & width %% 32L == 0L))
  bytes <- vapply(n, .np_iv_tied_bytes, numeric(1), tracked=64L)
  expect_true(all(bytes <= 64 * 1024^2))
  expect_true(all(bytes >= 8 * ((3*n + 12*512)*width +
                                  6*64*n + .np_iv_ad_bank_limit())))
  expect_identical(unname(lengths(.np_iv_chunks(1:1655, .np_iv_tied_span(1655)))),
                   c(512L, 512L, 512L, 119L))
  # The output owner must make one pass even with 13 separate products.
  ids <- c(400:780, 34:59)
  x <- seq(0, 1, length.out=1026L)
  mat <- outer(x[1:137], x, function(a, b) (a+b)/1026)
  calls <- 0L
  h <- list(m=nrow(mat), n=ncol(mat), rows=function(i) {
    calls <<- calls+1L
    mat[i,,drop=FALSE]
  }, panel=function(cases,columns) {
    expect_identical(columns, mat[,cases,drop=FALSE])
    function(u) columns
  })
  du <- lapply(.np_iv_chunks(ids,32L), function(j) outer(x, x[j], "*"))
  z <- .np_iv_tied_apply(h,du,ids,x)
  expect_identical(calls, 2L)
  expect_identical(z, mat[,ids]+do.call(cbind,lapply(du,function(v) .np_iv_ad_action(h,v))))
})

test_that("partial MPI donor groups minimize capacity at unchanged sweep count", {
  for (n in c(513L, 1023L, 1024L, 1655L, 2048L)) {
    local <- seq_len(n-1L)
    cap <- .np_iv_tied_span(n)
    width <- vapply(local, function(m) .np_iv_tied_rank_span(n, m), integer(1))
    expect_true(all(width <= cap & width %% 32L == 0L))
    expect_identical(ceiling(local/width), ceiling(local/cap))
    several <- local > cap
    expect_true(all((width[several]-32L) * ceiling(local[several]/cap) < local[several]))
    expect_identical(.np_iv_tied_rank_span(n, n), cap)
  }
  for (m in c(832L, 823L)) {
    ids <- seq.int(30L, length.out=m)
    sets <- .np_iv_chunks(ids, .np_iv_tied_rank_span(1655L,m))
    expect_identical(unname(lengths(sets)), c(416L,m-416L))
    before <- .np_iv_chunks(ids,32L)
    after <- unlist(lapply(sets,.np_iv_chunks,width=32L),recursive=FALSE)
    expect_identical(unname(before),unname(after))
  }
})

test_that("direct score panels keep the quadrature order and empirical anchor", {
  for (z in list(c(.4, .1, .5, .3), c(4L, 2L, 1L, 3L),
                 rev(seq(-1, 1, length.out = 37)), sin(seq_len(79)))) {
    literal <- .np_iv_ad_integral(z)
    integral <- .np_iv_ad_steps(z, literal)
    apply.shift <- attr(integral, "anchored", exact = TRUE)
    expect_true(is.function(apply.shift))
    for (k in c(1L, 2L, 32L, 512L)) {
      rhs <- outer(z, seq_len(k), function(a, b) sin(a * b))
      shift <- cos(seq_len(k)) / k
      expect_identical(apply.shift(rhs, shift), sweep(literal(rhs), 2L, shift, "+"))
      expect_identical(integral(rhs, TRUE), literal(rhs, TRUE))
    }
  }
  z <- c(.1, .1, .4, .3, .4, .1)
  literal <- .np_iv_ad_integral(z)
  integral <- .np_iv_ad_steps(z, literal)
  apply.shift <- attr(integral, "anchored", exact = TRUE)
  expect_true(is.function(apply.shift))
  for (k in c(1L, 2L, 32L, 512L, 513L)) {
    rhs <- outer(z, seq_len(k), function(a, b) sin(a * b))
    rhs[duplicated(z), ] <- rhs[duplicated(z), ] + 1e-10
    shift <- cos(seq_len(k)) / k
    if (k <= 512L)
      expect_identical(apply.shift(rhs, shift), sweep(literal(rhs), 2L, shift, "+"))
    expect_identical(integral(rhs), literal(rhs))
    expect_identical(integral(rhs, TRUE), literal(rhs, TRUE))
    rhs[2L, 1L] <- 5
    expect_error(integral(rhs), "inconsistent")
    if (k <= 512L)
      expect_error(apply.shift(rhs, shift), "inconsistent")
  }
  z <- c(1, 2)
  integral <- .np_iv_ad_steps(z, .np_iv_ad_integral(z))
  expect_null(attr(integral, "anchored", exact = TRUE))
})
