test_that("exact site keys preserve types, order and the row budget", {
  at <- data.frame(x = c(pi, pi, pi, pi, pi, pi + 4*.Machine$double.eps),
                   a = factor(c(1, 2, 1, 2, 2, 2)),
                   b = ordered(c(1, 1, 1, 2, 1, 1)))
  z <- .np_iv_site_map(at, 6L)
  expect_identical(z$index, c(1L, 2L, 1L, 3L, 2L, 4L))
  expect_null(.np_iv_site_map(at[z$first, ], 6L))
  expect_identical(.np_iv_site_map(at, 262145L), z)
  expect_identical(.np_iv_site_map(at, 262144L), z)
})

test_that("repeated local rows keep each donor score and checkpoint", {
  n <- 192L
  i <- seq_len(n)
  z <- data.frame(z=(i %% 3)/2, x=(i %% 4)/3)
  w <- data.frame(w=as.numeric(i %% 2), x=z$x)
  y <- sin(i) + z$z^2 + z$x
  s <- list(family="npregiv", smoothing=list(degree=1L), dots=list())
  .np_iv_ad_local({
    make <- .np_iv_ad_regression(s)
    A <- make(w,w,c(.7,.6),0L,"w")
    C <- make(z,z,c(.6,.8),0L,"z")
    small <- make(w, w[1:96,,drop=FALSE], c(.7,.6), 0L, "w")
    expect_null(small[["sites"]])
    expect_length(A$sites$first, 4L)
    expect_length(C$sites$first, 12L)
    for (matched in c(TRUE,FALSE)) {
      o <- list(n=n, A=A, C=C, S=if (!matched) make(w,w,c(.8,.9),0L,"w"),
                P=C, J=function(v,transpose=FALSE) v, matched=matched,
                nested=FALSE, fixed=if (matched) z$x^2, d=FALSE)
      path <- .np_iv_ad_path(o, y, FALSE, c(1L,3L,7L), .3)
      fast <- path
      fast$fast <- .np_iv_site_plan(o, path)
      expect_true(is.function(fast$fast))
      expect_null(.np_iv_site_plan(o, list(tk=TRUE)))
      for (cases in list(1:32, 189:192)) {
        expect_equal(.np_iv_ad_panel(o, fast, cases),
                     .np_iv_ad_panel(o, path, cases), tolerance=1e-11)
      }
    }
  })
})
