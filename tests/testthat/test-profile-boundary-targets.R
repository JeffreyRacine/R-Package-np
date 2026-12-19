test_that("boundary density restores every pointwise field after repeated requests", {
  old <- options(np.profile.compress = FALSE)
  on.exit(options(old), add = TRUE)
  x <- rep((1:13) / 14, 4L)
  y <- rep(c(.15, .5, .17, .82, .15, .15), 4L)
  check <- function(queries, lower, upper) {
    at <- function(enabled) {
      options(np.profile.compress = enabled)
      npuniden.boundary(X = x, Y = queries, h = .09, a = lower, b = upper)
    }
    before <- at(FALSE)
    after <- at(TRUE)
    expect_identical(after, before)
    for (k in c("f", "F", "sd.f", "sd.F"))
      expect_length(after[[k]], length(queries))
  }
  check(y, 0, 1)
  check(rev(y), -Inf, Inf)
  check(setNames(y, seq_along(y)), -Inf, Inf)
  check(c(-0, y), 0, 1)
})
