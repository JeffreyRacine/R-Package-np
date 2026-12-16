test_that("frozen level rows omit the ancillary slope only on the action path", {
  x <- seq_len(8L)
  at <- c(1L, 4L, 7L)
  visited <- integer()
  make <- function(k) {
    visited <<- c(visited, k)
    function(i) outer(at[i], x, function(a, b) as.numeric(a == b))
  }
  action <- .np_iv_ad_scalar(x, at, 1L, 0L, make, function() NULL,
                             actions.only = TRUE)
  expect_identical(visited, 0L)
  full <- .np_iv_ad_scalar(x, at, 1L, 0L, make, function() NULL)
  expect_identical(visited, c(0L, 0L, 1L))
  expect_identical(action$rows(1:3), full$rows(1:3))
  expect_true(is.function(full$panel))
})

test_that("finite LF scores equal independent restarts for both factor types", {
  y <- c(1, 2, -1, 1, -1, 3, 1, 2, 4)
  wrap <- function(x) {
    K <- outer(as.integer(x), as.integer(x), function(i, j) ifelse(i == j, 1, .1))
    list(n = length(y), m = length(y), rows = function(i) K[i, , drop = FALSE])
  }
  for (ord in c(TRUE, FALSE)) {
    z <- factor(rep(1:3, 3), ordered = ord)
    o <- .np_iv_fd_operator(.np_iv_fd_geometry(z), wrap(rep(1:3, each = 3)),
                            wrap(z), q = rep(1, 9))
    steps <- c(1L, 3L, 7L)
    make <- function(k) .np_iv_fd_system(o, FALSE, k, .5 / o$L)
    last <- make(7L)
    for (i in c(1L, 5L, 9L)) {
      restart <- function(k) {
        sys <- make(k)
        .np_iv_fd_score(o, sys, sys$state(y), i)$d
      }
      scores <- .np_iv_fd_score(o, last, last$state(y), i, steps)
      expect_identical(scores, do.call(cbind, lapply(steps, restart)))
    }
  }
})
