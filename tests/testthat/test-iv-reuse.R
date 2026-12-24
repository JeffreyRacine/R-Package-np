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

test_that("training slopes use both saved polynomial stages", {
  z <- seq(-1, 1, length.out = 24L)
  s <- list(family = "npregiv", smoothing = list(degree = 1L), dots = list(),
            design = list(z = data.frame(z), w = data.frame(w = z + z^3)),
            controls = list(start.from = "Eyz", smooth.residuals = TRUE),
            path = list(bw.E.y.w = .6, bw.E.y.z = .35, bw.resid.w = matrix(.5),
                        bw.resid.fitted.w.z = matrix(.7)))
  .np_iv_ad_local({
    full <- .np_iv_ad_build(s)
    expect_true(is.function(full$P[["first"]]))
    expect_true(is.function(full$C[["first"]]))
    rebuild <- full
    rebuild$P$first <- rebuild$C$first <- NULL
    ref <- .np_iv_ad_target(rebuild, rebuild$z, 1L, TRUE)
    full$pilot <- full$reverse <- function(...) stop("unexpected rebuild")
    score <- .np_iv_ad_target(full, full$z, 1L, TRUE)
    for (stage in c("P", "C")) {
      j <- c(4L, 2L, 4L)
      expect_identical(score[[stage]]$rows(j), ref[[stage]]$rows(j))
      expect_identical(score[[stage]]$panel(j)(z^2), ref[[stage]]$panel(j)(z^2))
    }
    full$C$first <- NULL
    expect_error(.np_iv_ad_target(full, full$z, 1L, TRUE), "unexpected rebuild")

    frozen <- .np_iv_ad_build(s, actions.only = TRUE)
    frozen$pilot <- frozen$reverse <- function(...) stop("unexpected rebuild")
    target <- .np_iv_ad_target(frozen, frozen$z, 1L, TRUE)
    i <- c(4L, 2L, 4L)
    expect_identical(target$P$rows(i), ref$P$rows(i))
    expect_identical(target$C$rows(i), ref$C$rows(i))
    expect_error(.np_iv_ad_target(frozen, frozen$z, 1L, FALSE), "unexpected rebuild")

    s$controls$starting.values <- z^2
    supplied <- .np_iv_ad_build(s, actions.only = TRUE)
    expect_null(supplied$P)
    expect_null(supplied$C[["first"]])
  })
})
