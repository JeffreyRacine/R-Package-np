test_that("a frozen direct pilot requests only the needed polynomial order", {
  at <- c(3, 2, 1, 2)
  x <- seq_len(8L)
  visited <- integer()
  make <- function(order) {
    force(order)
    visited <<- c(visited, order)
    function(i) outer(at[i], x, function(a, b) a + b * (order + 1))
  }
  for (p in c(1:5, .np_glp_degree_hard_max)) for (g in 0:1) {
    visited <- integer()
    action <- .np_iv_ad_scalar(x, at, p, g, make, function() NULL,
                               actions.only = TRUE)
    expect_identical(visited, g)
    visited <- integer()
    full <- .np_iv_ad_scalar(x, at, p, g, make, function() NULL)
    expect_identical(visited, 0L:p)
    expect_identical(action$rows(1:4), full$rows(1:4))
    expect_true(is.function(full$panel))
  }
})

test_that("only supported frozen scalar direct operators omit other orders", {
  stage <- .np_iv_ad_regression
  env <- new.env(parent = environment(stage))
  environment(stage) <- env
  env$.np_iv_ad_scalar <- function(x, at, p, g, make, positive,
                                    actions.only = FALSE) actions.only
  h <- list(type = "fixed", ckertype = "gaussian", ckerorder = 2L,
            ckerbound = "none", bernstein.basis = TRUE)
  tx <- data.frame(z = 1:5)
  action <- function(p, a, ..., dots = list()) {
    s <- list(family = "npregivderiv", smoothing = list(degree = p), dots = dots)
    stage(s, a)(tx, tx, utils::modifyList(h, list(...)), 1L, "z")
  }
  for (p in c(1:5, .np_glp_degree_hard_max)) {
    expect_true(action(p, TRUE))
    expect_false(action(p, FALSE))
    expect_false(action(p, TRUE, type = "adaptive_nn"))
    expect_false(action(p, TRUE, type = "generalized_nn"))
    expect_false(action(p, TRUE, ckerorder = 4L))
    expect_false(action(p, TRUE, ckertype = "epanechnikov"))
    expect_false(action(p, TRUE, ckerbound = "fixed"))
    expect_false(action(p, TRUE, dots = list(ckerorder = 2L)))
  }
  for (p in c(2:5, .np_glp_degree_hard_max))
    expect_false(action(p, TRUE, bernstein.basis = FALSE))
})
