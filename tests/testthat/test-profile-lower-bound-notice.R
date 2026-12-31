test_that("search lower-bound reporting respects units and supplied bandwidths", {
  state <- list(type = "fixed", num.feval = 9, fval = 1,
                scale.factor.search.lower = 0.1)
  factors <- c(0.1, 0.1 + 0.1 * .Machine$double.eps, 0.10000001, 0.1)
  x <- c(TRUE, TRUE, TRUE, FALSE)
  expect_identical(.np_bw_lower_hits(state, factors, x), c(TRUE, TRUE, FALSE, FALSE))
  expect_false(any(.np_bw_lower_hits(c(state, list(pmethod = "Manual")), factors, x)))
  state$type <- "adaptive_nn"
  expect_false(any(.np_bw_lower_hits(state, factors, x)))
  state$type <- "fixed"
  state$num.feval <- 0
  expect_false(any(.np_bw_lower_hits(state, factors, x)))
  state$num.feval <- 3
  state$fval <- Inf
  expect_false(any(.np_bw_lower_hits(state, factors, x)))
})
