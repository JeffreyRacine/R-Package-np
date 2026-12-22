test_that("tied IV training grids keep first occurrences and complete donors", {
  z <- seq_len(1025)
  z[c(21, 513, 1025)] <- z[c(20, 512, 1024)]
  s <- list(response = z, design = list(z = rev(z), w = z),
            selection = list(method = "landweber-fridman"))
  plan <- .np_iv_tied_plan(s, z, FALSE, FALSE)
  expect_identical(plan$tracked, c(20L, 21L, 512L, 513L, 1024L, 1025L))
  expect_identical(plan$first[513], 512L)
  expect_identical(sum(plan$distinct), 1022L)
  x <- matrix(0, length(plan$tracked), plan$n)
  x[, 1L] <- 1
  result <- list(value = z, squares = rep(1, plan$n), ties = x)
  expect_identical(.np_iv_tied_check(plan, result, z), rep(1, 1022L))
  # Equal norms cannot certify equality of the donor rows.
  result$ties[4L, c(1L, plan$n)] <- c(0, 1)
  result$squares[1025] <- 0
  expect_error(.np_iv_tied_check(plan, result, z), "distinct case contributions")
  expect_error(.np_iv_tied_check(plan, result, 2*z), "displayed IV target")
  result$ties <- x
  result$squares[1L] <- 0
  expect_error(.np_iv_tied_check(plan, result, z), "positive residual variation")
  expect_null(.np_iv_tied_plan(s, z, FALSE, TRUE))
  expect_null(.np_iv_tied_plan(s, z[-1L], FALSE, FALSE))
  s$design$z <- z <- rep(1:2, c(1024, 1))
  expect_null(.np_iv_tied_plan(s, z, FALSE, FALSE))
})
