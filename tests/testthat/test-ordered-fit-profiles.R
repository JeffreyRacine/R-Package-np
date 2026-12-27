test_that("fixed kernels distinguish explanatory and joint donor profiles", {
  saved <- options(np.profile.compress = TRUE)
  on.exit(options(saved), add = TRUE)
  x <- list(c(0, 1, 0, 0, 1))
  y <- list(c(3, 5, 4, 3, 6))
  o <- list(int_do_tree = DO_TREE_NO, BANDWIDTH_den_extern = BW_FIXED,
            num_xcon = 1L, num_ycon = 1L, num_xuno = 0L, num_yuno = 0L,
            num_xord = 0L, num_yord = 0L, gradients = FALSE, no.exy = TRUE,
            densOrDist = NP_DO_DENS)
  b <- list(cxkertype = "gaussian", cykertype = "gaussian",
            cxkerorder = 2L, cykerorder = 2L, cxkerbound = "none", cykerbound = "none")
  plan <- function() .np_conditional_rows(b, o, REGTYPE_LP0, x, y, x, y, NULL)
  rows <- plan()
  want <- list(c(1L, 2L, 1L, 1L, 2L), c(1L, 2L, 3L, 1L, 4L))
  expect_identical(rows$query$id, want[[2L]])
  expect_identical(rows$donor, want)
  opts <- .np_fit_options(o, rows, ".np.conditional.donors")
  expect_identical(attr(opts, ".np.conditional.donors"), want)
  o$no.exy <- FALSE
  x <- list(seq_len(5L))
  q <- .np_conditional_rows(b, o, REGTYPE_LP0, x, y, list(c(0, 0)), list(c(1, 1)), NULL)
  expect_identical(q$query$id, c(1L, 1L))
  expect_null(q$donor)
  expect_error(.np_fit_partition(list(c(1, Inf)), "npcdens", "evaluation"),
               "npcdens.*2 evaluation.*np.profile.compress=FALSE")
  options(np.profile.compress = FALSE)
  expect_identical(plan(), list(query = NULL))
})

test_that("marginal training uses the physical donor ids for evaluation", {
  saved <- options(np.profile.compress = TRUE)
  on.exit(options(saved), add = TRUE)
  b <- list(ckertype = "gaussian", ckerorder = 2L, ckerbound = "none")
  o <- list(int_do_tree = DO_TREE_NO, BANDWIDTH_den_extern = BW_FIXED,
            num_con = 1L, num_uno = 0L, num_ord = 0L, no.e = TRUE,
            densOrDist = NP_DO_DIST)
  x <- list(c(1, 3, 1, 2))
  y <- .np_marginal_rows(b, o, x, x, NULL)
  expect_identical(y$query$id, c(1L, 2L, 1L, 3L))
  expect_identical(y$donor, y$query$id)
  o$int_do_tree <- DO_TREE_YES
  expect_identical(.np_marginal_rows(b, o, x, x, NULL), list(query = NULL))
})
