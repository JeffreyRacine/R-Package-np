test_that("an empty local LP system is distinct from invalid input and one donor", {
  pkg <- environmentName(environment(npreg))
  count <- getFromNamespace(".np_inid_lp_rank_bounds", pkg)
  project <- getFromNamespace(".np_inid_lp_batch_project", pkg)
  # All three samples have positive global mass. Only the third has no support.
  counts <- cbind(c(1L, 1L, 1L), c(2L, 0L, 1L), c(0L, 0L, 3L))
  w <- c(1, 1, 0)
  x <- c(0, 1, 2)
  y <- c(2, 4, 6)
  ranks <- count(w, 2L, counts)
  expect_identical(ranks, c(2L, 1L, 0L))
  M <- crossprod(counts, w * cbind(1, x, x*x))
  Z <- crossprod(counts, (w*y) * cbind(1, x))
  rhs <- c(1, 0)
  mass <- colSums(counts)
  expect_true(all(is.finite(project(M[1:2, ], Z[1:2, ], rhs, mass[1:2],
                                    rank.bounds = ranks[1:2]))))
  expect_error(project(M, Z, rhs, mass, rank.bounds = ranks),
               "system 3 in this batch: no local support", fixed = TRUE)
  expect_error(project(M, Z, rhs, mass), "invalid input", fixed = TRUE)
  expect_error(project(M, Z, rhs, c(3, 3, 0), rank.bounds = ranks),
               "positive finite values", fixed = TRUE)
})
