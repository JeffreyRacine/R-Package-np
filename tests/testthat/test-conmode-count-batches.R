test_that("fixed LC class probability batches reproduce expanded donor samples", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(491)
  x <- data.frame(z = rnorm(75))
  y <- data.frame(label = factor(rep(letters[1:3], 25)))
  e <- data.frame(z = c(.1, -.2, .1))
  fit <- npconmode(label ~ z, data = cbind(x, y), probabilities = TRUE)
  lev <- levels(y$label)
  prob <- function(i) .np_plot_conmode_probability_matrix(
    fit, x[i, , drop = FALSE], y[i, , drop = FALSE], e, lev)$probabilities[, 2L]
  t0 <- prob(seq_len(nrow(x)))
  counts <- rmultinom(5L, nrow(x), rep(1, nrow(x)))
  counts[, 1L] <- rep(c(2L, 1L, 0L), 25L)
  expected <- t(apply(counts, 2L, function(k) prob(rep.int(seq_along(k), k))))
  used <- 0L
  owner <- .np_plot_conmode_bootstrap_values_chunked
  local_mocked_bindings(
    .np_plot_conmode_boot_counts = function(...) counts,
    .np_plot_conmode_bootstrap_values_chunked = function(...) {
      used <<- used + 1L
      owner(...)
    }, .package = "npRmpi")
  before <- .Random.seed
  result <- .np_plot_conmode_bootstrap_values(fit, x, y, e, lev[2L], lev,
                                               t0, ncol(counts), "inid", NULL)
  expect_identical(used, 1L)
  expect_identical(before, .Random.seed)
  expect_equal(unname(result$t), unname(expected), tolerance = 1e-10)
  expect_equal(result$t0, t0)
})
