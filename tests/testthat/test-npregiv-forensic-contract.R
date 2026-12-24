iv_forensic_fixture <- function(n = 26L, seed = 20260721L) {
  set.seed(seed)
  w <- rnorm(n)
  v <- rnorm(n, sd = 0.22)
  z <- 0.45 * w + v
  y <- z^2 - 0.4 * v + rnorm(n, sd = 0.055)
  data.frame(y, z, w)
}

iv_forensic_skip_mpi_numerics <- function() {
  if ("npRmpi" %in% loadedNamespaces())
    skip("tests/validation/run_delegated_numerical_contract.R blocks 03-06 own installed MPI coverage")
}

test_that("IV scalar controls fail early and deterministically", {
  number <- getFromNamespace(".np_iv_validate_number", "npRmpi")
  integer <- getFromNamespace(".np_iv_validate_integer", "npRmpi")
  flag <- getFromNamespace(".np_iv_validate_flag", "npRmpi")
  expect_error(
    number(c(0.25, 0.5), "constant", 0, 1, TRUE, TRUE),
    "constant must be one finite number", fixed = TRUE
  )
  expect_error(
    integer(2.5, "iterate.max", 2),
    "iterate.max must be one integer", fixed = TRUE
  )
  expect_error(
    flag(c(TRUE, FALSE), "stop.on.increase"),
    "stop.on.increase must be TRUE or FALSE", fixed = TRUE
  )
  # The generic rejects obsolete arguments before any fit is dispatched.
  dat <- iv_forensic_fixture(8L)
  expect_error(
    npregivderiv(y = dat$y, z = dat$z, w = dat$w,
                 stop.on.increase = c(TRUE, FALSE)),
    "Obsolete IV controls for new fits: stop.on.increase", fixed = TRUE
  )
})

test_that("npregiv starting values and first-state replay are coherent", {
  iv_forensic_skip_mpi_numerics()
})

test_that("multivariate npregiv derivatives are coordinate-specific", {
  orders <- getFromNamespace(".np_iv_partial_orders", "npRmpi")
  expect_identical(orders(2L, 1L), diag(1L, 2L, 2L))
  expect_identical(orders(2L, 2L), diag(2L, 2L, 2L))
  iv_forensic_skip_mpi_numerics()
})

test_that("npregiv owns categorical kernels and bandwidth scaling arguments", {
  iv_forensic_skip_mpi_numerics()
})

test_that("npregivderiv evaluation is output-only and S3 accessors stay training-aligned", {
  iv_forensic_skip_mpi_numerics()
})
