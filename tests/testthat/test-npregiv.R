test_that("npregiv basic functionality works", {
  # skip_on_cran()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")

  set.seed(42)
  n <- 100
  # Simple IV setup
  z <- runif(n) # instrument
  w <- z + rnorm(n, sd=0.1) # endogenous regressor
  y <- w^2 + rnorm(n, sd=0.1) # outcome
  
  on.exit(close_mpi_slaves(force=TRUE),add=TRUE)
  # Let's try a very small example
  model <- npRmpi_expect_warning_messages(
    npregiv(y=y, w=w, z=z, method="landweber-fridman", iterate.max=10),
    character()
  )
  
  expect_s3_class(model, "npregiv")
  expect_true("phi" %in% names(model))
  expect_false(is.null(model$call))
})

test_that("npregivderiv basic functionality works", {
  # skip_on_cran()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")

  set.seed(42)
  n <- 50
  z <- runif(n)
  w <- z + rnorm(n, sd=0.1)
  y <- z^2 + rnorm(n, sd=0.1)
  
  on.exit(close_mpi_slaves(force=TRUE),add=TRUE)
  # Just check if it runs
  model <- npRmpi_expect_warning_messages(
    npregivderiv(y=y, z=z, w=w, iterate.max=2),
    character()
  )
  expect_s3_class(model, "npregivderiv")
  expect_true("phi.prime" %in% names(model))
  expect_false(is.null(model$call))
})
