test_that("npreghat validates the formula of a saved bandwidth before computation", {
  if (!spawn_mpi_slaves()) skip("MPI slaves unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  d <- data.frame(x = seq(-1, 1, length.out = 24))
  d$y <- d$x^2 + sin(5 * d$x)
  f <- y ~ x
  bw <- npregbw(f, data = d, bws = .25, bandwidth.compute = FALSE)
  expect_error(npreghat(bw, formula = y ~ stop("unexpected RHS evaluation")),
               "npreghat: the supplied formula conflicts", fixed = TRUE)
  expect_error(npreghat(bw, formula = local(y ~ x)), "different environment")
  expect_error(npreghat(npreg(bw), formula = x ~ y),
               "npreghat: the supplied formula conflicts", fixed = TRUE)
  saved <- npreghat(bw)
  asserted <- npreghat(bw, formula = f)
  expect_identical(as.numeric(asserted), as.numeric(saved))
  expect_identical(dim(asserted), dim(saved))
})
