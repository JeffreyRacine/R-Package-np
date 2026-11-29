test_that("npsigtest validates the formula of a saved bandwidth before computation", {
  if (!spawn_mpi_slaves()) skip("MPI slaves unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  d <- data.frame(x = seq(-1, 1, length.out = 24))
  d$y <- d$x^2 + sin(5 * d$x)
  f <- y ~ x
  bw <- npregbw(f, data = d, bws = .25, bandwidth.compute = FALSE)
  expect_error(npsigtest(bw, formula = y ~ stop("unexpected RHS evaluation")),
               "npsigtest: the supplied formula conflicts", fixed = TRUE)
  expect_error(npsigtest(bw, formula = local(y ~ x)), "different environment")
  expect_error(npsigtest(npreg(bw), formula = x ~ y),
               "npsigtest: the supplied formula conflicts", fixed = TRUE)
  method <- getS3method("npsigtest", "rbandwidth")
  expect_error(method(bw, xdat = d["x"], ydat = d$y, formula = x ~ y),
               "npsigtest: the supplied formula conflicts", fixed = TRUE)
  saved <- npsigtest(bw, B = 9L, random.seed = 81L)
  asserted <- npsigtest(bw, formula = f, B = 9L, random.seed = 81L)
  expect_identical(asserted$In, saved$In)
  expect_identical(asserted$In.bootstrap, saved$In.bootstrap)
  expect_identical(asserted$P, saved$P)
  # Under Bootstrap II each restricted refit selects its own bandwidths.
  d$z <- cos(7 * d$x)
  full <- y ~ x + z
  both <- npregbw(full, data = d, bws = c(.25, .35), regtype = "ll",
                  bandwidth.compute = FALSE)
  run <- function(...)
    npsigtest(both, index = 2L, B = 9L, boot.method = "iid", boot.type = "II",
              random.seed = 81L, ...)
  reference <- run()
  asserted <- run(formula = full)
  expect_identical(asserted$In.bootstrap, reference$In.bootstrap)
  expect_identical(asserted$P, reference$P)
  null <- run(formula = NULL)
  expect_identical(null$In.bootstrap, reference$In.bootstrap)
  expect_identical(null$P, reference$P)
})
