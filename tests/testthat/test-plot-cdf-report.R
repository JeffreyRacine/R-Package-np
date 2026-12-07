test_that("corrected CDF reporting distinguishes marginal percentiles from the joint maximum", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  d <- data.frame(x = qnorm(ppoints(120L)))
  bw <- npudistbw(dat = d, bws = 0.35, bandwidth.compute = FALSE)
  args <- list(x = bw, xdat = d, center = "bias-corrected", errors = "bootstrap",
               B = 199L, random.seed = 783L, neval = 9L, output = "data")
  named <- suppressWarnings(do.call(plot, c(args, list(interval = "percentile", band = "all"))))
  tab <- summary(unserialize(serialize(named, NULL)))$bands
  expect_identical(named$request$interval, "percentile")
  expect_setequal(tab$band, c("pointwise", "simultaneous", "bonferroni"))
  expect_true(all(grepl("score", tab$interval)))
  joint <- tab$band == "simultaneous"
  expect_false(any(grepl("percentile", tab$interval[joint])))
  expect_true(all(grepl("absolute CDF radius", tab$endpoint[joint])))
  expect_true(all(grepl("percentile", tab$endpoint[!joint])))
  expect_identical(named$panels[[1L]]$display$caption$construction, "cdf-score-protected")
  ordinary <- suppressWarnings(do.call(plot, args))
  expect_identical(summary(ordinary)$bands$interval, "normal-sd")
  expect_null(ordinary$panels[[1L]]$display$caption$construction)
})
