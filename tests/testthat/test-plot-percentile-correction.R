test_that("explicit corrected percentiles require variation of the estimated correction", {
  set.seed(617L)
  d <- data.frame(x = seq(0, 1, length.out = 65L))
  d$y <- sin(3 * d$x) + rnorm(nrow(d), sd = 0.3)
  b <- npcdistbw(y ~ x, data = d, bws = c(.24, .20),
                 bandwidth.compute = FALSE, regtype = "lp",
                 degree = 2L, bernstein.basis = TRUE)
  f <- npcdist(bws = b, data = d)
  run <- function(obj, ...) plot(obj, errors = "bootstrap", center = "bias-corrected",
                                B = 99L, neval = 3L, output = "data", ...)
  before <- .Random.seed
  for (obj in list(f,b))
    expect_error(run(obj, band = "all", interval = "percentile", bootstrap = "inid"),
                 "estimated correction to vary across bootstrap draws", fixed = TRUE)
  expect_identical(.Random.seed,before)
  pct <- suppressWarnings(run(f, band = "all", interval = "percentile",
                              bootstrap = "conditional-pilot"))
  expect_true(all(summary(pct)$bands$resampling == "conditional-pilot"))
  expect_true(all(summary(pct)$bands$interval == "percentile"))
  expect_identical(.Random.seed,before)
})

test_that("ordinary spread is reported only for the computation that emits it", {
  ordinary <- function() .np_plot_bootstrap_center("bias-corrected", 3, matrix(c(2, 3, 4)))
  expect_error(.np_plot_spread_notice(ordinary(), require.correction = TRUE),
               "Only ordinary bootstrap spread is available", fixed = TRUE)
  corrected <- .np_plot_spread_notice(17, require.correction = TRUE)
  expect_identical(corrected,17)
})
