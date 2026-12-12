test_that("ordered CDF intervals cover the declared fixed threshold family", {
  dat <- data.frame(y = c(1, 2, -1, 0, 0, 2, -2, 1, 3),
    g = ordered(rep(c("M", "H", "L"), 3L), levels = c("L", "M", "H")))
  bw <- npcdistbw(y ~ g, data = dat, bws = c(.2, .15), bwscaling = FALSE,
                  bandwidth.compute = FALSE, regtype = "lc")
  fit <- npcdist(bw)
  threshold <- c(1, -0.5)
  saved <- plot(fit, errors = "exact-binomial", thresholds = threshold, band = "all", output = "data")
  expect_identical(saved$request$thresholds, threshold)
  expect_true(all(vapply(saved$inference, function(x) sum(x$calibration_details$size) == nrow(dat), logical(1L))))
  for (j in seq_along(threshold)) {
    panel <- saved$panels[[j]]
    expect_equal(panel$values$bias_corrected, as.numeric(tapply(dat$y <= threshold[j], dat$g, mean)))
    expect_equal(saved$inference[[j]]$threshold, threshold[j])
    expect_true(all(panel$intervals$lower >= 0 & panel$intervals$upper <= 1))
  }
  expect_equal(sort(vapply(saved$coverage_families, function(f) nrow(f$members), integer(1L))),
               c(rep(1L, 6), 6L, 6L), ignore_attr = TRUE)
  expect_true(all(summary(saved)$bands$interval == "exact-binomial"))
  expect_error(plot(fit, errors = "exact-binomial"), "thresholds")
  expect_error(plot(fit, errors = "exact-binomial", thresholds = c(0, 0)), "distinct")
  expect_error(plot(fit, errors = "exact-binomial", thresholds = 0, gradients = TRUE), "levels")
  expect_error(plot(fit, errors = "exact-binomial", thresholds = 0, center = "estimate"), "center")
})
