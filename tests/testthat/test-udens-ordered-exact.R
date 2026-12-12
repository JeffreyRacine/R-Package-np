test_that("ordered mass bands use the complete prespecified support", {
  lev <- c("low", "middle", "high", "other")
  dat <- data.frame(z = ordered(rep(lev[c(1, 3, 1)], 8), levels = lev))
  bw <- npudensbw(~ z, data = dat, bws = .2, bandwidth.compute = FALSE)
  fit <- npudens(bw)
  saved <- plot(fit, errors = "exact-binomial", support = lev, band = "all", output = "data")
  p <- saved$panels[[1L]]
  expect_identical(saved$request$support, lev)
  expect_equal(p$values$bias_corrected, c(2/3, 0, 1/3, 0))
  expect_identical(saved$inference[[1L]]$calibration_details$success, c(16L, 0L, 8L, 0L))
  expect_true(all(summary(saved)$bands$interval == "exact-binomial"))
  expect_equal(sort(vapply(saved$coverage_families, function(f) nrow(f$members), integer(1L))),
               c(rep(1L, 4), 4L, 4L), ignore_attr = TRUE)
  bounds <- function(sc) {
    d <- p$intervals
    as.matrix(d[d$band == sc, c("lower", "upper")])
  }
  joint <- bounds("simultaneous")
  expect_identical(unname(joint), unname(bounds("bonferroni")))
  expect_true(all(joint[c(2, 4), 1] == 0 & joint[c(2, 4), 2] > 0))
  expect_true(joint[2, 2] > bounds("pointwise")[2, 2])
  expect_identical(plot(fit, support = lev, errors = "exact-binomial", output = "data")$request$band,
                   "pointwise")
  expect_error(plot(fit, errors = "exact-binomial"), "support")
  expect_error(plot(fit, errors = "exact-binomial", support = rev(lev)), "support")
  expect_error(plot(fit, errors = "exact-binomial", support = lev[c(1, 3)]), "support")
  expect_error(plot(fit, errors = "exact-binomial", support = lev, center = "estimate"), "center")
  expect_error(plot(fit, errors = "exact-binomial", support = lev, bootstrap = "inid"), "bootstrap")
  expect_error(plot(fit, errors = "exact-binomial", support = lev, alpha = 0), "alpha")
  ext <- npudens(bw, newdata = dat[1:3, , drop = FALSE])
  expect_error(plot(ext, errors = "exact-binomial", support = lev), "training fit")
})
