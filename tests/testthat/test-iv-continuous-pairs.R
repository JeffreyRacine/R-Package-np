test_that("continuous IV pairs refit the level and its correction at fixed tuning", {
  set.seed(61919)
  w <- rnorm(64)
  v <- rnorm(64)
  z <- .85 * w + sqrt(1 - .85^2) * v
  y <- sin(z) + .35 * v + rnorm(64, sd = .3)
  at <- seq(-1.1, 1.1, length.out = 5L)
  fit <- npregiv(y, z, w, zeval = at, method = "Landweber-Fridman", nmulti = 1L)
  rng <- .Random.seed
  saved <- suppressWarnings(plot(fit, errors = "bootstrap", center = "bias-corrected",
    bootstrap = "inid", interval = "sd", band = "all", output = "data", B = 39L))
  expect_identical(.Random.seed, rng)
  expect_equal(saved$panels[[1L]]$values$estimate, as.numeric(fit$phi.eval), tolerance = 1e-7)
  expect_identical(names(saved$inference$iv_pairs$components), c("pointwise", "simultaneous", "bonferroni"))
  expect_equal(nrow(saved$panels[[1L]]$intervals), 15L)
  expect_match(saved$inference$iv_pairs$conditioning, "regularization path")
  expect_match(saved$inference$iv_pairs$correction_uncertainty, "re-estimated")
  expect_identical(summary(saved)$bands$interval, rep("sd", 3L))
  expect_identical(plot(fit, output = "data")$request$errors, "none")
})

test_that("Landweber pairs use certified local rows for isolated donors", {
  set.seed(84310038L)
  w <- rnorm(100L)
  v <- rnorm(100L)
  z <- .85 * w + sqrt(1 - .85^2) * v
  y <- sin(z) + .4 * v
  tuning <- npregivbw(y, z = z, w = w, regtype = "ll", method = "Landweber-Fridman",
    bw = list(bw.E.y.w = .8, bw.E.y.z = .41, bw.resid.w = matrix(1.2),
              bw.resid.fitted.w.z = matrix(.19), norm.index = 1L))
  grid <- seq(min(z), max(z), length.out = 50L)
  set.seed(42L)
  draws <- replicate(3L, sample.int(length(y), replace = TRUE))[, 2:3, drop = FALSE]
  for (gradient in c(FALSE, TRUE)) {
    batch <- .np_iv_plot_batch(tuning, grid, gradient, NULL, draws)
    expect_true(all(batch$valid) && length(batch$valid) == ncol(draws))
    for (j in seq_len(ncol(draws))) {
      sample <- .np_iv_plot_subset(tuning, draws[, j])
      reference <- .np_iv_plot_curve_value(sample, grid, gradient, NULL)
      expect_equal(as.numeric(batch$value[j, ]), reference, tolerance = 1e-7)
    }
  }
})
