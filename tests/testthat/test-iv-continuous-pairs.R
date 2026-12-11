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
