test_that("saved plots report the block length used at each scope", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(743L)
  d <- data.frame(z = runif(120))
  d$y <- factor(rbinom(nrow(d), 1, plogis(3 * d$z - 1)))
  d$r <- sin(3 * d$z) + rnorm(nrow(d))
  fits <- list(npreg(r ~ z, data = d, regtype = "ll"),
               npconmode(y ~ z, data = d, probabilities = TRUE))
  for (fit in fits) {
    saved <- suppressWarnings(plot(fit, output = "data", neval = 9L,
      center = "bias-corrected", errors = "bootstrap", bootstrap = "fixed",
      boot.control = np_boot_control(blocklen = 5L), B = 199L, band = "all",
      random.seed = 883L))
    tab <- summary(unserialize(serialize(saved, NULL)))$bands
    expect_setequal(tab$band, c("pointwise", "simultaneous", "bonferroni"))
    expect_true(all(tab$resampling == "fixed"))
    expect_identical(as.integer(tab$block_length), rep(5L, nrow(tab)))
  }
  automatic <- suppressWarnings(plot(fits[[1L]], output = "data", neval = 9L,
    center = "bias-corrected", errors = "bootstrap", bootstrap = "geom",
    B = 199L, band = "all", random.seed = 883L))
  tab <- summary(automatic)$bands
  len <- unique(as.integer(tab$block_length))
  expect_length(len, 1L)
  expect_true(is.finite(len) && len >= 1L)
  replay <- suppressWarnings(plot(fits[[1L]], output = "data", neval = 9L,
    center = "bias-corrected", errors = "bootstrap", bootstrap = "geom",
    boot.control = np_boot_control(blocklen = len), B = 199L, band = "all",
    random.seed = 883L))
  expect_identical(replay$panels, automatic$panels)
})
