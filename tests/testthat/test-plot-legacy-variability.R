test_that("explicit legacy centering preserves the historical variability disclosure", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  d <- data.frame(x = seq(-1, 1, length.out = 110L))
  d$y <- sin(3 * d$x) + 0.2 * cos(seq_len(nrow(d)))
  fits <- list(
    npreg(npregbw(y ~ x, data = d, bws = .37, regtype = "ll", bandwidth.compute = FALSE)),
    npudens(npudensbw(~ x, data = d, bws = .41, bandwidth.compute = FALSE)),
    npudist(npudistbw(~ x, data = d, bws = .41, bandwidth.compute = FALSE))
  )
  controls <- list(np_bias_control, np_udens_bias_control, np_udist_bias_control)
  for (i in seq_along(fits)) {
    run <- function(...) plot(fits[[i]], errors = "bootstrap", center = "bias-corrected",
      band = "all", neval = 5L, B = 199L, random.seed = 589L, output = "data", ...)
    control <- controls[[i]](construction = "legacy")
    set.seed(272L)
    before <- .Random.seed
    if (i == 1L) {
      expect_warning(z <- run(bias.control = control), "ordinary bootstrap spread")
    } else {
      expect_no_warning(z <- run(bias.control = control))
    }
    expect_identical(.Random.seed, before)
    bands <- summary(z)$bands
    expect_equal(nrow(bands), 3L)
    expect_true(all(grepl("Correction uncertainty is omitted", bands$correction_uncertainty)))
    expect_identical(summary(unserialize(serialize(z, NULL)))$bands, bands)
    expect_error(run(bias.control = control, interval = "percentile"),
                 "requires the estimated correction")
    retired <- np_boot_control()
    retired$calibration <- "legacy"
    expect_error(run(boot.control = retired), "rebuild boot.control")
  }
})
