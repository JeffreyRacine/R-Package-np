test_that("class probability bands distinguish absent and constructed wild controls", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  d <- data.frame(z = seq(.01, .99, length.out = 120L))
  d$y <- factor(as.integer(abs(sin(seq_len(120L) * .72)) < .35 + .55 * d$z))
  bw <- npcdensbw(y ~ z, data = d, bws = c(.15, .2), bwscaling = FALSE,
                  bandwidth.compute = FALSE)
  fit <- npconmode(bws = bw, probabilities = TRUE)
  run <- function(...) plot(fit, center = "bias-corrected", view = "fixed", neval = 9L,
    errors = "bootstrap", B = 199L, output = "data", level = "1",
    random.seed = 883L, band = "all", ...)
  omitted <- run()
  constructed <- run(boot.control = np_boot_control())
  expect_true(all(summary(omitted)$bands$resampling == "rademacher"))
  expect_true(all(summary(constructed)$bands$resampling == "mammen"))
  expect_identical(omitted$panels,
                   run(boot.control = np_boot_control(wild = "rademacher"))$panels)
  expect_identical(constructed$panels,
                   run(boot.control = np_boot_control(wild = "mammen"))$panels)
  expect_false(identical(omitted$panels[[1L]]$intervals$lower, constructed$panels[[1L]]$intervals$lower))
  pairs <- run(bootstrap = "inid", interval = "sd")
  expect_true(all(summary(pairs)$bands$resampling == "inid"))
})
