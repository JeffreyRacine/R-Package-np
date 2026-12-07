test_that("automatic fitted-shift median bands identify the joint correction", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(801L)
  d <- data.frame(z = runif(150))
  d$y <- sin(5 * d$z) + (.3 + d$z) * rnorm(nrow(d))
  f <- nplsqreg(y ~ z, data = d, tau = .5, regtype = "lp", degree = 1L,
                bernstein.basis = TRUE)
  request <- function(...) {
    plot(f, ..., output = "data", center = "bias-corrected", errors = "bootstrap",
         neval = 12L, B = 399L, random.seed = 88L)
  }
  before <- .Random.seed
  all.bands <- request(band = "all")
  info <- summary(all.bands)$bands
  expect_true(all(info$construction == "location-scale-linearized-pairs"))
  expect_true(all(grepl("joint influence", info$correction_uncertainty)))
  h <- all.bands$panels[[1L]]$intervals
  expect_setequal(unique(h$band), c("pointwise", "simultaneous", "bonferroni"))
  for (scope in unique(h$band)) {
    single <- request(band = scope)$panels[[1L]]$intervals
    expect_identical(single$lower, h$lower[h$band == scope])
    expect_identical(single$upper, h$upper[h$band == scope])
  }
  expect_identical(request()$panels, request(interval = "normal-sd")$panels)
  old <- suppressWarnings(request(bootstrap = "inid", band = "all"))
  expect_identical(old$panels[[1L]]$intervals,h)
  for (law in c("wild","inid","fixed","geom")) {
    ctrl <- if (law %in% c("fixed","geom")) np_boot_control(blocklen=5L) else np_boot_control()
    expect_warning(v <- request(bootstrap=law,boot.control=ctrl,interval="percentile",band="all"),
                   "limited draw resolution")
    info <- summary(v)$bands
    expect_true(all(info$interval=="percentile"))
    expect_true(all(info$resampling==if (law=="wild") "mammen" else law))
    expect_true(all(grepl("joint influence",info$correction_uncertainty)))
  }
  expect_identical(.Random.seed, before)
})
