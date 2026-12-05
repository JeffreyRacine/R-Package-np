test_that("cubic conditional CDF bands reuse the fitted rows and preserve explicit pairs", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)
  set.seed(6161)
  x <- seq(0, 1, length.out = 101L)
  d <- data.frame(x = x, y = sin(4*x) + rnorm(length(x), sd = .5))
  make <- function(h) npcdistbw(y ~ x, data = d, bws = c(.3, h),
    bandwidth.compute = FALSE, regtype = "lp", degree = 3L, bernstein.basis = TRUE)
  run <- function(b, ...) plot(npcdist(bws = b, data = d), errors = "bootstrap",
    center = "bias-corrected", neval = 3L, xtrim = 0, B = 99L, output = "data", ...)
  b <- make(.18)
  expect_true(.np_conditional_lp_eligible(b))
  bad <- b
  bad$bernstein.basis <- FALSE
  expect_false(.np_conditional_lp_eligible(bad))
  before <- .Random.seed
  z <- run(b, perspective = TRUE, band = "simultaneous")
  expect_identical(.Random.seed, before)
  expect_identical(summary(z)$bands$resampling, "conditional-pilot")
  expect_equal(unname(z$inference[[1L]]$fitted_rows["anchored"]), 1)
  expect_match(summary(z)$bands$conditioning, "Maximum fitted ridge")
  expect_gt(unname(run(make(.0005), perspective = TRUE, band = "simultaneous")$inference[[1L]]$fitted_rows["max.ridge"]), 0)
  expect_equal(unname(run(make(1e5), perspective = TRUE, band = "simultaneous")$inference[[1L]]$fitted_rows["constant"]), 1)
  warnings <- character()
  old <- withCallingHandlers(run(b, perspective = FALSE, bootstrap = "inid"),
    warning = function(w) {
      if (grepl("ordinary bootstrap spread", conditionMessage(w), fixed = TRUE)) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    })
  expect_length(warnings, 1L)
  expect_true(all(summary(old)$bands$resampling == "inid"))
  expect_true(all(grepl("omitted", summary(old)$bands$correction_uncertainty)))
})

test_that("fixed Gaussian linear quantile inversion preserves the requested fits", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)
  set.seed(6161)
  d <- data.frame(x = runif(90))
  d$y <- sin(4*d$x) + rnorm(90, sd = .5)
  run <- function(type) {
    b <- if (type == "ll")
      npcdistbw(y ~ x, data = d, bws = c(.25, .2), bandwidth.compute = FALSE, regtype = "ll")
    else
      npcdistbw(y ~ x, data = d, bws = c(.25, .2), bandwidth.compute = FALSE,
                regtype = "lp", degree = 1L, bernstein.basis = type == "bernstein")
    f <- npqreg(bws = b, data = d, tau = .5)
    p <- plot(f, errors = "bootstrap", center = "bias-corrected", band = "simultaneous",
              neval = 4L, B = 99L, output = "data")
    p$panels[[1L]][c("values", "intervals")]
  }
  reference <- run("bernstein")
  expect_equal(run("ll"), reference, tolerance = 1e-8)
  expect_equal(run("raw"), reference, tolerance = 1e-8)
})
