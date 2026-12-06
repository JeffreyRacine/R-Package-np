test_that("automatic single-index inference follows the verified fitted direction", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(832)
  d <- data.frame(x = rnorm(92), z = runif(92))
  d$y <- d$x + .45 * d$z + rnorm(92, sd = .5)
  bw <- npindexbw(y ~ x + z, data = d, regtype = "ll", nmulti = 1L)
  request <- function(object, ...) {
    plot(object, ..., output = "data", center = "bias-corrected", errors = "bootstrap",
         neval = 12L, B = 399L, random.seed = 88L, band = "all")
  }
  payload <- function(x) x$panels[[1L]][c("grid", "values", "intervals")]
  before <- .Random.seed
  auto <- request(bw)
  explicit <- request(bw, direction.refit = TRUE)
  expect_equal(payload(auto), payload(explicit), tolerance = 1e-10)
  expect_true(all(grepl("selected automatically", summary(auto)$bands$conditioning)))
  fixed <- suppressWarnings(request(bw, direction.refit = FALSE))
  wild <- suppressWarnings(request(bw, bootstrap = "wild"))
  expect_equal(payload(wild), payload(fixed), tolerance = 1e-10)
  manual <- suppressWarnings(npindexbw(y ~ x + z, data = d, regtype = "ll",
    bws = c(bw$beta, bw$bw), bandwidth.compute = FALSE))
  expect_identical(manual$pmethod, "Manual")
  expect_equal(payload(suppressWarnings(request(manual))),
               payload(suppressWarnings(request(manual, direction.refit = FALSE))), tolerance = 1e-10)
  bw$fval <- bw$fval + 1
  expect_warning(saved <- request(bw), "Keeping the fitted direction fixed")
  expect_equal(payload(saved), payload(fixed), tolerance = 1e-10)
  expect_true(all(grepl("Keeping the fitted direction fixed", summary(saved)$bands$conditioning)))
  expect_identical(.Random.seed, before)
})
