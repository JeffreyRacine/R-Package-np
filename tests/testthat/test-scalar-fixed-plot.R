test_that("a supplied scalar median uses corrected pairs when interval is omitted", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.plot.progress = FALSE)
  on.exit(options(old), add = TRUE)
  j <- seq_len(110L)
  x <- seq(-1, 1, length.out = length(j))
  scale <- exp(-.6 - .3 * x)
  shift <- .65
  a <- data.frame(x, y = sin(x) + scale * cos(9 * j))
  b <- transform(a, y = y + qnorm(shift) * scale)
  fit <- function(d, probability) {
    nplsqreg(nplsqregbw(bws = y ~ x, data = d, bw = .24, tau = .5,
                        delta = probability, scale = scale, regtype = "ll",
                        bandwidth.compute = FALSE))
  }
  supplied <- fit(a, shift)
  fixed <- fit(b, .5)
  expect_equal(supplied$bws$qdat, fixed$bws$qdat, tolerance = 1e-12)
  for (g in c(FALSE, TRUE)) {
    args <- list(errors = "bootstrap", center = "bias-corrected", output = "data",
                 B = 399L, neval = 9L, gradients = g)
    set.seed(419)
    before <- .Random.seed
    z <- do.call(plot, c(list(x = supplied), args))
    expect_identical(.Random.seed, before)
    expect_equal(nrow(z$panels[[1L]]$grid), 9L)
    limits <- z$panels[[1L]]$intervals
    expect_true(nrow(limits) == 9L && all(is.finite(limits$lower),
                                        is.finite(limits$upper),
                                        limits$lower <= limits$upper))
    selected <- summary(z)$bands
    expect_true(nrow(selected) > 0L)
    expect_true(all(selected$interval_argument == "omitted"))
    expect_true(all(selected$interval == "symmetric-sd"))
    expect_true(all(selected$construction == "iterated"))
    explicit <- do.call(plot, c(list(x = supplied, bootstrap = "inid",
                                     interval = "symmetric-sd"), args))
    oracle <- do.call(plot, c(list(x = fixed, interval = "symmetric-sd"), args))
    expect_identical(z$panels, explicit$panels)
    expect_equal(z$panels[[1L]]$values, oracle$panels[[1L]]$values, tolerance = 1e-10)
    expect_equal(z$panels[[1L]]$intervals, oracle$panels[[1L]]$intervals, tolerance = 1e-10)
    expect_identical(.Random.seed, before)
  }
})
