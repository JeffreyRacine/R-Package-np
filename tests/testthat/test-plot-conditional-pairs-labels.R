test_that("protected conditional pairs bands retain their construction on omission", {
  set.seed(889L)
  d <- data.frame(x = seq(-1, 1, length.out = 55L))
  d$y <- d$x + rnorm(nrow(d))
  for (cdf in c(FALSE, TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    b <- make(y ~ x, data = d, bws = c(.4, .35), bandwidth.compute = FALSE)
    name <- if (cdf) "score-protected pairs" else "spacing-protected pairs"
    run <- function(...) plot(b, errors = "bootstrap", center = "bias-corrected",
        neval = 3L, B = 99L, output = "data", band = "all", ...)
    before <- .Random.seed
    z <- suppressWarnings(run())
    bands <- summary(z)$bands
    expect_true(all(bands$interval == name))
    expect_equal(nrow(bands), 3L)
    expect_error(run(interval = "percentile"), "protection beyond empirical percentiles")
    expect_identical(.Random.seed, before)
  }
})
