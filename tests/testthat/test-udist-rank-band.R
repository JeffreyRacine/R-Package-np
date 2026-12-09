test_that("rank limits use both ranks at an observation and neighbors between observations", {
  knots <- list(x = c(-1, 1), lower = c(.01, .2), upper = c(.8, .99))
  z <- .np_udist_rank_limits(knots, c(2, -1, 0, -2, 1))
  expect_identical(z$lower, c(.2, .01, .01, 0, .2))
  expect_identical(z$upper, c(1, .8, .99, .8, .99))
})

test_that("the independent rank band retains a separate inference owner and replay", {
  dat <- data.frame(x = seq(-2, 2, length.out = 200L))
  bw <- npudistbw(dat = dat, bws = .4, bandwidth.compute = FALSE)
  fit <- npudist(bws = bw, tdat = dat)
  p <- plot(fit, errors = "rank", output = "data")
  expect_equal(p$inference[[1L]]$calibration_details$local_level,
               .001702848672659285, tolerance = 1e-8)
  expect_identical(p$panels, plot(bw, errors = "rank", output = "data")$panels)
  expect_identical(summary(unserialize(serialize(p, NULL)))$bands, summary(p)$bands)
  one <- plot(fit, errors = "rank", neval = 1L, output = "data")
  limits <- one$panels[[1L]]$intervals
  expect_equal(nrow(limits), 1L)
  expect_gt(limits$upper, limits$lower)
  expect_silent(plot(one))
  expect_identical(summary(p)$bands$errors, "rank")
  expect_true(is.na(summary(p)$bands$reported_draws))
  expect_error(plot(fit, errors = "rank", bootstrap = "fixed"), "does not use")
  expect_error(plot(fit, errors = "rank", band = "pointwise"), "simultaneously")
  expect_error(plot(fit, errors = "rank", center = "bias-corrected"), "kernel center")
})

test_that("rank calibration agrees with the analytic two-observation rectangle", {
  for (alpha in c(.001, .05, .4)) {
    b <- .np_udist_rank_bounds(2L, alpha)
    # Both observations must be between the outer limits; exclude the two
    # squares where both lie left of L2 or right of U1.
    span <- b$upper[2L] - b$lower[1L]
    side <- b$lower[2L] - b$lower[1L]
    expect_equal(1 - span^2 + 2 * side^2, alpha, tolerance = 1e-10)
  }
  expect_equal(.np_udist_rank_bounds(1L, .1)$lower, .05)
})

test_that("rank calibration declines numerically indistinguishable confidence levels", {
  expect_error(.np_udist_rank_bounds(100000L, 1e-308), "rounds to one")
  expect_error(.np_udist_rank_bounds(100000L, 1e-19), "rounds to one")
})
