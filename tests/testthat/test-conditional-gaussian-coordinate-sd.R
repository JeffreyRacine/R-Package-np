test_that("explicit Gaussian SD uses the full corrected coordinate variance", {
  d <- data.frame(x = seq(-1, 1, length.out = 65L))
  d$y <- cos(seq_len(nrow(d))) + d$x
  for (bw in list(npcdensbw, npcdistbw)) {
    b <- bw(y ~ x, data = d, bws = c(.4, .5), bandwidth.compute = FALSE)
    draw <- function(scope) plot(b, center = "bias-corrected", errors = "asymptotic",
        band = scope, interval = "sd", neval = 4L, gaussian.draws = 199L,
        output = "data", random.seed = 387L)
    all <- draw("all")
    s <- summary(all)$bands
    expect_identical(s$interval, rep("sd", 3L))
    expect_identical(s$reported_draws, c(NA_character_, "199", "199"))
    for (scope in s$band) {
      f <- as.data.frame(all, panel = 1L, target = 1L, band = scope)
      single <- as.data.frame(draw(scope), panel = 1L, target = 1L, band = scope)
      expect_equal(single[c("lower", "upper")], f[c("lower", "upper")], tolerance = 1e-11)
      expect_equal(f$upper - f$bias_corrected, f$bias_corrected - f$lower, tolerance = 1e-11)
      critical <- (f$upper - f$bias_corrected) / f$std_error
      expect_equal(critical, rep(critical[1L], nrow(f)), tolerance = 1e-10)
      if (scope == "pointwise") expect_equal(critical[1L], qnorm(.975), tolerance = 1e-10)
    }
  }
})

test_that("duplicated coordinates do not change a Gaussian SD critical value", {
  C <- matrix(c(1, .2, .2, 4), 2L)
  idx <- c(2L, 1L, 2L)
  for (cdf in c(FALSE, TRUE)) {
    run <- function(i) .np_with_seed(43L, .np_conditional_gaussian(
        c(.1, .7)[i], C[i, i, drop = FALSE], seq_along(i), 199L, .05, !duplicated(i), cdf))
    unique <- run(idx[1:2])
    repeated <- run(idx)
    for (scope in names(repeated$bands)) {
      expect_equal(repeated$bands[[scope]], unique$bands[[scope]][c(1L, 2L, 1L), , drop = FALSE])
    }
  }
})
