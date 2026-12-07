test_that("explicit structural SD retains the calibration on the plotted target", {
  x <- seq(-1, 1, length.out = 66)
  d <- data.frame(x = x, z = sin(9*x), y = x + cos(9*x) + sin(37*x))
  b <- npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", regtype = "ll",
                 bandwidth.compute = FALSE, bws = .35)
  fit <- npplreg(b, se = TRUE)
  for (method in c("asymptotic","bootstrap")) {
    a <- list(x = fit, errors = method, center = "bias-corrected", band = "all",
              interval = "sd", perspective = FALSE, neval = 4L, output = "data",
              random.seed = 121L, sub = "My structural fit")
    if (method == "bootstrap") a$B <- 199L else a$gaussian.draws <- 199L
    result <- suppressWarnings(do.call(plot,a))
    expect_identical(unique(summary(result)$bands$interval), "sd")
    for (p in result$panels) {
      expect_identical(p$display$caption$construction, "structural-sd")
      expect_true(p$display$caption$suppressed)
      expect_identical(p$display$graphics$sub, "My structural fit")
      for (target in unique(p$values$target_id)) {
        v <- p$values$bias_corrected[p$values$target_id == target]
        ints <- p$intervals[p$intervals$target_id == target, ]
        for (scope in unique(ints$band)) {
          s <- ints[ints$band == scope, ]
          expect_equal((s$upper + s$lower)/2, v, tolerance = 1e-12)
        }
      }
    }
  }
})
