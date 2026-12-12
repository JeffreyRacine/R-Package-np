test_that("ordered class scores use one named indicator and preserve the fitted curve", {
  g <- ordered(rep(c("high", "low", "mid"), c(6, 8, 4)), levels = c("low", "mid", "high"))
  dat <- data.frame(g, y = factor(c(rep("a", 6), rep("b", 8), "a", "b", "a", "b")))
  bw <- npcdensbw(y ~ g, data = dat, bws = c(.1, .2), regtype = "lc",
                  bandwidth.compute = FALSE, bwscaling = FALSE)
  fit <- npconmode(bw, probabilities = TRUE)
  saved <- plot(fit, errors = "score", level = "a", band = "all", output = "data")
  panel <- saved$panels[[1L]]
  pos <- match(levels(g), as.character(g))
  expect_equal(panel$values$estimate, unname(fit$probabilities[pos, "a"]))
  expect_identical(panel$values$bias_corrected, c(0, .5, 1))
  a <- subset(panel$intervals, band == "simultaneous")
  expect_identical(a$lower[1L], 0)
  expect_identical(a$upper[3L], 1)
  expected <- suppressWarnings(stats::prop.test(2, 4, conf.level = .95^(1/3), correct = FALSE))
  expect_equal(c(a$lower[2L], a$upper[2L]), as.double(expected$conf.int))
  expect_true(all(summary(saved)$bands$interval == "score"))
  expect_true(all(is.na(summary(saved)$bands$reported_draws)))
  expect_silent(plot(unserialize(serialize(saved, NULL))))

  effect <- plot(fit, errors = "score", level = "a", gradients = TRUE, band = "all", output = "data")
  meta <- effect$inference[[1L]]
  expect_identical(meta$contrast$lower_level, c("low", "mid"))
  expect_identical(meta$contrast$upper_level, c("mid", "high"))
  expect_identical(effect$panels[[1L]]$values$bias_corrected, c(.5, .5))
  t <- effect$panels[[1L]]$intervals
  expect_identical(t$lower[t$band == "simultaneous"], t$lower[t$band == "bonferroni"])
  expect_gt(t$upper[t$band == "simultaneous"][1L], t$upper[t$band == "pointwise"][1L])
  expect_error(plot(fit, errors = "score"), "response label")
  expect_error(plot(fit, errors = "score", level = "a", interval = "percentile"), "do not use")
  expect_error(plot(fit, errors = "score", level = "a", bootstrap = "fixed"), "do not use")
})
