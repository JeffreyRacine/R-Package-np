test_that("ordered class bands resample the correction and protect sparse counts", {
  g <- ordered(rep(c("a", "b", "c", "d"), c(1, 3, 10, 86)),
               levels = c("b", "d", "a", "c", "unused"))
  y <- factor(c("hi", "lo", "hi", "lo", rep(c("lo", "hi"), 48)))
  data <- data.frame(g, y)
  bw <- npcdensbw(y ~ g, data = data, bws = c(0, .2), regtype = "lc",
                  bandwidth.compute = FALSE, bwscaling = FALSE)
  fit <- npconmode(bw, probabilities = TRUE)
  ask <- function(...) plot(fit, level = "hi", errors = "bootstrap",
      center = "bias-corrected", output = "data", neval = 9L, B = 199L,
      random.seed = 27L, ...)
  old <- .np_rng_scope_capture()
  saved <- ask(band = "all")
  after <- .np_rng_scope_capture()
  if (isTRUE(old$absent)) expect_true(after$absent) else expect_identical(old, after)
  meta <- saved$inference[[1L]]
  expect_identical(meta$construction, "class-group-pairs")
  expect_match(meta$correction_uncertainty, "proportion")
  expect_identical(meta$resampling_law, "inid")
  p <- saved$panels[[1L]]
  expect_identical(as.character(p$grid[[1L]]), levels(g))
  m <- tabulate(as.integer(g), 5L)
  k <- tabulate(as.integer(g[y == "hi"]), 5L)
  expect_equal(p$values$bias_corrected, c(k[1:4] / m[1:4], NA_real_))
  expect_true(is.finite(p$values$estimate[5L]))
  expect_identical(p$values$std_error[3L], 0)
  expect_true(is.na(p$values$std_error[5L]))
  counts <- .np_with_seed(27L, stats::rmultinom(199L, 100L, rep(.01, 100L)))
  u <- vapply(1:4, function(j) {
    i <- as.integer(g) == j
    num <- colSums(counts[i & y == "hi", , drop = FALSE])
    den <- colSums(counts[i, , drop = FALSE])
    (num * m[j] - den * k[j]) / m[j]^2
  }, numeric(199L))
  expect_equal(p$values$std_error[1:4], unname(apply(u, 2L, stats::sd)))
  for (scope in c("pointwise", "simultaneous", "bonferroni")) {
    one <- ask(band = scope)$panels[[1L]]
    b <- p$intervals[p$intervals$band == scope, ]
    expect_identical(one$intervals$lower, b$lower)
    expect_identical(one$intervals$upper, b$upper)
    expect_identical(c(b$lower[5L], b$upper[5L]), c(0, 1))
    a <- switch(scope, pointwise = .05, simultaneous = 1 - .95^(1/5),
                bonferroni = .05/5)
    for (j in 1:4) {
      ci <- stats::binom.test(k[j], m[j], conf.level = 1 - a)$conf.int
      r <- sort(abs(u[, j]))[ceiling(199 * (1 - a))]
      expect_equal(b$lower[j], max(0, min(ci[1L], k[j]/m[j] - r)), tolerance = 1e-10)
      expect_equal(b$upper[j], min(1, max(ci[2L], k[j]/m[j] + r)), tolerance = 1e-10)
    }
  }
  expect_identical(ask(band = "all", interval = NULL)$panels, saved$panels)
  expect_identical(ask(band = "all", bootstrap = "inid")$panels, saved$panels)
  expect_error(ask(interval = "percentile"), "correction")
  expect_error(ask(interval = "sd"), "requires")
})
