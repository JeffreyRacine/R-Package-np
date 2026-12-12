test_that("conditional mass intervals keep the entire declared outcome table", {
  lev <- c("zero", "B", "A", "empty")
  d <- data.frame(g = ordered(rep(c("S", "W", "N"), c(1, 3, 8)), levels = c("W", "S", "N")),
                  y = ordered(lev[c(2, 3, 2, 1, 1, 3, 3, 3, 2, 2, 3, 1)], levels = lev))
  fit <- npcdens(npcdensbw(y ~ g, data = d, bws = c(.12, .18), regtype = "lc",
                            bwscaling = FALSE, bandwidth.compute = FALSE))
  q <- plot(fit, support = lev, errors = "exact-binomial", band = "all", output = "data")
  expect_identical(q$request$support, lev)
  expect_equal(length(q$panels), 4L)
  for (j in seq_along(lev)) {
    panel <- q$panels[[j]]
    expect_identical(as.character(panel$grid[[1L]]), levels(d$g))
    expect_equal(panel$values$bias_corrected, as.numeric(tapply(d$y == lev[j], d$g, mean)))
    expect_identical(q$inference[[j]]$category, lev[j])
    expect_true(all(panel$intervals$lower >= 0 & panel$intervals$upper <= 1))
  }
  expect_true(all(q$panels[[4L]]$intervals$upper > 0))
  expect_equal(sort(vapply(q$coverage_families, function(f) nrow(f$members), integer(1L))),
               c(rep(1L, 12), 12L, 12L), ignore_attr = TRUE)
  expect_true(all(summary(q)$bands$interval == "exact-binomial"))
  expect_error(plot(fit, errors = "exact-binomial"), "support")
  expect_error(plot(fit, errors = "exact-binomial", support = rev(lev)), "support")
  expect_error(plot(fit, errors = "exact-binomial", support = lev, gradients = TRUE), "levels")
  expect_error(plot(fit, errors = "exact-binomial", support = lev, center = "estimate"), "center")
  expect_error(plot(fit, errors = "exact-binomial", support = lev, bootstrap = "inid"), "bootstrap")
})
