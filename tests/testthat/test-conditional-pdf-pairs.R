test_that("corrected compact conditional density uses the selected pairs construction", {
  x <- seq(-1, 1, length.out = 80)
  d <- data.frame(x = x, y = sin(3*x) + cos(seq_along(x))*.4)
  args <- list(formula = y ~ x, data = d, bws = c(.31, .23), regtype = "lc",
               bandwidth.compute = FALSE)
  set.seed(318)
  saved <- .Random.seed
  for (k in c("epanechnikov", "uniform")) {
    bw <- do.call(npcdensbw, c(args, list(cykertype = k)))
    spec <- if (k == "uniform") "scale-sensitivity"
    controls <- np_conditional_bias_control("pairs-score", simultaneous = spec)
    go <- function(control) suppressWarnings(plot(bw, center = "bias-corrected",
      errors = "bootstrap", bootstrap = "inid", interval = "reference-pairs",
      bias.control = control, band = "all", neval = 4L, B = 199L,
      output = "data", random.seed = 309L))
    ans <- go(controls)
    info <- ans$inference[[1L]]
    expect_identical(info$resampling_law, "inid")
    expect_identical(info$critical_units, "density")
    expect_match(info$scope, "conditional density")
    expect_identical(info$components$pointwise$interval, "reference-pairs")
    bands <- lapply(c("pointwise", "simultaneous", "bonferroni"),
      function(s) as.data.frame(ans, panel = 1L, target = 1L, band = s))
    expect_true(all(bands[[3L]]$lower <= bands[[2L]]$lower &
      bands[[2L]]$lower <= bands[[1L]]$lower & bands[[1L]]$upper <= bands[[2L]]$upper &
      bands[[2L]]$upper <= bands[[3L]]$upper))
    expect_identical(.Random.seed, saved)
    if (k == "uniform") expect_error(go(np_conditional_bias_control("pairs-score")), "scale-sensitivity")
    expect_error(go(np_conditional_bias_control("pairs-score", pointwise = "local-wilson")),
                 "conditional density pairs-score")
  }
  expect_error(np_conditional_bias_control("analytic", simultaneous = "scale-sensitivity"),
               "requires pairs-score")
  tile <- .np_conditional_pdf_pairs_prepare(d$x, d$y, data.frame(x = 0, y = 0),
    c(.23, .31), .05, "uniform", TRUE)
  expect_error(.np_conditional_pairs_block(list(value = matrix(0L, nrow(d), 1)), tile$plan),
               "conditional density has zero or nonfinite predictor mass")
})
