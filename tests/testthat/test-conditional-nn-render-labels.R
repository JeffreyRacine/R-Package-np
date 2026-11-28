test_that("nearest conditional subtitles and legends expose their respective contracts", {
  for (construction in c("nearest-jackknife", "bounded-nearest-jackknife", "nearest-sd")) {
    method <- if (construction == "nearest-sd") "bootstrap" else "asymptotic"
    for (scope in c("pointwise", "simultaneous", "bonferroni", "all")) {
      d <- .np_plot_variability_descriptor(method, scope, .05, "bias-corrected",
                                            construction = construction)
      expect_identical(d$band, scope)
      expect_true(all(grepl("confidence", d$candidates)))
      expect_true(grepl(if (scope == "all") "simultaneous" else scope,
                        d$candidates[1L], ignore.case = TRUE))
      expect_false(any(grepl("bootstrap rank", d$candidates)))
    }
    labels <- .np_plot_all_band_legend_labels(method, construction)
    expect_identical(names(labels), c("pointwise", "simultaneous", "bonferroni"))
    expect_match(labels[["simultaneous"]], "finite grid")
  }
})

test_that("conditional density and CDF can identify their selected band construction", {
  ctl <- np_conditional_bias_control
  label <- .np_conditional_display_construction
  expect_identical(label(ctl("nearest-pairs"), "default"), "nearest-pairs")
  expect_identical(label(ctl("nearest-pairs"), "symmetric-sd"), "nearest-sd")
  expect_identical(label(ctl("pairs-score", pointwise="local-wilson"), "default"), "pairs-local-wilson")
  for (kind in c("nearest-pairs", "stratified-pairs")) {
    desc <- .np_plot_variability_descriptor("bootstrap","all",.05,"bias-corrected",construction=kind)
    expect_match(desc$candidates[1L], if (kind=="nearest-pairs") "nearest-neighbour" else "stratified")
    legend <- .np_plot_all_band_legend_labels("bootstrap",kind)
    expect_identical(names(legend), c("pointwise","simultaneous","bonferroni"))
    expect_match(legend["pointwise"],"pairs")
  }
})
