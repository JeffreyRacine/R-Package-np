test_that("nearest conditional subtitles and legends expose their respective contracts", {
  for (construction in c("nearest-jackknife", "nearest-sd")) {
    method <- if (construction == "nearest-jackknife") "asymptotic" else "bootstrap"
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
