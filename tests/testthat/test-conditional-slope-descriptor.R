test_that("conditional slope score describes either estimand and its coverage scope", {
  for (method in c("bootstrap", "asymptotic")) {
    for (scope in c("pointwise", "bonferroni", "simultaneous", "all")) {
      label <- .np_plot_variability_descriptor(method, scope, .05, "bias-corrected",
                                               construction = "slope-score")$candidates[1L]
      expect_match(label, "first conditioning derivative confidence bands?")
      expect_match(tolower(label), if (scope == "all") "pointwise, bonferroni and simultaneous" else scope,
                   fixed = TRUE)
      expect_match(label, if (method == "bootstrap") "pairs" else "Gaussian")
    }
  }
})
