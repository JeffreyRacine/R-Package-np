test_that("ordinary spread is qualified only for the recorded construction", {
  expect_null(.np_plot_ordinary_note("unknown"))
  expect_identical(.np_plot_ordinary_note("npcdens"), .np_plot_ordinary_note("npcdist"))
  expect_match(.np_plot_ordinary_note("npindex"), "direction held fixed")
  expect_match(.np_plot_ordinary_note("npconmode"), "probability")
  legend <- function(method, option = TRUE)
    .np_plot_all_band_legend_args(option, "topright", 1, 1, "n", "bootstrap",
      drawn = c(pointwise = TRUE, simultaneous = TRUE, bonferroni = TRUE),
      construction = method)
  rotating <- .np_plot_surface_legend_method("ordinary-spread", TRUE)
  expect_match(legend(rotating)$title, "uncertainty omitted")
  expect_identical(legend(rotating, list(title = "Custom"))$title, "Custom")
  expect_null(legend(rotating, FALSE))
  expect_null(legend(.np_plot_surface_legend_method("ordinary-spread", FALSE))$title)
  expect_null(.np_plot_surface_legend_method(NULL, TRUE))
})
