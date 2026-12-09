test_that("bias-corrected simultaneous shading uses only the selected target's available limits", {
  ns <- environment(.np_plot_ribbon_requested)
  use <- function(name) get(name, ns, inherits = FALSE)
  x <- 1:5
  values <- use(".np_plot_data_values")(rep(2, 5), "mean", rep(2.1, 5))
  pair <- cbind(x / 10, 3 + x / 10)
  bands <- list(pointwise = pair + .1, simultaneous = pair, bonferroni = pair - .1)
  intervals <- use(".np_plot_data_intervals")(bands, "mean", .05, "family")
  panel <- use(".np_plot_data_panel")(data.frame(x), "X", values, intervals)
  targets <- use(".np_plot_data_target")("mean", "mean", inference_id = "owner")
  families <- list(family = list(scope = "finite grid", event = "all sites",
    members = data.frame(panel_id = "first", target_id = "mean", row_id = x)))
  z <- use(".np_plot_data")("npreg", list(center = "bias-corrected", errors = "asymptotic",
    band = "all", alpha = .05), list(first = panel), targets, list(owner = list()), families)
  captured <- list()
  testthat::local_mocked_bindings(.np_plot_simultaneous_polygon = function(x, lower, upper) {
    captured[[length(captured) + 1L]] <<- cbind(lower, upper)
  }, .package = getNamespaceName(ns))
  paint <- function(z, ...) {
    captured <<- list()
    grDevices::pdf(NULL)
    tryCatch(plot(z, ...), finally = grDevices::dev.off())
    captured
  }
  expect_identical(unname(paint(z)[[1L]]), unname(pair))
  expect_identical(unname(paint(z, band = "simultaneous")[[1L]]), unname(pair))
  expect_length(paint(z, band = "pointwise"), 0L)
  expect_length(paint(z, band = "bonferroni"), 0L)
  z$panels$first$intervals$status[z$panels$first$intervals$row_id == 3L] <- "diagnostic_only"
  pair[3L, ] <- NA_real_
  expect_identical(unname(paint(z)[[1L]]), unname(pair))
  z$inference$owner$correction_uncertainty <- "Ordinary bootstrap spread. Correction uncertainty is omitted."
  expect_length(paint(z), 0L)
  z$inference$owner <- list()
  z$request$center <- "estimate"
  expect_length(paint(z), 0L)
})
