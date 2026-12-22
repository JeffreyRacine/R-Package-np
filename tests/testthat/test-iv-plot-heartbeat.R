test_that("IV plots keep a single owner and count only completed work", {
  # Use the shared console and throttle even under a non-interactive runner.
  local_mocked_bindings(.np_progress_is_interactive = function() TRUE, .package = "npRmpi")
  withr::local_options(list(np.messages = TRUE, np.plot.progress = TRUE,
                            np.plot.progress.start.grace.sec = 1e6))
  runtime <- .np_progress_runtime
  plots <- .np_plot_progress_runtime
  old <- runtime$iv_hat
  last <- plots$context
  forward <- runtime$fit_forward
  result <- .np_iv_plot_progress("bootstrap", {
    .np_plot_progress_notify("Refitting fixed-path IV pairs", 16L, 33L)
    .np_iv_hat_pulse("IV iterations", total = 50L, done = 45L)
    plots$context$rep
  })
  expect_identical(result, "rep 16/33")
  expect_identical(plots$context, last)
  expect_identical(runtime$iv_hat, old)
  expect_identical(runtime$fit_forward, forward)
  expect_error(.np_iv_plot_progress("asymptotic", stop("IV test error")),
               "IV test error")
  expect_identical(plots$context, last)
  expect_identical(runtime$iv_hat, old)
  expect_identical(runtime$fit_forward, forward)
  expect_identical(.np_iv_plot_progress("asymptotic", 42L), 42L)
})
