test_that("saved ordinary spread retains the family and subtitle settings", {
  cdf <- .np_plot_saved_band_caption("bootstrap","all","ordinary-spread",TRUE)
  expect_identical(cdf, list(band="all", construction="ordinary-spread", suppressed=TRUE))
  expect_null(.np_plot_saved_band_caption("none","all",NULL,FALSE))
  expect_null(.np_plot_saved_band_caption("asymptotic","all",NULL,TRUE))
  tau <- .np_plot_saved_band_caption("bootstrap","simultaneous","ordinary-spread",FALSE,TRUE)
  expect_true(tau$per_quantile)
})
