test_that("stored percentile descriptions require positive owner evidence", {
  generic <- "empirical bootstrap curve quantiles"
  describe <- function(f, m, key = "pointwise", text = generic)
    .np_plot_percentile_endpoint(text, f, m, key)
  expect_identical(describe("npcdens", list()), generic)
  expect_null(describe("npindex", list(), text = NULL))
  m <- list(correction_uncertainty = .np_plot_ordinary_note("npcdist"))
  expect_match(describe("npcdist", m), "minus the bootstrap mean")
  expect_identical(describe("npindex", m), generic)
  m <- list(correction_uncertainty = .np_plot_ordinary_note("npconmode"))
  expect_match(describe("npconmode", m, "simultaneous"), "joint rank limits.*original estimate")
  expect_identical(describe("npconmode", m, text = "specific"), "specific")
  m <- list(construction = "location-scale-linearized-wild")
  expect_match(describe("nplsqreg", m), "linearized")
  expect_identical(describe("npqreg", m), generic)
})

test_that("structural index percentiles distinguish deletion from resampling", {
  generic <- "empirical bootstrap curve quantiles"
  meta <- list(structural_band = TRUE, resampling_law = "wild",
               direction_refits = list(refits = 40L),
               studentization = "delete-one covariance of the corrected link and direction")
  label <- function(m, family = "npindex", endpoint = generic)
    .np_plot_percentile_endpoint(endpoint, family, m, "simultaneous")
  expect_match(label(meta), "joint rank limits.*direction re-estimated at each deletion")
  expect_identical(label(meta, "npplreg"), generic)
  expect_identical(label(meta, endpoint = "known limits"), "known limits")
  meta$direction_refits <- NULL
  expect_identical(label(meta), generic)
  meta$construction <- "debiased kernel link with unit direction"
  expect_match(label(meta), "known unit direction")
  meta$studentization <- NULL
  expect_identical(label(meta), generic)
  meta$direction_refits <- list(refits = 199L)
  meta$studentization <- "resampled direction and corrected link without a Bernoulli companion"
  expect_identical(label(meta), generic)
  for (law in c("inid", "fixed", "geom")) {
    meta$resampling_law <- law
    expect_match(label(meta), "direction re-estimated in each resample")
  }
})
