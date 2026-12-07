test_that("explicit legacy controls distinguish omitted and corrected percentile intervals", {
  base <- list(errors="bootstrap", center="bias-corrected", band="all")
  for (family in c("npreg", "npudens", "npudist")) {
    select <- if (family == "npreg") function(x) .np_reg_interval_request(x) else
      function(x) .np_plot_family_interval_request(x, family)
    control <- switch(family, npreg=np_bias_control("legacy"),
                      npudens=np_udens_bias_control("legacy"), npudist=np_udist_bias_control("legacy"))
    request <- c(base, list(bias.control=control))
    expect_no_error(select(request))
    request$interval <- "percentile"
    expect_error(select(request), "estimated correction to vary across bootstrap draws", fixed=TRUE)
    request$center <- "estimate"
    expect_no_error(select(request))
  }
})

test_that("the density pilot reference uses its paired calibration only on request", {
  base <- list(errors="bootstrap", center="bias-corrected", bootstrap="inid", band="all",
               bias.control=np_udens_bias_control("pilot-range"))
  run <- function(interval) .np_plot_family_interval_request(c(base, list(interval=interval)), "npudens")
  expect_error(run("percentile"), "reference-pairs", fixed=TRUE)
  expect_identical(run("reference-pairs")$plot.errors.boot.calibration, "pairs-percentile")
  expect_null(run(NULL)$plot.errors.boot.calibration)
})

test_that("saved density output identifies the calibrated pairs interval", {
  dat <- data.frame(x=qnorm(ppoints(80L)))
  bw <- npudensbw(dat=dat, bws=.3, bandwidth.compute=FALSE)
  args <- list(x=bw, xdat=dat, errors="bootstrap", center="bias-corrected",
               bootstrap="inid", band="pointwise", neval=7L, B=399L,
               bias.control=np_udens_bias_control("pilot-range"), random.seed=28L,
               output="data")
  expect_error(do.call(plot, c(args, list(interval="percentile"))), "reference-pairs")
  saved <- do.call(plot, c(args, list(interval="reference-pairs")))
  band <- summary(saved)$bands
  expect_true(all(nzchar(band$endpoint)))
  expect_identical(unique(band$interval), "reference-pairs")
})
