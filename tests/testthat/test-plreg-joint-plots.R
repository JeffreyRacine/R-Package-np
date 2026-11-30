test_that("joint bandwidth and fitted plots evaluate the same predictor slices", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(510)
  d <- data.frame(x = rnorm(54), a = factor(rep(1:2, 27)), z = runif(54),
                  u = factor(rep(1:3, 18)), y = rnorm(54))
  bw <- npplregbw(y ~ x + a | z + u, data = d, plmethod = "joint.cv",
                  nmulti = 1L, nomad.opts = list(MAX_BB_EVAL = 4L))
  fit <- npplreg(bw)
  p <- plot(bw, output = "data", neval = 5L)
  expect_s3_class(p, "np_plot_data")
  expect_length(p$panels, 4L)
  expect_identical(p$diagnostics$factor_support$training_n, c(27L,27L,18L,18L,18L))
  expect_identical(p$panels, plot(fit, output = "data", neval = 5L)$panels)
  for (panel in p$panels) {
    grid <- setNames(panel$grid, panel$variables$name)
    expect_identical(panel$values$estimate,
                     as.numeric(predict(fit, exdat = grid[c("x","a")], ezdat = grid[c("z","u")])))
  }
})

test_that("joint plot intervals use independently fixed response uncertainty", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(801)
  d <- data.frame(x = rnorm(48), z = runif(48), y = rnorm(48))
  bw <- npplregbw(y ~ x | z, data = d, plmethod = "joint.cv",
                  bws = .3, bandwidth.compute = FALSE)
  for (v in list(NULL, seq(.3, 1.1, length.out = nrow(d)))) {
    fit <- npplreg(bw, se = TRUE, error.variance = v)
    for (band in c("pointwise", "bonferroni")) {
      out <- plot(fit, errors = "asymptotic", band = band, alpha = .1,
                  output = "data", neval = 4L)
      panel <- out$panels[[1L]]
      grid <- setNames(panel$grid, panel$variables$name)
      target <- predict(fit, exdat = grid["x"], ezdat = grid["z"], level = .9,
                        interval = if (band == "pointwise") "confidence" else "simultaneous")
      expect_equal(panel$intervals$lower, as.numeric(target[, "lower"]), tolerance = 1e-13)
      expect_equal(panel$intervals$upper, as.numeric(target[, "upper"]), tolerance = 1e-13)
      expect_identical(out$inference[[1L]]$reference_law, if (is.null(v)) "Student t" else "Gaussian")
    }
  }
  fixed <- npplreg(bw, se = TRUE)
  variability <- plot(fixed, errors = "asymptotic", interval = "normal-sd",
                      output = "data", neval = 3L)
  tab <- as.data.frame(variability, panel = 1L)
  expect_true(all(tab$interval == "normal-sd" & tab$interval_status == "display_only"))
  expect_true(all(is.na(tab$family_id)))
  expect_length(variability$coverage_families, 0L)
  sel <- npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", nmulti = 1L,
                   nomad.opts = list(MAX_BB_EVAL = 3L))
  same <- npplreg(sel, data = d)
  expect_error(plot(same, output = "data", errors = "asymptotic"), "independent")
  independent <- d
  independent$y <- rnorm(nrow(d))
  heldout <- npplreg(sel, data = independent, se = TRUE)
  expect_s3_class(plot(heldout, errors = "asymptotic", output = "data"), "np_plot_data")
  expect_error(npplreg(heldout$bws, data = d, se = TRUE), "independent")
  mixed <- independent
  mixed[4L, ] <- d[9L, ]
  expect_error(npplreg(heldout$bws, data = mixed, se = TRUE), "1 complete inference row")
  expect_error(npplreg(sel, data = d[rev(seq_len(nrow(d))), ], se = TRUE), "48 complete inference row")
  expect_identical(heldout$inference$tuning.provenance$shared.rows, 0L)
  expect_error(plot(heldout, errors = "asymptotic", band = "simultaneous"), "maximum-calibrated")
})
