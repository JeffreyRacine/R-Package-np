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
  expect_identical(p$panels, plot(fit, output = "data", neval = 5L)$panels)
  for (panel in p$panels) {
    grid <- setNames(panel$grid, panel$variables$name)
    expect_identical(panel$values$estimate,
                     as.numeric(predict(fit, exdat = grid[c("x","a")], ezdat = grid[c("z","u")])))
  }
})
