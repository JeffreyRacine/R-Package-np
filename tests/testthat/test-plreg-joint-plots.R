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
  expect_error(plot(sel, output = "data", errors = "asymptotic"), "independent")
  independent <- d
  independent$y <- rnorm(nrow(d))
  # Coincident observations can occur in explicitly supplied independent data.
  independent[4L, ] <- d[9L, ]
  heldout <- npplreg(sel, data = independent, se = TRUE)
  provenance <- summary(heldout)$inference$tuning.provenance
  expect_identical(provenance$status, "explicit refit")
  expect_match(provenance$assumption, "independent")
  expect_null(heldout$bws$selection.sample)
  out <- plot(heldout, errors = "asymptotic", output = "data")
  expect_identical(out$inference[[1L]]$selection, provenance)
  family <- plot(heldout, errors = "asymptotic", band = "simultaneous",
                 perspective = FALSE, output = "data", neval = 4L)
  expect_true(all(is.finite(family$panels[[1L]]$intervals$lower)))
})

test_that("joint HC3 and the wild bootstrap use the full fitted operator", {
  set.seed(99291)
  d <- data.frame(x = rnorm(54), z = runif(54), f = factor(rep(0:1, 27)), y = rnorm(54))
  b <- npplregbw(y ~ x | z + f, data = d, regtype = "ll", plmethod = "joint.cv",
                 bws = c(.19, .12), bandwidth.compute = FALSE)
  fit <- npplreg(b, se = TRUE, error.variance = "HC3")
  h <- npplreghat(b, output = "matrix")
  amp <- (d$y - drop(h %*% d$y)) / (1 - diag(h))
  expect_equal(fit$inference$variance, unname(amp^2), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(vcov(fit), tcrossprod(sweep(fit$inference$map, 2L, amp, "*")), tolerance = 1e-10)
  expect_error(predict(fit, newdata = d[1:2, ], interval = "confidence"), "studentized")
  expect_true(all(is.finite(confint(fit))))
  expect_error(plot(b, errors = "bootstrap", band = "pointwise", output = "data", B = 39L),
               "Rademacher")
  set.seed(723)
  rng <- .Random.seed
  control <- np_boot_control(wild = "rademacher")
  panel <- function() plot(b, errors = "bootstrap", band = "all", boot.control = control,
      neval = 4L, B = 79L, random.seed = 43L, output = "data", perspective = FALSE)
  issues <- list()
  obj <- withCallingHandlers(panel(), np_band_resolution_warning = function(w) {
    issues[[length(issues)+1L]] <<- w$diagnostics
    invokeRestart("muffleWarning")
  })
  expect_length(issues, 1L)
  expect_true(all(issues[[1L]]$band == "bonferroni"))
  resolution <- obj$inference[[1L]]$components$bonferroni$resolution
  expect_true(resolution$resolution_limited)
  expect_equal(resolution$B, 79L)
  expect_equal(resolution$m, 4L)
  dense <- as.data.frame(obj, panel = 1L, band = "simultaneous")
  expect_identical(rng, .Random.seed)
  expect_match(obj$inference[[1L]]$target, "fixed-tuning")
  expect_match(obj$inference[[1L]]$calibration, "studentized")
  saved <- options(np.plot.wild.apply.operator.threshold.bytes = 0,
                   np.plot.wild.chunk.size = 13L)
  on.exit(options(saved))
  expect_warning(streamed <- as.data.frame(panel(), panel = 1L, band = "simultaneous"),
                 class = "np_band_resolution_warning")
  expect_equal(streamed$lower, dense$lower, tolerance = 1e-10)
  expect_equal(streamed$upper, dense$upper, tolerance = 1e-10)
})

test_that("joint MPI bootstrap surfaces use the fitted surface ordinates", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(621)
  d <- data.frame(y = rnorm(65), x = rnorm(65), z = runif(65))
  b <- npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", bws = .2,
                 bandwidth.compute = FALSE)
  surface <- plot(b, errors = "bootstrap", perspective = TRUE, band = "all",
                  boot.control = np_boot_control(wild = "rademacher"), B = 519L,
                  neval = 5L, random.seed = 7481L, output = "data")
  info <- surface$inference[[1L]]
  expect_equal(info$components$bonferroni$resolution$m, 25L)
  panel <- as.data.frame(surface, panel = 1L, band = "simultaneous")
  expect_true(all(is.finite(panel$lower) & is.finite(panel$upper)))
})
