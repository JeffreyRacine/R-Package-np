test_that("fixed transformed medians retain mixed main rows and contrast endpoints", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  j <- seq_len(96L)
  x <- data.frame(x = sin(1.7 * j) * .12 + seq(-1, 1, length.out = 96L),
                  z = factor(rep(c("a", "b"), 48L)))
  y <- sin(2 * x$x) + .28 * cos(.72 * j) + .18 * as.integer(x$z)
  fit <- nplsqreg(txdat = x, tydat = y, tau = .5, delta = .5, scale = .31 + .04 * x$x,
                  bws = c(8, .18), regtype = "lp", degree = 1L, bernstein.basis = TRUE,
                  bwscaling = FALSE, bandwidth.compute = FALSE)
  child <- npreg(bws = fit$reg.bws, txdat = x, tydat = fit$bws$qdat)
  draw <- function(object, ...) plot(object, center = "bias-corrected",
    perspective = FALSE, neval = 5L, output = "data", band = "all",
    random.seed = 883L, ...)
  for (g in c(FALSE, TRUE)) {
    run <- function(object) if (g)
      draw(object, gradients = TRUE, errors = "bootstrap", B = 199L,
           bootstrap = "wild", boot.control = np_boot_control(wild = "mammen"),
           interval = "symmetric-sd")
    else
      draw(object, errors = "asymptotic", gaussian.draws = 199L)
    ref <- run(child)
    got <- run(fit)
    expect_length(got$panels, 2L)
    for (i in 1:2) {
      a <- got$panels[[i]]$intervals
      b <- ref$panels[[i]]$intervals
      expect_identical(a$band, b$band)
      expect_true(length(a$lower) > 0L && all(is.finite(c(a$lower, a$upper))))
      expect_equal(a$lower, b$lower, tolerance = 1e-11)
      expect_equal(a$upper, b$upper, tolerance = 1e-11)
    }
  }
  # A contrast can need an unplotted reference. Preserve duplicate display rows.
  pkg <- environmentName(environment(nplsqreg))
  calc <- getFromNamespace(".np_plot_lsq_fixed_interval", pkg)
  prep <- getFromNamespace(".np_bias_regression_prepare", pkg)
  for (ordered in c(FALSE, TRUE)) {
    x$z <- factor(rep(c("a", "b", "c"), 32L), ordered = ordered)
    y <- sin(2*x$x) + .28*cos(.72*j) + .18*as.integer(x$z)
    b <- nplsqreg(txdat = x, tydat = y, tau = .5, delta = .5, scale = .31 + .04*x$x,
                  bws = c(8, .18), regtype = "lp", degree = 1L, bernstein.basis = TRUE,
                  bwscaling = FALSE, bandwidth.compute = FALSE)$bws
    state <- prep(b$reg.bws, x, b$qdat, np_bias_control(), adapt = TRUE,
                  law = "gaussian", calibration = "absolute", gradient.order = 1L)
    expect_false(is.null(state[["mixed"]]))
    grid <- x[1:3, ]
    grid$x <- 0
    idx <- if (ordered) 1L else c(3L, 2L, 3L)
    evaluate <- function(at) {
      set.seed(711L)
      calc(b, x, at, TRUE, "wild", 199L, .05, "all", NULL, "symmetric-sd",
           2L, "asymptotic", 199L, "mammen")
    }
    ref <- evaluate(grid)
    val <- evaluate(grid[idx, , drop = FALSE])
    expect_true(all(is.finite(val$err)))
    expect_equal(as.numeric(val$err[, 3L]), as.numeric(ref$err[idx, 3L]), tolerance = 1e-11)
    # Simultaneous and Bonferroni critical values depend on family membership.
    expect_equal(unname(val$all.err$pointwise),
                 unname(ref$all.err$pointwise[idx, , drop = FALSE]), tolerance = 1e-11)
    for (scope in c("pointwise", "simultaneous", "bonferroni")) {
      v <- val$all.err[[scope]]
      expect_true(all(is.finite(v)) && nrow(v) == length(idx))
      if (!ordered) expect_equal(v[1L, ], v[3L, ], tolerance = 1e-11)
    }
  }
})
