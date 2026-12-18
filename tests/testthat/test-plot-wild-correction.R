test_that("the scalar wild slope propagates the finite correction on the original bank", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  i <- seq_len(200L)
  x <- seq(-1, 1, length.out = length(i))
  y <- sin(3 * x) + .35 * x + (.46 + .12 * x) * cos(17 * i)
  fit <- npscoef(y ~ x, data = data.frame(x, y), bws = .24)
  run <- function(...) plot(fit, errors = "bootstrap", center = "bias-corrected",
    gradients = TRUE, neval = 9L, B = 399L, output = "data", ...)

  # Independent dense QR reference on a small grid. The derivative is the
  # local slope along x, with x also serving as its own modifier.
  row <- function(t, slope) {
    w <- sqrt(dnorm((x - t) / .24))
    q <- qr(cbind(w, w * (x - t)))
    a <- if (slope) c(0, 1) else c(1, 0)
    w * drop(qr.Q(q) %*% backsolve(qr.R(q), a, transpose = TRUE))
  }
  grid <- seq(-1, 1, length.out = 9L)
  S <- t(vapply(x, row, numeric(length(x)), FALSE))
  H <- t(vapply(grid, row, numeric(length(x)), TRUE))
  set.seed(42L)
  u <- matrix(runif(length(x) * 399L), nrow = length(x))
  u[] <- ifelse(u <= (sqrt(5) + 1) / (2 * sqrt(5)),
                (1 - sqrt(5)) / 2, (1 + sqrt(5)) / 2)
  K <- sweep(H, 2L, 1 - rowMeans(u), "*") %*% (diag(length(x)) - S)
  innovation <- u * drop(y - S %*% y)
  half <- qnorm(.975) * (apply(H %*% innovation, 1L, sd) +
                          apply(K %*% innovation, 1L, sd))
  center <- drop((H + K) %*% y)

  before <- .Random.seed
  result <- run()
  expect_identical(before, .Random.seed)
  expect_null(attr(fit$bws, "np.plot.wild.correction", exact = TRUE))
  panel <- result$panels[[1L]]
  expect_equal(panel$values$bias_corrected, center, tolerance = 1e-9)
  expect_equal(panel$intervals$lower, center - half, tolerance = 1e-9)
  expect_equal(panel$intervals$upper, center + half, tolerance = 1e-9)
  expect_identical(result$inference[[1L]]$construction, "joint-wild-pilot")
  expect_identical(summary(unserialize(serialize(result, NULL))), summary(result))

  # Argument origin matters even when the supplied value is NULL.
  expect_warning(legacy <- run(interval = NULL), "ordinary bootstrap spread")
  expect_identical(panel$values, legacy$panels[[1L]]$values)
  expect_true(all(legacy$panels[[1L]]$intervals$lower >= panel$intervals$lower))
  expect_true(all(legacy$panels[[1L]]$intervals$upper <= panel$intervals$upper))
  ranks <- run(band = "pointwise")
  allocation <- ranks$inference[[1L]]$calibration_details$allocation
  expect_identical(names(allocation), c("fit", "correction"))
  expect_true(all(allocation > 0))
  expect_equal(sum(allocation), .05)
  expect_identical(before, .Random.seed)
})

test_that("scalar medians distinguish the fixed response, law and interval origin", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  i <- seq_len(200L)
  x <- seq(-1, 1, length.out = length(i))
  y <- sin(3 * x) + .35 * x + (.46 + .12 * x) * cos(17 * i)
  fit <- nplsqreg(nplsqregbw(bws = y ~ x, data = data.frame(x, y),
    bw = .24, tau = .5, delta = .5, regtype = "ll", bandwidth.compute = FALSE))
  run <- function(object, ...) plot(object, errors = "bootstrap",
    center = "bias-corrected", neval = 9L, B = 199L, output = "data", ...)
  set.seed(371L)
  before <- .Random.seed
  pair <- run(fit)
  expect_identical(summary(pair)$bands$construction, "iterated")
  expect_identical(summary(pair)$bands$interval, "symmetric-sd")
  expect_identical(pair$panels, run(fit, bootstrap = "inid")$panels)
  expect_warning(old <- run(fit, interval = NULL), "ordinary bootstrap spread")
  expect_identical(pair$panels[[1L]]$values$estimate, old$panels[[1L]]$values$estimate)
  expect_identical(.Random.seed, before)

  # Equal transformed responses must give equal slope limits.
  scale <- .4 + .1 * x
  z <- y - qnorm(.45) * scale
  shifted <- nplsqreg(nplsqregbw(bws = z ~ x, data = data.frame(x, z),
    bw = .24, tau = .5, delta = .45, scale = scale, regtype = "ll",
    bandwidth.compute = FALSE))
  a <- run(fit, bootstrap = "wild", gradients = TRUE)
  b <- run(shifted, bootstrap = "wild", gradients = TRUE)
  expect_identical(a$inference[[1L]]$construction, "joint-wild-pilot")
  expect_identical(b$inference[[1L]]$construction, "joint-wild-pilot")
  for (k in c("lower", "upper"))
    expect_equal(a$panels[[1L]]$intervals[[k]], b$panels[[1L]]$intervals[[k]],
                 tolerance = 1e-9)
  expect_null(attr(fit$bws$reg.bws, "np.plot.wild.correction", exact = TRUE))
  expect_warning(run(fit, bootstrap = "wild", interval = NULL), "ordinary bootstrap spread")
  expect_identical(before, .Random.seed)
})

test_that("scalar wild support checks Gaussian weights at unresolved sites", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  x <- seq(-1, 1, length.out = 110L)
  h <- .24
  leverage <- function(i) {
    u <- (x - x[i]) / h
    sum(qr.Q(qr(cbind(1, u) * sqrt(dnorm(u))))[i, ]^2)
  }
  expect_lt(max(vapply(seq_along(x), leverage, numeric(1L))), .30)
  expect_false(.np_plot_slope_support(x, h))
  expect_true(.np_plot_slope_support(x, h, verify = TRUE))
  expect_true(.np_plot_slope_support(2 + 3 * rev(x), 3 * h, verify = TRUE))
  expect_false(.np_plot_slope_support(x, .11, verify = TRUE))
  expect_false(.np_plot_slope_support(rep(1:6, each = 10), .2, verify = TRUE))
  expect_false(.np_plot_ll_leverage(rep(0, 10)))

  d <- data.frame(x, y = sin(3 * x) + cos(17 * seq_along(x)))
  fit <- npscoef(y ~ x, data = d, bws = h)
  run <- function(fit, ...) plot(fit, gradients = TRUE, errors = "bootstrap",
    center = "bias-corrected", B = 399L, neval = 9L, output = "data", ...)
  expect_warning(old <- run(fit, interval = NULL), "ordinary bootstrap spread")
  expect_warning(value <- run(fit), "concentrates weight on few observations")
  expect_true(value$inference[[1L]]$calibration_details$concentrated)
  expect_identical(value$inference[[1L]]$construction, "joint-wild-pilot")
  a <- old$panels[[1L]]
  b <- value$panels[[1L]]
  expect_identical(a$values, b$values)
  expect_true(all(b$intervals$lower <= a$intervals$lower))
  expect_true(all(b$intervals$upper >= a$intervals$upper))

  # Distant donors alone cannot establish local support.
  expect_false(.np_plot_slope_support(x, .18, verify = TRUE))
  thin <- npscoef(y ~ x, data = d, bws = .18)
  expect_warning(run(thin), "ordinary bootstrap spread")
})

test_that("a restricted link and its signed slopes share the finite wild correction", {
  skip_if_not_installed("lpSolveAPI")
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  i <- seq_len(400L)
  d <- data.frame(x = seq(-1, 1, length.out = length(i)), z = cos(1.25 * i))
  d$y <- sin(d$x) + cos(i)
  model <- npindex(npindexbw(y ~ x + z, data = d, bws = c(1, -.2, .32),
                             regtype = "ll", bandwidth.compute = FALSE))
  object <- npshape(model, at = "grid", grid = c(-.55, 0, .55), lower = -1e5)
  run <- function(gradient, ...)
    plot(object, errors = "bootstrap", band.target = "constrained",
         center = "bias-corrected", gradients = gradient, neval = 5L,
         B = 799L, output = "data", ...)
  set.seed(127L)
  seed <- .Random.seed
  level <- run(FALSE)
  expect_true(all(summary(level)$bands$construction == "joint-wild-pilot"))
  fit <- run(TRUE, band = "all")
  expect_true(all(summary(fit)$bands$construction == "joint-wild-pilot"))
  p <- fit$panels[[1L]]
  ids <- unique(p$values$target_id)
  expect_length(ids, 2L)
  a <- p$intervals[p$intervals$target_id == ids[1L], ]
  b <- p$intervals[p$intervals$target_id == ids[2L], ]
  expect_equal(b$lower, -.2 * a$upper, tolerance = 1e-10)
  expect_equal(b$upper, -.2 * a$lower, tolerance = 1e-10)
  expect_warning(original <- run(TRUE, band = "all", interval = NULL),
                 "ordinary bootstrap spread")
  old <- original$panels[[1L]]
  expect_identical(p$values, old$values)
  expect_true(all(p$intervals$lower <= old$intervals$lower))
  expect_true(all(p$intervals$upper >= old$intervals$upper))
  expect_null(attr(object$bws, "np.plot.shape.scalar", exact = TRUE))
  expect_identical(seed, .Random.seed)
})

test_that("a corrected center with ordinary spread reports its scope on new default calls", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  x <- seq(-1, 1, length.out = 110L)
  d <- data.frame(x, y = sin(3 * x) + cos(17 * seq_along(x)))
  fit <- npscoef(y ~ x, data = d, bws = .11)
  run <- function(...) plot(fit, errors = "bootstrap", gradients = TRUE,
    center = "bias-corrected", B = 199L, neval = 5L, output = "data", ...)
  expect_warning(value <- run(), "descriptive variability only")
  expect_warning(named <- run(bootstrap = "wild"), "ordinary bootstrap spread")
  expect_warning(literal <- run(interval = NULL), "ordinary bootstrap spread")
  expect_identical(value$panels, named$panels)
  expect_identical(value$panels, literal$panels)
  expect_true(isTRUE(value$inference[[1L]][["descriptive"]]))
  expect_null(named$inference[[1L]][["descriptive"]])
  expect_null(literal$inference[[1L]][["descriptive"]])
  saved <- unserialize(serialize(value, NULL))
  expect_true(all(grepl("Descriptive variability only", summary(saved)$bands$correction_uncertainty)))
  saved$inference[[1L]]$descriptive <- NULL
  expect_false(any(grepl("Descriptive variability only", summary(saved)$bands$correction_uncertainty)))
})

test_that("restricted components distinguish the full response from separate marginal fits", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  skip_if_not_installed("lpSolveAPI")
  i <- seq_len(200L)
  d <- data.frame(x = seq(-1, 1, length.out = length(i)), z = cos(1.25 * i))
  d$y <- sin(d$x) + cos(i)
  at <- c(-.55, 0, .55)
  partial <- function(h) npshape(npplreg(npplregbw(y ~ z | x, data = d,
    bws = matrix(c(.32, h), 2L), regtype = "ll", bandwidth.compute = FALSE)),
    at = "grid", grid = at, lower = -1e5)
  bw <- npscoefbw(xdat = d["z"], ydat = d$y, zdat = d["x"], bws = .34,
                  regtype = "ll", bandwidth.compute = FALSE)
  varying <- npshape(npscoef(bw, txdat = d["z"], tydat = d$y, tzdat = d["x"],
    iterate = FALSE, betas = TRUE), coefficient = "z", at = "grid", grid = at, lower = -1e5)
  run <- function(fit, ...) plot(fit, errors = "bootstrap", center = "bias-corrected",
    band.target = "constrained", neval = 5L, B = 1599L, perspective = FALSE, output = "data", ...)
  common <- partial(.32)
  for (obj in list(common, varying)) {
    a <- run(obj)
    expect_true(all(summary(a)$bands$construction == "joint-wild-pilot"))
    expect_warning(b <- run(obj, interval = NULL), "ordinary bootstrap spread")
    for (j in seq_along(a$panels)) {
      before <- b$panels[[j]]
      after <- a$panels[[j]]
      expect_identical(before$values, after$values)
      expect_true(all(after$intervals$lower <= before$intervals$lower))
      expect_true(all(after$intervals$upper >= before$intervals$upper))
    }
    expect_null(attr(obj$bws, "np.plot.shape.component", exact = TRUE))
  }
  expect_warning(u <- run(partial(.45)), "descriptive variability only")
  expect_true(all(vapply(u$panels, function(p)
    grepl("Descriptive", p$display$shape$band_label), logical(1))))
  s <- run(varying, gradients = TRUE, band = "all")
  expect_true(all(summary(s)$bands$construction == "joint-wild-pilot"))
})
