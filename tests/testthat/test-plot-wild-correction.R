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
