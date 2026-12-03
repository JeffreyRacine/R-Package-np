test_that("supplied pilot variances use the response length", {
  training <- diag(5L)
  evaluation <- training[1:2, , drop = FALSE]
  process <- function(variance) {
    .np_plot_structural_pilot_process(
      evaluation, evaluation, function(i) training[i, , drop = FALSE],
      seq_len(nrow(training)), variance = variance)
  }
  expect_identical(process(4)$residual, rep(2, 5L))
  expect_identical(process((1:5)^2)$residual, as.double(1:5))
})

test_that("the correction propagates the training pilot and its residual variance", {
  n <- 35L
  x <- seq(-1, 1, length.out = n)
  y <- cos(x) + sin(13 * x)
  # Deliberately nonsymmetric, straddling training tile boundaries.
  P <- exp(-outer(x, x, "-")^2 / .2)
  P <- P / rowSums(P)
  H <- P[c(4L, 17L, 31L), , drop = FALSE]
  initial <- P[c(5L, 15L, 30L), , drop = FALSE]
  groups <- split(seq_len(n), seq_len(n) %% 2L)
  process <- .np_plot_structural_pilot_process(
    H, initial, function(i) P[i, , drop = FALSE], y, strata = groups)
  residual <- diag(n) - P
  expected <- initial + H %*% residual
  expect_equal(process$rows, expected, tolerance = 1e-13)
  expect_equal(process$center, drop(expected %*% y), tolerance = 1e-13)
  noise <- drop(residual %*% y)
  expect_equal(process$residual, noise / diag(residual), tolerance = 1e-12)
  for (i in groups) {
    scale <- sqrt(sum(noise[i]^2) / sum(residual[i, ]^2))
    expect_equal(process$pooled[i], rep(scale, length(i)), tolerance = 1e-12)
  }
  expect_error(.np_plot_structural_pilot_process(
    H, initial, function(i) diag(n)[i, , drop = FALSE], y), "leverage")
})

test_that("the companion calibration restores the stream even on failure", {
  set.seed(731)
  before <- .Random.seed
  expect_error(.np_plot_structural_same_draws({
    runif(17L)
    stop("deliberate interruption")
  }), "deliberate interruption")
  expect_identical(.Random.seed, before)
})

test_that("a saved smooth plot distinguishes the default envelope from explicit SD", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(61364)
  d <- data.frame(x = rnorm(90), z = runif(90))
  d$y <- d$x + sin(4 * d$z) + rnorm(90, sd = .4)
  b <- npscoefbw(y ~ x | z, data = d, bws = .22, bandwidth.compute = FALSE)
  args <- list(x = b, errors = "bootstrap", center = "bias-corrected",
               band = "simultaneous", B = 199L, random.seed = 192L,
               neval = 5L, perspective = FALSE, output = "data")
  before <- .Random.seed
  pooled <- do.call(plot, args)
  explicit <- do.call(plot, c(args, list(interval = "asymmetric-sd")))
  expect_identical(.Random.seed, before)
  expect_true(any(grepl("within-stratum residual variance", capture.output(print(summary(pooled))))))
  expect_false(any(grepl("within-stratum residual variance", capture.output(print(summary(explicit))))))
  for (i in seq_along(pooled$panels)) {
    a <- pooled$panels[[i]]
    b <- explicit$panels[[i]]
    expect_identical(a$values, b$values)
    expect_true(all(a$intervals$lower <= b$intervals$lower))
    expect_true(all(a$intervals$upper >= b$intervals$upper))
  }
})
