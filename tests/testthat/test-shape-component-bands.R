test_that("constrained components retain the affine parent used by their grid solver", {
  skip_if_not_installed("lpSolveAPI")
  z <- seq(-1, 1, length.out = 29L)
  x <- cos(7 * z) + .4 * z
  y <- 1 + z + .8 * z^2 + .4 * sin(3 * z) + .22 * sin(21 * z)
  d <- data.frame(y, x, z)
  bw <- npplregbw(y ~ x | z, data = d, bws = matrix(c(.32, .45), 2L),
                  regtype = "ll", bandwidth.compute = FALSE)
  fit <- npplreg(bws = bw)
  shape <- npshape(fit, at = "grid", grid = c(-.6, 0, .6), lower = -1e5)
  saved <- plot(shape, band.target = "constrained", errors = "bootstrap",
                center = "bias-corrected", band = "pointwise", B = 99L,
                neval = 9L, perspective = FALSE, output = "data")
  owner <- saved$targets$inference_id[1L]
  expect_match(saved$inference[[owner]]$projection$method, "grid-band intersection")
  expect_null(attr(fit$bws, "np.plot.shape.affine", exact = TRUE))
})

test_that("component extrema respect unrestricted nuisance directions", {
  skip_if_not_installed("lpSolveAPI")
  # Latent mean a + b measured at two predictor values, across a bounded a.
  H <- rbind(c(1, -1), c(1, 1))
  A <- rbind(c(1, 0), H, -H)
  out <- .np_shape_component_extrema(A, c(1, 0, 0, -1, -2), H)
  expect_identical(out$status, "available")
  expect_equal(out$lower, c(0, 1), tolerance = 1e-8)
  expect_equal(out$upper, c(1, 2), tolerance = 1e-8)
  empty <- .np_shape_component_extrema(A, c(2, 0, 0, -1, -2), H)
  expect_identical(empty$status, "empty")
})

test_that("Gaussian density variability follows from a sample-wide identity", {
  s <- list(weights = rep(1, 3), bounds = list(lower = list(list(kind = "scalar"))),
            nodes = data.frame(lower = 0, upper = Inf))
  bw <- list(bw = 0.5, bandwidth = list(x = 0.5))
  expect_true(.np_shape_density_band_identity(s, bw))
  s$constraint <- "unimodal"
  expect_false(.np_shape_density_band_identity(s, bw))
  s$constraint <- NULL
  s$nodes$upper <- 0.1
  expect_false(.np_shape_density_band_identity(s, bw))
})

test_that("bounds on a link slope follow the signed index coefficient", {
  s <- list(derivatives=list("1"=data.frame(x=c(0,1),lower=c(-1,0),upper=c(2,3))))
  bounds <- .np_shape_gradient_bounds(s,c(0,0.5,1),-2)
  expect_equal(bounds$lower,c(-4,-Inf,-6))
  expect_equal(bounds$upper,c(2,Inf,0))
  zero <- .np_shape_gradient_bounds(s,0,0)
  expect_true(all(zero$lower==0 & zero$upper==0))
})

test_that("joint level anchors identify the slope of an affine population curve", {
  skip_if_not_installed("lpSolveAPI")
  x <- c(-1, 0, 1)
  tab <- data.frame(row_id = 1:3, band = "simultaneous", status = "available",
                    lower = -10, upper = 10)
  shape <- list(level = data.frame(x = c(-1, 1), lower = c(-1, 3), upper = c(-1, 3)),
                shapes = c("convex", "concave"), gradient = TRUE, multiplier = -0.5)
  out <- .np_shape_cross_limits(tab, x, shape)
  expect_equal(out$lower, rep(-1, 3), tolerance = 1e-8)
  expect_equal(out$upper, rep(-1, 3), tolerance = 1e-8)
})

test_that("density intersections preserve marginal and joint coverage events", {
  x <- c(-1, 0, 1)
  bounds <- data.frame(x = 0, lower = 0.1, upper = 0.7)
  tab <- data.frame(row_id = rep(1:3, 3), lower = rep(c(-1, .2, -.5), 3),
                    upper = rep(c(-.01, 1, 0), 3), status = "available",
                    family_id = c("p1", "p2", "p3", rep("sim", 3), rep("bonf", 3)))
  expect_warning(ans <- .np_shape_density_limits(tab, x, bounds), "empty")
  expect_equal(ans$status, c("empty", "available", "available", rep("empty", 6)))
  expect_true(all(is.na(ans$upper[ans$status == "empty"])))
  expect_equal(ans$lower[2:3], c(.2, 0))
  expect_equal(ans$upper[2:3], c(.7, 0))
  diagnostic <- tab
  diagnostic$status[c(1L, 4L)] <- "diagnostic_only"
  diagnostic$upper[] <- 1
  mixed <- .np_shape_density_limits(diagnostic, x, bounds)
  expect_identical(mixed$status[4:6], c("diagnostic_only", "unavailable", "unavailable"))
  expect_true(all(is.na(mixed$lower[c(1L, 4:6)])))
  expect_true(all(is.finite(mixed$lower[c(2L, 3L, 7:9)])))
  tab$status[1] <- "display_only"
  expect_error(.np_shape_density_limits(tab, x, bounds), "calibrated")
})

test_that("the moving local-linear count slope differentiates its fitted level", {
  tx <- seq(-1, 1, length.out = 11L)
  X <- cbind(1, tx)
  counts <- cbind(as.double(seq_along(tx) %% 3L), rev(seq_along(tx) %% 4L))
  h <- .41
  at <- .13
  rows <- function(z, ct) {
    k <- exp(-.5 * ((tx - z) / h)^2)
    w <- ct * k
    drop(c(1, z) %*% solve(crossprod(X, w * X), t(w * X)))
  }
  k <- exp(-.5 * ((tx - at) / h)^2)
  dk <- k * (tx - at) / h^2
  coeff <- t(vapply(seq_len(ncol(counts)), function(i)
    drop(solve(crossprod(X, X * (counts[, i] * k)), c(1, at))), numeric(2)))
  donor <- rowSums(X * (counts %*% coeff))
  slope <- .np_shape_ll_pilot_slope(X, counts, k, dk, c(1, at), c(0, 1), coeff, donor, c(0L, 0L))
  shifted <- cbind(1, 2010 + 10 * tx)
  shifted.coeff <- cbind(coeff[, 1L] - 201 * coeff[, 2L], coeff[, 2L] / 10)
  expect_equal(10 * .np_shape_ll_pilot_slope(shifted, counts, k, dk / 10,
    c(1, 2010 + 10 * at), c(0, 1), shifted.coeff, donor, c(0L, 0L)), slope)
  for (step in c(1e-5, 3e-6)) {
    numeric.slope <- rowSums(apply(counts, 2L, function(ct)
      (rows(at + step, ct) - rows(at - step, ct)) / (2 * step)))
    expect_equal(slope, numeric.slope, tolerance = 1e-8)
  }
  expect_error(.np_shape_ll_pilot_slope(X, counts, k, dk, c(1, at), c(0, 1),
               coeff, donor, c(0L, 1L)), "unregularized")
})

test_that("the density interval records when its bounds are inactive for every sample", {
  x <- seq(-1, 1, length.out = 25L)
  fit <- npudens(npudensbw(dat = x, bws = .35, bandwidth.compute = FALSE))
  sc <- npshape(fit, lower = 0)
  saved <- plot(sc, center = "estimate", errors = "asymptotic", band = "pointwise",
                band.target = "constrained", neval = 9L, output = "data")
  owner <- saved$targets$inference_id[1L]
  expect_identical(saved$inference[[owner]]$projection$method,
                   "Gaussian density bounds inactive for every sample at the fitted bandwidth")
  expect_identical(saved$panels[[1L]]$intervals, saved$diagnostics$shape$band$unrestricted_intervals)
})

test_that("a descriptive density spread cannot become a constrained confidence set", {
  x <- seq(-1, 1, length.out = 25L)
  fit <- npudens(npudensbw(dat = x, bws = .35, bandwidth.compute = FALSE))
  sc <- npshape(fit, lower = 0)
  for (err in c("bootstrap", "asymptotic")) {
    expect_error(plot(sc, center = "bias-corrected", band.target = "constrained",
                      errors = err, interval = c(recipe = "normal-sd"), output = "data"),
                 "calibrated parent interval")
  }
})
