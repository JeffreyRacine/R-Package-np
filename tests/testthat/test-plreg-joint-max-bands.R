test_that("known-variance joint maximum bands use one displayed grid family", {
  set.seed(812)
  d <- data.frame(x = rnorm(40), z = runif(40), y = rnorm(40))
  b <- npplregbw(y ~ x | z, data = d, bws = .25, plmethod = "joint.cv",
                 bandwidth.compute = FALSE)
  fit <- npplreg(b, se = TRUE, error.variance = seq(.2, 1, length.out = 40))
  result <- plot(fit, errors = "asymptotic", band = "all", output = "data",
                 perspective = FALSE, neval = 4L, random.seed = 613L)
  for (panel in result$panels) {
    ci <- panel$intervals
    get.width <- function(band) with(ci[ci$band == band, ], upper - lower)
    expect_true(all(get.width("simultaneous") >= get.width("pointwise") - 1e-12))
    expect_true(all(get.width("bonferroni") >= get.width("simultaneous") - 1e-12))
  }
})

test_that("joint grid scale removes the full displayed response family", {
  set.seed(34308)
  n <- 40L
  d <- data.frame(x = rnorm(n), z = runif(n), y = rnorm(n))
  bw <- npplregbw(y ~ x | z, data = d, bws = .2, regtype = "ll",
                  plmethod = "joint.cv", bandwidth.compute = FALSE)
  fit <- npplreg(bw, se = TRUE)
  s <- fit$inference$scale
  e <- data.frame(x = 0, z = c(.2, .5, .9, .9))
  h <- npplreghat(bw, exdat = e["x"], ezdat = e["z"], output = "matrix")
  diff <- function(m) (m[s$left, , drop = FALSE] - m[s$right, , drop = FALSE]) / sqrt(2)
  a <- diff(cbind(d$x, d$z, t(fit$inference$map), t(h)))
  q <- qr(a, tol = 1e-10)
  nu <- nrow(a) - q$rank
  ref <- sqrt(sum(qr.resid(q, drop(diff(cbind(d$y))))^2) / nu)
  stats <- .np_pljoint_family_scale(h, s)
  expect_equal(stats$.np.plot.family.df, nu)
  expect_equal(stats$.np.plot.family.se, ref * sqrt(rowSums(h^2)), tolerance = 1e-10)
  expect_match(.np_pljoint_family_scale(diag(n), s)$.np.plot.joint.unavailable, "degrees of freedom")
  depleted <- suppressWarnings(plot(fit, errors = "asymptotic", band = "all", output = "data",
                                    perspective = FALSE, neval = n, random.seed = 613L))
  smooth <- names(depleted$panels)[2L]
  unavailable <- as.data.frame(depleted, panel = smooth, band = "simultaneous")
  marginal <- as.data.frame(depleted, panel = smooth, band = "bonferroni")
  expect_true(all(unavailable$interval_status == "undefined"))
  expect_true(all(is.na(unavailable$std_error) & is.na(unavailable$scale_df)))
  expect_true(all(is.finite(marginal$std_error) & is.finite(marginal$scale_df)))
  out <- plot(fit, errors = "asymptotic", band = "all", output = "data",
              perspective = FALSE, neval = 4L, random.seed = 613L)
  for (id in names(out$panels)) {
    panel <- out$panels[[id]]
    grid <- setNames(panel$grid, panel$variables$name)
    se <- predict(fit, exdat = grid["x"], ezdat = grid["z"], interval = "confidence")
    point <- as.data.frame(out, panel = id, band = "pointwise")
    expect_equal(point$lower, drop(se[, "lower"]), tolerance = 1e-12)
    sim <- as.data.frame(out, panel = id, band = "simultaneous")
    expect_true(all(is.finite(sim$lower)))
    meta <- out$inference[[out$targets$inference_id[match(sim$target_id[1L], out$targets$target_id)]]]
    expect_equal((sim$upper - sim$lower) / 2, meta$critical_value * sim$std_error, tolerance = 1e-12)
    expect_identical(sim$scale_df, rep_len(meta$family_scale_df, nrow(sim)))
    rows <- npplreghat(bw, exdat = grid["x"], ezdat = grid["z"], output = "matrix")
    distinct <- which(!duplicated(grid["z"]))
    ref <- .np_pljoint_family_scale(rows[distinct, , drop = FALSE], s)
    expect_equal(unique(sim$scale_df), ref$.np.plot.family.df)
    if (length(distinct) == 1L) {
      expect_equal(unique(sim$scale_df), s$df - 1L)
      expect_equal((sim$upper - sim$lower) / sqrt(rowSums(rows^2)),
                   rep((sim$upper[1L] - sim$lower[1L]) / sqrt(sum(rows[1L, ]^2)), nrow(rows)),
                   tolerance = 1e-11)
    }
  }
})

test_that("the common scale is continuous through numerical resolution", {
  pairs <- 8L
  left <- seq.int(1L, 2L * pairs, by = 2L)
  right <- left + 1L
  scale <- list(left = left, right = right, basis = matrix(0, pairs, 0L),
                residual = c(1, 3, rep(1, pairs - 2L)), df = pairs)
  scale.at <- function(strength) {
    h <- matrix(0, 2L, 2L * pairs)
    h[1L, c(left[1L], right[1L])] <- c(1, -1) / sqrt(2)
    h[2L, c(left[2L], right[2L])] <- strength * c(1, -1) / sqrt(2)
    h[2L, c(left[3L], right[3L])] <- sqrt(1 - strength^2) / sqrt(2)
    result <- .np_pljoint_family_scale(h, scale)
    expect_equal(result$.np.plot.family.df, pairs - 2L)
    result$.np.plot.family.se[1L]
  }
  near <- sqrt(.Machine$double.eps) * c(1 - 1e-10, 1 + 1e-10)
  expect_equal(scale.at(near[1L]), scale.at(near[2L]), tolerance = 1e-9)
  # The first direction is fully removed. For the second, the Gram
  # resolution is pairs * eps and the remaining fraction is 1 - 1/pairs.
  target <- sqrt((9 * (1 - 1 / pairs)^2 + pairs - 2L) / (pairs - 2L))
  expect_equal(scale.at(sqrt(.Machine$double.eps)), target, tolerance = 1e-12)
  expect_equal(scale.at(0.1), 1, tolerance = 1e-12)
})
