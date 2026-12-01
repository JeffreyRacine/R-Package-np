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
