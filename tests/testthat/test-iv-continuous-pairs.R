test_that("continuous IV pairs refit the level and its correction at fixed tuning", {
  set.seed(61919)
  w <- rnorm(64)
  v <- rnorm(64)
  z <- .85 * w + sqrt(1 - .85^2) * v
  y <- sin(z) + .35 * v + rnorm(64, sd = .3)
  at <- seq(-1.1, 1.1, length.out = 5L)
  fit <- npregiv(y, z, w, zeval = at, method = "landweber-fridman", nmulti = 1L)
  rng <- .Random.seed
  saved <- suppressWarnings(plot(fit, errors = "bootstrap", center = "bias-corrected",
    bootstrap = "inid", interval = "sd", band = "all", output = "data", B = 39L))
  expect_identical(.Random.seed, rng)
  expect_equal(saved$panels[[1L]]$values$estimate, as.numeric(fit$phi.eval), tolerance = 1e-7)
  expect_identical(names(saved$inference$iv_pairs$components), c("pointwise", "simultaneous", "bonferroni"))
  expect_equal(nrow(saved$panels[[1L]]$intervals), 15L)
  expect_match(saved$inference$iv_pairs$conditioning, "regularization path")
  expect_match(saved$inference$iv_pairs$correction_uncertainty, "re-estimated")
  expect_identical(summary(saved)$bands$interval, rep("sd", 3L))
  expect_identical(plot(fit, output = "data")$request$errors, "none")
  expect_error(plot(fit, errors = "bootstrap", center = "bias-corrected", output = "data"),
               'bootstrap="inid"', fixed = TRUE)
})

test_that("Landweber pairs use certified local rows for isolated donors", {
  set.seed(84310038L)
  w <- rnorm(100L)
  v <- rnorm(100L)
  z <- .85 * w + sqrt(1 - .85^2) * v
  y <- sin(z) + .4 * v
  tuning <- npregivbw(y, z = z, w = w, regtype = "ll", method = "landweber-fridman",
    bw = list(bw.E.y.w = .8, bw.E.y.z = .41, bw.resid.w = matrix(1.2),
              bw.resid.fitted.w.z = matrix(.19), norm.index = 1L))
  grid <- seq(min(z), max(z), length.out = 50L)
  set.seed(42L)
  draws <- replicate(3L, sample.int(length(y), replace = TRUE))[, 2:3, drop = FALSE]
  for (gradient in c(FALSE, TRUE)) {
    batch <- .np_iv_plot_batch(tuning, grid, gradient, NULL, draws)
    expect_true(all(batch$valid) && length(batch$valid) == ncol(draws))
    for (j in seq_len(ncol(draws))) {
      sample <- .np_iv_plot_subset(tuning, draws[, j])
      reference <- .np_iv_plot_curve_value(sample, grid, gradient, NULL)
      expect_equal(as.numeric(batch$value[j, ]), reference, tolerance = 1e-7)
    }
  }
})

test_that("the differentiated structural slope is an explicit SD choice", {
  set.seed(6831)
  w <- rnorm(64)
  v <- rnorm(64)
  z <- .9 * w + .4 * v
  y <- sin(z) + .35 * v + rnorm(64, sd = .3)
  fit <- npregiv(y, z, w, zeval = seq(-1, 1, length.out = 5),
                 method = "landweber-fridman", nmulti = 1L)
  args <- list(x = fit, gradients = TRUE, errors = "bootstrap", center = "bias-corrected",
               bootstrap = "inid", band = "simultaneous", output = "data", B = 19L)
  draw <- function(...) suppressWarnings(do.call(plot, utils::modifyList(args, list(...))))
  incumbent <- draw()
  reported <- draw(slope.method = "reported")
  differentiated <- draw(slope.method = "differentiated")
  expect_identical(incumbent$panels, reported$panels)
  expect_null(incumbent$inference$iv_pairs$derivative_step)
  expect_gt(differentiated$inference$iv_pairs$derivative_step, 0)
  expect_identical(differentiated$panels[[1]]$values$estimate, incumbent$panels[[1]]$values$estimate)
  expect_true("slope.method" %in% differentiated$request$supplied)
  expect_error(draw(slope.method = "differentiated", interval = "percentile"), "interval")
  all.scopes <- draw(slope.method = "differentiated", band = "all")
  limits <- all.scopes$panels[[1]]$intervals
  for (scope in c("pointwise", "simultaneous", "bonferroni")) {
    named <- draw(slope.method = "differentiated", band = scope)$panels[[1]]$intervals
    subset <- limits[limits$band == scope, , drop = FALSE]
    expect_equal(nrow(subset), nrow(named))
    expect_identical(subset$lower, named$lower)
    expect_identical(subset$upper, named$upper)
  }
  expect_error(draw(slope.method = "differentiated", gradients = FALSE), "gradients")
  expect_error(plot(fit, slope.method = "differentiated", output = "data"), "continuous IV")
})

test_that("corrected direct resamples share the realized polynomial projection", {
  x <- seq(-2, 2, length.out = 36L)
  y <- sin(x) + .5 * x
  cases <- list(seq_along(x), c(2:35, 2L, 30L))
  counts <- vapply(cases, tabulate, integer(length(x)), nbins = length(x))
  for (degree in 1:3) {
    for (type in if (degree == 1L) c("ll", "lp") else "lp") {
      b <- if (type == "ll")
        npregbw(xdat = data.frame(x), ydat = y, bws = .75, regtype = type,
                bandwidth.compute = FALSE) else
        npregbw(xdat = data.frame(x), ydat = y, bws = .75, regtype = type,
                degree = degree, bandwidth.compute = FALSE)
      A <- .np_iv_plot_projection(x, x, counts, b, cases, slope = TRUE)
      expect_false(is.null(A))
      v <- A$apply(y)
      expect_true(all(A$valid()))
      for (j in seq_along(cases)) {
        i <- cases[[j]]
        ref <- vapply(x[i], function(t) {
          u <- x[i] - t
          sw <- exp(-.25 * (u / .75)^2)
          qr.coef(qr(outer(u, 0:degree, "^") * sw), y[i] * sw)[2L]
        }, numeric(1L))
        expect_true(all(abs(v[i, j] - ref) <= 1e-12 * (1 + abs(ref))))
      }
    }
  }
  one <- rep(1L, length(x))
  A <- .np_iv_plot_projection(x, x, matrix(tabulate(one, length(x)), ncol = 1L),
                              b, list(one), reuse = TRUE)
  expect_false(A$valid()[1L])
})
