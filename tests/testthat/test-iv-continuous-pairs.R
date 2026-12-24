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

test_that("IV interval families respect the target and chronology", {
  i <- 1:64
  w <- sin(i/8)
  z <- w + .24*cos(i)
  y <- sin(z) + .15*cos(2*i)
  f <- npregiv(y,z,w,nmulti=1L,random.seed=203L)
  plain <- plot(f,gradients=TRUE,slope.method="differentiated",neval=5L,output="data")
  a <- plot(f,gradients=TRUE,slope.method="differentiated",neval=5L,
            errors="asymptotic",center="estimate",output="data")
  expect_equal(a$panels[[1]]$values$estimate,plain$panels[[1]]$values$estimate,
               tolerance=1e-12)
  expect_true(a$inference$iv_asymptotic$derivative_step > 0)
  for (law in c("fixed","geom")) {
    draw <- function(center, g=FALSE, block=4L)
      suppressWarnings(plot(f,errors="bootstrap",center=center,bootstrap=law,
        neval=5L,gradients=g,output="data",B=17L,
        boot.control=np_boot_control(blocklen=block)))
    for (center in c("estimate","bias-corrected")) {
      v <- draw(center)
      expect_identical(v$inference[[1]]$resampling_law,law)
      expect_equal(v$inference[[1]]$block_length,4L)
      expect_true(all(is.finite(v$panels[[1]]$values$std_error)))
    }
    expect_error(draw("bias-corrected",TRUE),"structural level")
    if (law=="fixed") expect_error(draw("estimate",block=64L),"rotates")
  }
  shape <- npshape(f,lower=-100,at="grid",ngrid=5L)
  draw <- function(lo) suppressWarnings(plot(shape,errors="bootstrap",bootstrap="inid",
    center="bias-corrected",band="simultaneous",band.target="constrained",
    band.bounds=list(lower=lo),B=17L,output="data"))
  expect_error(draw(-99),"certificate")
  restricted <- draw(-100)
  expect_identical(restricted$panels[[1]]$grid[[1]],shape$nodes)
  expect_equal(restricted$panels[[1]]$intervals$lower,
    pmax(-100,restricted$diagnostics$shape$band$unrestricted_intervals$lower))
})

test_that("conditional slope and level intervals retain the fitted anchor", {
  i <- 1:64
  w <- sin(i/8)
  z <- w + .24*cos(i)
  y <- sin(z) + .15*cos(2*i)
  x <- cos(i/3)
  f <- npregivderiv(y,z,w,x=x,nmulti=1L,regularization="rule-of-thumb",random.seed=203L)
  for (g in c(FALSE,TRUE)) {
    a <- plot(f,gradients=g,neval=5L,errors="asymptotic",output="data")
    p <- a$panels[[1]]
    q <- npregivderiv(.np_iv_tuning(f,"npregivderiv"),zeval=p$grid[[1L]],
                      xeval=rep(stats::median(x),5),se=TRUE)
    expect_equal(p$values$std_error,as.numeric(if(g) q$phi.prime.eval.se else q$phi.eval.se),
                 tolerance=1e-12)
    u <- suppressWarnings(plot(f,gradients=g,neval=5L,errors="bootstrap",
      center="estimate",bootstrap="inid",interval="percentile",B=17L,output="data"))
    expect_identical(u$panels[[1L]]$grid,p$grid)
    expect_equal(u$panels[[1L]]$values$estimate,p$values$estimate,tolerance=1e-12)
  }
})
