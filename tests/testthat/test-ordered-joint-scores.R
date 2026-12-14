test_that("corrected case scores retain their panel, independent pairs and seed", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.plot.progress = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(771209)
  n <- 110L
  x <- sort(runif(n, -1, 2))
  z <- rnorm(n)
  g <- factor(sample(letters[1:3], n, TRUE))
  o <- ordered(sample(1:4, n, TRUE))
  y <- sin(2*x) + .5*z^2 + (g == "b") + .2*as.integer(o) + rnorm(n, sd = .4)
  cls <- factor(ifelse(x + .6*z + rnorm(n, sd = .7) > .4, "hi", "lo"))
  d <- data.frame(x, o, y, cls)
  verify <- function(fit, owner, ...) {
    a <- list(x = fit, ..., errors = "bootstrap", center = "bias-corrected",
              neval = 7L, B = 99L, band = "all", output = "data")
    set.seed(414)
    before <- .Random.seed
    obj <- do.call(plot, a)
    expect_identical(.Random.seed, before)
    expect_false(".np.move" %in% obj$request$supplied)
    expect_true(all(vapply(obj$inference, function(s)
      identical(s$construction, owner) && identical(s$resampling_law, "inid"), TRUE)))
    expect_true(all(vapply(obj$panels, function(p)
      all(is.finite(p$intervals$lower), is.finite(p$intervals$upper),
          p$intervals$lower <= p$intervals$upper), TRUE)))
    named <- do.call(plot, c(a, list(bootstrap = "inid")))
    expect_identical(obj$panels, named$panels)
    expect_identical(.Random.seed, before)
    a$band <- NULL
    implicit <- do.call(plot, a)
    a$band <- "pointwise"
    explicit <- do.call(plot, a)
    expect_identical(.Random.seed, before)
    expect_identical(implicit$panels, explicit$panels)
    for (j in seq_along(implicit$inference)) {
      s <- implicit$inference[[j]]
      part <- s$components$pointwise
      expect_identical(s$construction, owner)
      expect_identical(part, explicit$inference[[j]]$components$pointwise)
      expect_identical(part$calibration, s$calibration)
      expect_identical(part$endpoint_construction, s$endpoint_construction)
      if (owner == "mixed-median-score")
        expect_identical(part$interval, s$calibration)
    }
    saved <- unserialize(serialize(obj, NULL))
    expect_identical(summary(saved), summary(obj))
    expect_identical(.Random.seed, before)
    invisible(obj)
  }
  # ordered
  f <- npcdens(npcdensbw(y ~ o, data = d, bws = c(.4, .25),
                         regtype = "lc", bandwidth.compute = FALSE))
  v <- verify(f, "conditional-transport-score", perspective = FALSE)
  expect_true(all(v$panels[[1]]$intervals$lower >= 0))
  h <- verify(f, "conditional-transport-score", perspective = FALSE, gradients = TRUE)
  expect_true(any(h$panels[[1]]$intervals$lower < 0))
  expect_error(plot(f, errors = "bootstrap", center = "bias-corrected",
                    perspective = FALSE, interval = "percentile", neval = 7L,
                    B = 99L, output = "data"), "percentile")
  # class
  m <- npconmode(npcdensbw(cls ~ x + o, data = d, bws = c(0, .4, .3),
                           regtype = "lc", bandwidth.compute = FALSE), probabilities = TRUE)
  hi <- verify(m, "class-mixed-score", level = "hi")
  lo <- verify(m, "class-mixed-score", level = "lo")
  for (j in seq_along(hi$panels)) {
    a <- hi$panels[[j]]$intervals
    b <- lo$panels[[j]]$intervals
    expect_true(all(a$lower >= 0, a$upper <= 1))
    expect_equal(a$lower + b$upper, rep(1, nrow(a)), tolerance = 1e-10)
  }
  # fitted
  f <- nplsqreg(y ~ x + o, data = d, tau = .5, regtype = "ll")
  verify(f, "mixed-median-score")
  v <- verify(f, "mixed-median-score", gradients = TRUE)
  crit <- v$inference[[1]]$calibration_details$critical_components
  expect_equal(crit$degree, 3)
  expect_true(all(crit$sign.benchmark > 0))
  expect_true(crit$simultaneous >= crit$joint.empirical)
})
