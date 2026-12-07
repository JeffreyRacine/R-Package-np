test_that("corrected class probabilities share the complete affine correction across scopes", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(743L)
  d <- data.frame(z = runif(120))
  d$y <- factor(rbinom(nrow(d), 1, plogis(3 * d$z - 1)))
  f <- npconmode(y ~ z, data = d, probabilities = TRUE)
  run <- function(errors, ...) plot(f, errors = errors, center = "bias-corrected",
      view = "fixed", neval = 9L, level = "1", output = "data", random.seed = 883L, ...)
  before <- .Random.seed
  for (law in c("bootstrap", "asymptotic")) {
    v <- run(law, band = "all")
    b <- summary(v)$bands
    expect_true(all(b$construction == "class-indicator-affine"))
    if (law == "bootstrap") {
      expect_identical(v$request$bootstrap, "wild")
      expect_true(all(b$resampling == "rademacher"))
    } else {
      expect_equal(sum(b$interval == "normal-sd"), 2L)
    }
    p <- v$panels[[1L]]
    for (scope in c("pointwise", "simultaneous", "bonferroni")) {
      h <- run(law, band = scope)$panels[[1L]]
      expect_equal(h$values$bias_corrected, p$values$bias_corrected)
      ii <- p$intervals$band == scope
      expect_equal(h$intervals$lower, p$intervals$lower[ii])
      expect_equal(h$intervals$upper, p$intervals$upper[ii])
    }
    # plot.conmode defaults to the named pointwise construction.
    omitted <- run(law)
    expect_equal(omitted$panels[[1L]]$intervals,
                 run(law, band = "pointwise")$panels[[1L]]$intervals)
    normal <- run(law, band = "pointwise", interval = "normal-sd")
    expect_equal(summary(normal)$bands$interval, "normal-sd")
    expect_equal(normal$panels[[1L]]$values$bias_corrected, p$values$bias_corrected)
    if (law == "bootstrap") {
      expect_equal(summary(omitted)$bands$interval, "symmetric-sd")
      expect_true(all(b$reported_draws == 399L))
    } else {
      expect_equal(is.na(b$reported_draws), b$band != "simultaneous")
      expect_equal(normal$panels[[1L]]$intervals, omitted$panels[[1L]]$intervals)
    }
  }
  wild <- run("bootstrap",bootstrap="wild",interval="percentile",band="all")
  expect_true(all(summary(wild)$bands$interval=="percentile"))
  expect_true(all(summary(wild)$bands$resampling=="rademacher"))
  explicit <- suppressWarnings(run("bootstrap", bootstrap = "inid", band = "simultaneous"))
  expect_false(any(summary(explicit)$bands$construction %in% "class-indicator-affine"))
  expect_identical(.Random.seed, before)
})

test_that("explicit class SD keeps its law and every scope agrees with all", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(743L)
  d <- data.frame(z = runif(120))
  d$y <- factor(rbinom(nrow(d), 1, plogis(3*d$z-1)))
  f <- npconmode(y ~ z, data=d, probabilities=TRUE)
  run <- function(...) plot(f, errors="bootstrap", center="bias-corrected",
                            view="fixed", neval=9L, level="1", output="data",
                            random.seed=883L, B=399L, ...)
  before <- .Random.seed
  auto <- run(band="all")
  expect_identical(auto$request$bootstrap, "wild")
  expect_equal(run(band="all",interval="sd")$panels[[1L]]$intervals,
               auto$panels[[1L]]$intervals)
  pair <- run(bootstrap="inid",interval="sd",band="all")
  expect_identical(pair$request$interval,"sd")
  b <- summary(pair)$bands
  expect_true(all(b$resampling=="inid"))
  expect_true(all(grepl("linearized pairs",b$correction_uncertainty)))
  p <- pair$panels[[1L]]
  for (scope in c("pointwise","simultaneous","bonferroni")) {
    u <- run(bootstrap="inid",interval="sd",band=scope)$panels[[1L]]$intervals
    v <- p$intervals[p$intervals$band==scope,]
    expect_equal(u$lower,v$lower)
    expect_equal(u$upper,v$upper)
    expect_equal((u$upper+u$lower)/2,p$values$bias_corrected)
    if (scope=="simultaneous")
      expect_lt(diff(range((u$upper-u$lower)/(2*p$values$std_error))),1e-9)
    if (scope=="pointwise") {
      h <- run(bootstrap="inid",interval="sd")$panels[[1L]]$intervals
      expect_equal(h$lower,u$lower)
      expect_equal(h$upper,u$upper)
    }
  }
  expect_error(run(bootstrap="geom",interval="sd"),"interval='sd'")
  expect_error(run(bootstrap="fixed",interval="sd"),"interval='sd'")
  expect_identical(.Random.seed,before)
})
