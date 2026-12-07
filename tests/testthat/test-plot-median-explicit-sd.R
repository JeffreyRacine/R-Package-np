test_that("explicit median SD preserves the joint profile and its scope", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  withr::local_seed(17L)
  x <- runif(100L)
  d <- data.frame(x=x, y=sin(3*x)+rnorm(100L,sd=.3))
  fit <- nplsqreg(y~x, data=d, tau=.5, regtype="lp", degree=1L, bwtype="fixed", nmulti=1L)
  run <- function(...) suppressWarnings(plot(fit, center="bias-corrected", random.seed=417L,
                                              output="data", neval=7L, ...))
  before <- .Random.seed
  for (method in c("bootstrap","asymptotic")) {
    args <- if (method=="bootstrap") list(B=399L) else list()
    call <- function(...) do.call(run,c(list(errors=method),args,list(...)))
    ref <- call(band="all")
    z <- call(band="all",interval="sd")
    expect_identical(z$panels,ref$panels)
    expect_identical(z$request$interval,"sd")
    expect_true(all(summary(z)$bands$interval_argument=="explicit"))
    t <- z$panels[[1L]]$intervals
    v <- call(interval="sd")$panels[[1L]]$intervals
    expect_equal(v$lower,t$lower[t$band=="pointwise"])
    expect_equal(v$upper,t$upper[t$band=="pointwise"])
  }
  expect_identical(.Random.seed,before)
})
