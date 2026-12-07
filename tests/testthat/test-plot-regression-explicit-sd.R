test_that("explicit SD keeps the selected regression construction across scopes", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  withr::local_seed(711L)
  x <- runif(100)
  d <- data.frame(x=x,y=2*x+rnorm(100))
  fit <- npreg(y~x,data=d,regtype="ll",nmulti=1L)
  run <- function(...)suppressWarnings(plot(fit,output="data",neval=7L,center="bias-corrected",
                                          random.seed=417L,...))
  before <- .Random.seed
  for(method in c("bootstrap","asymptotic")){
    args <- if(method=="bootstrap")list(B=399L) else list()
    call <- function(...)do.call(run,c(list(errors=method),args,list(...)))
    ref <- call(band="all",gradients=TRUE)
    sd <- call(band="all",interval="sd",gradients=TRUE)
    expect_identical(sd$panels,ref$panels)
    expect_identical(sd$request$interval,"sd")
    expect_true(all(summary(sd)$bands$interval=="symmetric-sd"))
    t <- sd$panels[[1]]$intervals
    v <- call(interval="sd",gradients=TRUE)$panels[[1]]$intervals
    expect_equal(v$lower,t$lower[t$band=="pointwise"])
    expect_equal(v$upper,t$upper[t$band=="pointwise"])
  }
  expect_identical(before,.Random.seed)
})
