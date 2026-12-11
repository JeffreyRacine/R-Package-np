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

test_that("ordered regression SD reproduces the automatic absolute-root bands", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  withr::local_seed(314L)
  x <- runif(90)
  g <- ordered(rep(1:3, each=30))
  d <- data.frame(y=x+as.integer(g)+rnorm(90), x=x, g=g)
  for (mixed in c(FALSE, TRUE)) {
    bw <- if (mixed) {
      npregbw(y~x+g, data=d, bws=c(.3,.25), bandwidth.compute=FALSE, regtype="ll")
    } else {
      npregbw(y~g, data=d, bws=.25, bandwidth.compute=FALSE, regtype="lc")
    }
    model <- npreg(bw)
    for (method in c("asymptotic", "bootstrap")) {
      args <- list(x=model, errors=method, center="bias-corrected", band="all",
                   output="data", gradients=TRUE, neval=7L, perspective=FALSE,
                   random.seed=65L)
      if (method=="bootstrap") args$B <- 199L else args$gaussian.draws <- 199L
      automatic <- suppressWarnings(do.call(plot,args))
      explicit <- suppressWarnings(do.call(plot,c(args,list(interval="sd"))))
      expect_identical(explicit$panels,automatic$panels)
      expect_identical(explicit$request$interval,"sd")
      expect_true(all(summary(explicit)$bands$interval=="symmetric-sd"))
    }
  }
})
