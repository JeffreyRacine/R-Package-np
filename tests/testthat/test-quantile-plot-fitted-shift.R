test_that("the fitted-shift minimum handles signed scale rows and zero mass", {
  residual <- c(-3, 4, 2, .1)
  scale <- c(-1, 2, 0, 3)
  count <- c(2L, 1L, 1L, 1L)
  for (tau in c(.25, .5, .75)) {
    loss <- function(a) {
      r <- residual - a * scale
      sum(count * r * (tau - (r < 0)))
    }
    a <- .np_plot_lsq_shift_minimum(residual, scale, count, tau)
    knots <- residual[scale != 0] / scale[scale != 0]
    expect_equal(loss(a), min(vapply(knots, loss, numeric(1L))))
  }
  expect_error(.np_plot_lsq_shift_minimum(residual, 0 * scale, count, .75), "unidentified")
})

test_that("repeated observations retain the correct single leave-one-out deletion", {
  x <- seq(-1, 1, length.out=9)
  y <- sin(2*x)
  counts <- cbind(rep(1L,9), c(2L,0L,1L,1L,2L,0L,0L,2L,1L))
  smoother <- .np_plot_lsq_smooth_draws(x, .6, counts, list(y), loo=TRUE)[[1L]]
  for (j in 1:2) for (i in which(counts[, j] > 0)) {
    ix <- rep(seq_along(x), counts[, j])
    ix <- ix[-match(i, ix)]
    z <- x[ix]-x[i]
    expected <- lm.wfit(cbind(1,z),y[ix],exp(-.5*(z/.6)^2))$coefficients[1L]
    expect_equal(smoother[i,j], unname(expected), tolerance=1e-12)
  }
})

test_that("the explicit location-scale envelope reaches the profiled shift provider", {
  request <- list(center="bias-corrected", errors="bootstrap", band="simultaneous",
                  interval="smoothing-envelope")
  normalized <- .np_plot_family_interval_request(request, "nplsqreg")
  expect_identical(normalized$plot.errors.boot.calibration, "smoothing-envelope")
  expect_identical(normalized$.np.interval.request$interval, "smoothing-envelope")
  request$interval <- NULL
  expect_null(.np_plot_family_interval_request(request,"nplsqreg")$plot.errors.boot.calibration)
})

test_that("a fixed zero shift at the median cancels the estimated scale", {
  bw <- list(call = quote(nplsqregbw(bandwidth.compute = FALSE)),
             optim = list(num.feval = 1L), tau = .5, delta = .5,
             scale.type = "estimated")
  expect_true(.np_plot_lsq_fixed_target(bw))
  bw$optim$num.feval <- 2L
  expect_false(.np_plot_lsq_fixed_target(bw))
  bw$optim$num.feval <- 1L
  bw$delta <- .5 + .Machine$double.eps
  expect_false(.np_plot_lsq_fixed_target(bw))
})

test_that("fixed transformations use the named regression envelope", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("MPI unavailable")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  original <- options(np.messages=FALSE, np.plot.progress=FALSE)
  on.exit(options(original), add=TRUE)
  withr::local_seed(39L)
  x <- data.frame(x=seq(-1,1,length.out=56L))
  y <- sin(2*x$x) + .25*cos(seq_len(nrow(x)))
  fit <- nplsqreg(txdat=x, tydat=y, tau=.75, delta=.75, scale=rep(.4,nrow(x)),
                  bws=.4, regtype="lp", degree=1L, bernstein.basis=TRUE,
                  bandwidth.compute=FALSE)
  child <- npreg(bws=fit$reg.bws, txdat=x, tydat=fit$bws$qdat)
  run <- function(object, interval) suppressWarnings(plot(object, center="bias-corrected",
    errors="bootstrap", interval=interval,
    bootstrap=if (interval=="outer-calibrated-percentile") "residual" else "inid",
    band="all", output="data", neval=5L,
    B=99L, random.seed=92L))
  for (interval in c("basic-envelope","basic-local-envelope","asymmetric-sd-envelope",
                     "outer-calibrated-percentile")) {
    z <- run(fit,interval)
    ref <- run(child,interval)
    for (scope in c("pointwise","simultaneous","bonferroni")) {
      limits <- function(v) as.data.frame(v,panel=1L,target=1L,band=scope)[c("lower","upper")]
      expect_equal(limits(z), limits(ref), tolerance=1e-12)
      expect_identical(z$inference[[1L]]$components[[scope]]$interval, interval)
    }
  }
  selected <- nplsqreg(txdat=x, tydat=y, tau=.75, scale=rep(.4,nrow(x)),
                       regtype="lp", degree=1L, bernstein.basis=TRUE)
  expect_error(run(selected,"basic-envelope"), "fixed transformed response")
})

test_that("bounded Gaussian local-constant pairs bands preserve the fitted shift", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("MPI unavailable")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  original <- options(np.messages=FALSE, np.plot.progress=FALSE)
  on.exit(options(original), add=TRUE)
  withr::local_seed(43L)
  x <- seq(.01,.99,length.out=100L)
  y <- sin(4*x) + rnorm(length(x),sd=.3)
  sigma <- .3 + x/4
  fit <- nplsqreg(y~x, data=data.frame(x,y), tau=.5, scale=sigma,
                  regtype="lp", degree=0L, bernstein.basis=TRUE,
                  ckerbound="fixed", ckerlb=0, ckerub=1)
  run <- function(gradient, law) suppressWarnings(plot(fit, errors="bootstrap",
    center="bias-corrected", interval="smoothing-envelope", bootstrap=law,
    gradients=gradient, band="simultaneous", output="data", neval=5L,
    B=199L, random.seed=47L, xtrim=.1))
  entry <- .Random.seed
  for (gradient in c(FALSE,TRUE)) {
    tab <- as.data.frame(run(gradient,"inid"), panel=1L, target=1L, band="simultaneous")
    expect_true(all(is.finite(tab$lower) & is.finite(tab$upper) & tab$lower<=tab$upper))
    expect_identical(entry, .Random.seed)
  }
  expect_error(run(FALSE,"wild"))
})

test_that("deleted polynomial shift derivatives agree with independent donor perturbations", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("MPI unavailable")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  withr::local_seed(68L)
  x <- data.frame(t=sort(runif(61L,-1,1)))
  n <- nrow(x)
  response <- cbind(y=cos(2*x$t)+rnorm(n,sd=.13),scale=.2+.07*x$t)
  k <- runif(n)/n
  weight <- rnorm(n)/n
  direction <- sin(seq_len(n))
  for (degree in c(2L,6L,10L)) {
    b <- npregbw(xdat=x, ydat=response[,1L], bws=.95, bandwidth.compute=FALSE,
                 regtype="lp", degree=degree, basis="glp", bernstein.basis=TRUE)
    result <- .np_plot_lsq_deleted_projection(b,x,response,k,weight)
    design <- cbind(1,stats::poly(x$t,degree))
    target <- function(step) {
      fitted <- vapply(seq_len(n), function(i) {
        w <- 1 + step*direction
        w[i] <- w[i]-1
        w <- w*dnorm((x$t-x$t[i])/.95)
        drop(design[i,,drop=FALSE] %*% solve(crossprod(design,w*design),crossprod(design,w*response)))
      }, numeric(2L))
      sum(-k*fitted[1L,]+weight*fitted[2L,])
    }
    slope <- function(step) (target(step)-target(-step))/(2*step)
    derivative <- (4*slope(1e-5)-slope(2e-5))/3
    expect_lt(abs(sum(result$derivative*direction)-derivative), 1e-8)
  }
})
