test_that("Gaussian pilot influence differentiates the donor weighted local fit", {
  x <- seq(-1, 1, length.out=29)
  y <- cos(.7+3*x) + .15*sin(8*x)
  direction <- sin(seq_along(x))
  direction <- direction-mean(direction)
  for (constant in c(FALSE, TRUE)) for (loo in c(FALSE, TRUE)) {
    actual <- .np_plot_lsq_linear_derivative(x,y,.34,loo,local.constant=constant)
    weighted.fit <- function(step) vapply(seq_along(x), function(i) {
      distance <- (x-x[i])/.34
      w <- exp(-distance^2/2)*(1+step*direction)
      if (loo) w[i] <- w[i]-1
      if (constant) return(sum(w*y)/sum(w))
      design <- cbind(1,distance)
      solve(crossprod(design,w*design),crossprod(design,w*y))[1]
    },numeric(1L))
    expect_equal(actual$value,weighted.fit(0),tolerance=1e-11)
    numeric.derivative <- (weighted.fit(1e-4)-weighted.fit(-1e-4))/2e-4
    expect_equal(drop(actual$derivative%*%direction),numeric.derivative,tolerance=1e-8)
  }
})

test_that("vector quantiles retain the owner of an estimated common scale", {
  member <- function(tau) list(tau=tau,scale=1:3,scale.type="supplied")
  members <- lapply(c(.75,.5,.25),member)
  members[[2]][c("scale.type","mean.fit","scale.fit")] <-
    list("pilot-ll",list(pilot=1L),list(pilot=2L))
  b <- list(tau=c(.75,.5,.25),pilot.shared=TRUE,fit.order=c(2L,1L,3L),tau.bws=members)
  views <- .np_plot_lsq_shift_members(b,c(.25,.75))
  expect_identical(views[[1]]$scale.fit,members[[2]]$scale.fit)
  expect_identical(views[[2]]$mean.fit,members[[2]]$mean.fit)
  expect_identical(b$tau.bws[[1]]$scale.type,"supplied")
  b$tau.bws[[3]]$scale <- 3:1
  expect_error(.np_plot_lsq_shift_members(b,.25),"does not share")
  b$fit.order <- c(2L,2L,1L)
  expect_error(.np_plot_lsq_shift_members(b,.25),"cannot identify")
})

test_that("vector plot resolution retains the index for each fitted probability", {
  one <- function(prob) {
    diag <- data.frame(band="simultaneous",order_index=as.integer(4*prob))
    list(err=matrix(0,1,3),se=1,all.err=list(),
         inference=list(resolution=diag,settings=list()))
  }
  p <- c(.75,.25)
  both <- .np_plot_quantile_common_panels(as.list(p),p,1L,one)
  expect_identical(both$inference$resolution$tau,p)
  expect_identical(both$inference$resolution$order_index,c(3L,1L))
})

test_that("Gaussian fitted-shift bands work between the quartiles", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("MPI unavailable")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  original <- options(np.messages=FALSE, np.plot.progress=FALSE)
  on.exit(options(original), add=TRUE)
  withr::local_seed(17L)
  x <- runif(100L)
  d <- data.frame(x=x, y=sin(3*x) + rnorm(100L, sd=0.3))
  model <- nplsqreg(y~x, data=d, tau=.4, regtype="lp", degree=1L,
                    bwtype="fixed", scale=rep(.3, length(x)))
  band <- function(interval) suppressWarnings(plot(model, center="bias-corrected",
    errors="asymptotic", band="simultaneous", interval=interval,
    neval=5L, xtrim=.2, gaussian.draws=99L, random.seed=47L, output="data"))
  entry <- .Random.seed
  padded <- as.data.frame(band("smoothing-envelope"), panel=1L, target=1L)
  raw <- as.data.frame(band("symmetric-sd"), panel=1L, target=1L)
  default <- suppressWarnings(plot(model, center="bias-corrected",
    errors="asymptotic", band="simultaneous", neval=5L, xtrim=.2,
    gaussian.draws=99L, random.seed=47L, output="data"))
  expect_identical(as.data.frame(default, panel=1L, target=1L), raw)
  expect_identical(default$request$interval, "symmetric-sd")
  expect_false("interval" %in% default$request$supplied)
  displacement <- abs(raw$bias_corrected - raw$estimate)
  expect_equal(padded$lower, raw$lower - displacement)
  expect_equal(padded$upper, raw$upper + displacement)
  expect_true(all(is.finite(raw$lower) & raw$lower <= raw$upper))
  expect_identical(.Random.seed, entry)
})

test_that("degree-zero fitted-shift Gaussian bands admit central probabilities", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("MPI unavailable")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  original <- options(np.messages=FALSE, np.plot.progress=FALSE)
  on.exit(options(original), add=TRUE)
  withr::local_seed(42L)
  x <- runif(100L)
  d <- data.frame(x=x, y=sin(3*x) + rnorm(100L, sd=.3))
  run <- function(prob) {
    fit <- nplsqreg(y~x, data=d, tau=prob, regtype="lp", degree=0L,
                    bernstein.basis=TRUE, bwtype="fixed", scale=rep(.3, nrow(d)))
    suppressWarnings(plot(fit, center="bias-corrected", errors="asymptotic",
      interval="symmetric-sd", band="simultaneous", gradients=TRUE,
      neval=5L, xtrim=.2, gaussian.draws=99L, random.seed=47L, output="data"))
  }
  table <- as.data.frame(run(.4),panel=1L,target=1L)
  expect_true(all(is.finite(table$lower) & table$lower <= table$upper))
  expect_error(run(.24), "qualified fitted shift")
})

test_that("the quadratic shift follows the fitted leave-one-out donor row", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("MPI unavailable")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  x <- seq(-1, 1, length.out=47L)
  frame <- data.frame(x=x)
  y <- cbind(sin(2*x) + .2*cos(12*x), exp(.1*x))
  h <- .43
  reg <- npregbw(xdat=frame, ydat=y[,1L], bws=h, bwscaling=FALSE,
                 bandwidth.compute=FALSE, regtype="lp", degree=2L, bernstein.basis=TRUE)
  z <- .np_plot_lsq_polynomial_leave(list(reg.bws=reg),x,y,h,2L)
  direction <- cos(seq_along(x))
  value <- function(step) t(vapply(seq_along(x), function(i) {
    u <- (x-x[i])/h
    weights <- exp(-.5*u^2)*(1+step*direction)
    weights[i] <- weights[i]-1
    design <- cbind(1,u,u^2)
    solve(crossprod(design,weights*design),crossprod(design,weights*y))[1L,]
  }, numeric(2L)))
  expect_equal(unname(cbind(z$response$value,z$scale$value)),unname(value(0)),tolerance=1e-10)
  derivative <- (value(1e-5)-value(-1e-5))/2e-5
  expect_equal(unname(cbind(z$response$derivative%*%direction,z$scale$derivative%*%direction)),
               unname(derivative),tolerance=1e-8)
})

test_that("compact fitted-shift rows preserve the omitted donor's frequency derivative", {
  skip_on_cran()
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  x <- seq(-1, 1, length.out=51L)
  y <- cbind(sin(x*4), .5+cos(x)/3)
  direction <- sin(seq_along(x))
  for (kernel in c("epanechnikov","uniform")) {
    h <- .3
    reg <- npregbw(xdat=data.frame(x), ydat=y[,1L], bws=h,
      bandwidth.compute=FALSE, bwscaling=FALSE, regtype="lp", degree=0L,
      bernstein.basis=TRUE, ckertype=kernel)
    z <- .np_plot_lsq_constant_leave(list(reg.bws=reg), x, y, h)
    weighted <- function(t) t(vapply(seq_along(x), function(i) {
      u <- (x-x[i])/h
      w <- (if (kernel=="uniform") as.numeric(abs(u)<1) else pmax(0,1-u^2/5)) *
        (1+t*direction)
      w[i] <- w[i]-1
      colSums(w*y)/sum(w)
    }, numeric(2L)))
    expect_equal(unname(cbind(z$response$value,z$scale$value)),unname(weighted(0)),tolerance=1e-10)
    observed <- cbind(z$response$derivative%*%direction,z$scale$derivative%*%direction)
    expect_equal(unname(observed),unname((weighted(1e-5)-weighted(-1e-5))/2e-5),tolerance=1e-8)
  }
})

test_that("known support uses the fitted normalized row for supplied-scale bands", {
  skip_on_cran()
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  x <- seq(.01,.99,length.out=49L)
  frame <- data.frame(x=x)
  y <- cbind(cos(4*x), .3+x^2)
  direction <- cos(seq_along(x)*.7)
  h <- .15
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    reg <- npregbw(xdat=frame,ydat=y[,1L],bws=h,bwscaling=FALSE,
      bandwidth.compute=FALSE,regtype="lp",degree=0L,bernstein.basis=TRUE,
      ckertype=kernel,ckerbound="fixed",ckerlb=0,ckerub=1)
    z <- .np_plot_lsq_constant_leave(list(reg.bws=reg),x,y,h)
    value <- function(step) t(vapply(seq_along(x), function(i) {
      u <- (x-x[i])/h
      w <- switch(kernel,gaussian=exp(-u^2/2),epanechnikov=pmax(0,1-u^2/5),
                  uniform=as.numeric(abs(u)<1))*(1+step*direction)
      w[i] <- w[i]-1
      colSums(w*y)/sum(w)
    },numeric(2L)))
    expect_equal(unname(cbind(z$response$value,z$scale$value)),unname(value(0)),tolerance=1e-10)
    expect_equal(unname(cbind(z$response$derivative%*%direction,z$scale$derivative%*%direction)),
                 unname((value(1e-5)-value(-1e-5))/2e-5),tolerance=1e-8)
  }
})

test_that("bounded fitted-shift eligibility follows degree, scale, probability and support", {
  b <- list(reg.bws=list(type="fixed", ckerorder=2L, basis="glp",
       bernstein.basis=TRUE, ckertype="gaussian", ckerbound="fixed", ckerlb=0, ckerub=1),
       degree.engine=2L, tau=.4, scale.type="supplied")
  expect_true(.np_plot_lsq_gaussian_eligible(b,TRUE))
  b$scale.type <- "estimated"
  expect_false(.np_plot_lsq_gaussian_eligible(b,TRUE))
  b$tau <- .5
  expect_true(.np_plot_lsq_gaussian_eligible(b,TRUE))
  b$reg.bws$ckertype <- "epanechnikov"
  b$degree.engine <- 1L
  expect_false(.np_plot_lsq_gaussian_eligible(b,FALSE))
  b$scale.type <- "supplied"
  expect_true(.np_plot_lsq_gaussian_eligible(b,TRUE))
  b$tau <- .4
  expect_false(.np_plot_lsq_gaussian_eligible(b,TRUE))
  b$reg.bws$ckertype <- "uniform"
  b$degree.engine <- 0L
  expect_true(.np_plot_lsq_gaussian_eligible(b,FALSE))
  expect_false(.np_plot_lsq_gaussian_eligible(b,TRUE))
  b$reg.bws$ckerub <- Inf
  expect_false(.np_plot_lsq_gaussian_eligible(b,FALSE))
})

test_that("estimated-scale projections reproduce perturbations of both pilot fits", {
  withr::local_seed(71L)
  x <- seq(-1,1,length.out=57L)
  y <- x^2 + .2*rnorm(length(x))
  h <- .41
  pilot <- function(values, step) {
    vapply(seq_along(x), function(i) {
      u <- (x-x[i])/h
      X <- cbind(1,u)
      w <- dnorm(u)*(1+step*cos(seq_along(x)))
      solve(crossprod(X,w*X),crossprod(X,w*values))[1L]
    }, numeric(1L))
  }
  mu <- pilot(y,0)
  variance <- pilot((y-mu)^2,0)
  reg <- list(ckertype="gaussian", ckerbound="none", type="fixed", regtype="ll",
              ckerorder=2L, bandwidth=list(x=h))
  state <- list(scale.type="estimated",reg.bws=reg,
                mean.fit=structure(list(fitted.values=mu,bws=reg),class="lm"),
                scale.fit=structure(list(fitted.values=variance,bws=reg),class="lm"))
  row <- rbind(sin(x),cos(x))/length(x)
  scale <- .nplsqreg_finalize_scale_pilot(variance,y-mu)
  projected <- .np_plot_lsq_scale_projection(state,x,y,scale)(row)
  target <- function(step) {
    e <- y-pilot(y,step)
    drop(row %*% .nplsqreg_finalize_scale_pilot(pilot(e^2,step),e))
  }
  expect_lt(max(abs(drop(projected %*% cos(seq_along(x))) -
                      (target(1e-5)-target(-1e-5))/2e-5)), 1e-8)
})
