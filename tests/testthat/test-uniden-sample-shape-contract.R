test_that("one-sided boundary SEs use the actual squared donor kernels", {
  x <- (seq_len(200) - .5)/200
  h <- .08
  y <- .03
  edge <- npuniden.boundary(x, 0, h, a = 0, b = Inf, kertype = "gaussian1")
  expect_equal(edge$sd.f, sqrt(edge$f/(sqrt(pi)*h*length(x))), tolerance = 1e-10)
  m <- sqrt(y*(y+h))
  reference <- list(
    gamma = function(u) dgamma(u, y/h + 1, rate = 1/h),
    rigaussian = function(u) exp(-(u-m)^2/(2*h*u))/sqrt(2*pi*h*u),
    fbl = function(u) {
      z <- u/h
      .75*(1-y/h - 1.25*(1-2*y/h)*z^2)*(z-2)^2/h
    })
  for (k in names(reference)) {
    donor <- reference[[k]]
    bound <- if (k == "fbl") 2*h else Inf
    r <- integrate(function(u) donor(u)^2, 0, bound, rel.tol = 1e-10)$value
    fit <- npuniden.boundary(x, y, h, a = 0, b = Inf, kertype = k)
    expect_equal(fit$sd.f, sqrt(abs(fit$f)*r/length(x)), tolerance = 1e-9)
  }
  endpoint <- npuniden.boundary(x, 0, h, a = 0, b = Inf, kertype = "rigaussian")
  expect_true(is.na(endpoint$sd.f))
  upper <- npuniden.boundary(1-x, 1-y, h, a = -Inf, b = 1, kertype = "fbu")
  expect_equal(upper$sd.f, fit$sd.f, tolerance = 1e-10)
})

test_that("univariate uncertainty uses training sample size", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE); on.exit(options(old))
  X <- seq(.02,.98,length.out = 31)
  Y <- c(.15,.43,.8)
  single <- npuniden.boundary(X, .5, h=.18, a=-Inf, b=Inf)
  pair <- npuniden.boundary(X, c(.5,.7), h=.18, a=-Inf, b=Inf)
  expect_equal(single$sd.f, sqrt(single$f/(2*sqrt(pi)*.18*length(X))),
               tolerance=1e-12)
  expect_identical(single$sd.f, pair$sd.f[1])

  for (fun in list(npuniden.boundary, npuniden.reflect)) {
    a <- fun(X, Y, h = .18, a = 0, b = 1)
    b <- fun(X, rep(Y,2), h = .18, a = 0, b = 1)
    expect_identical(a$f, b$f[seq_along(Y)])
    expect_equal(a$sd.f, b$sd.f[seq_along(Y)], tolerance = 0)
    expect_equal(a$sd.F, sqrt(abs(a$F*(1-a$F)/length(X))), tolerance = 0)
    expect_equal(b$sd.F, sqrt(abs(b$F*(1-b$F)/length(X))), tolerance = 0)
  }
  a <- npuniden.sc(X,Y,h=.18,lb=0,ub=10)
  b <- npuniden.sc(X,rep(Y,2),h=.18,lb=0,ub=10)
  expect_true(a$solve.QP && b$solve.QP)
  expect_equal(a$f, b$f[seq_along(Y)], tolerance=0)
  expect_equal(a$se.f, b$se.f[seq_along(Y)], tolerance=0)
  expect_equal(a$se.f.sc, b$se.f.sc[seq_along(Y)], tolerance=1e-12)
  expect_equal(a$se.F, sqrt(abs(a$F*(1-a$F)/length(X))), tolerance=0)
  expect_equal(a$se.F.sc, sqrt(abs(a$F.sc*(1-a$F.sc)/length(X))), tolerance=0)
  # Y=X already had the correct denominator in these two owners.
  for (fun in list(npuniden.boundary, npuniden.reflect)) {
    all <- fun(X,h=.18,a=0,b=1)
    some <- fun(X,Y=X[c(2,15,30)],h=.18,a=0,b=1)
    expect_equal(some$sd.f,all$sd.f[c(2,15,30)],tolerance=0)
  }
})

test_that("one-sided density constraints build conformable quadratic programs", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  X <- seq(.05,.95,length.out=12)
  for (bounds in list(list(lb=0),list(ub=10),list(lb=0,ub=10),list(lb=0,ub=Inf),
                      list(lb=.9),list(ub=1.1))) {
    fit <- do.call(npuniden.sc,c(list(X=X,Y=X,h=.25),bounds))
    expect_true(fit$solve.QP)
    if (!is.null(bounds$lb)) expect_gte(min(fit$f.sc)+1e-10,bounds$lb)
    if (!is.null(bounds$ub)) expect_lte(max(fit$f.sc)-1e-10,bounds$ub)
  }
  expect_error(npuniden.sc(X,h=.25,lb=c(0,.1)),"numeric scalars")
})

test_that("shape mass and derivative normalization respect coordinate and scale", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  X <- seq(.05,.95,length.out=12)^2; Y <- seq(.1,.9,length.out=7)
  raw <- npuniden.sc(X,Y,h=.3,constraint="mono.incr")
  adjusted <- npuniden.sc(X,Y,h=.3,constraint="mono.incr",integral.equal=TRUE)
  # The identity-distance QP isolates row ownership from inherited conditioning
  # of A %*% t(A); default-distance normalization is tested separately below.
  ordered <- npuniden.sc(X,Y,h=.3,constraint="mono.incr",integral.equal=TRUE,
                         function.distance=FALSE)
  reordered <- npuniden.sc(rev(X),rev(Y),h=.3,constraint="mono.incr",integral.equal=TRUE,
                           function.distance=FALSE)
  expect_true(raw$solve.QP && adjusted$solve.QP && reordered$solve.QP)
  # Independently compute total integral of the unconstrained density.
  xx <- sort(c(Y,X))
  f <- vapply(xx,function(x) mean(dnorm((x-X)/.3)/(.3*(pnorm((1-x)/.3)-pnorm(-x/.3)))),0.)
  # This irregular grid requires nonuniform trapezoidal quadrature, not
  # the uniform-grid endpoint correction.
  total <- sum(diff(xx)*(head(f,-1)+tail(f,-1))/2)
  expect_equal(raw$f.integral,total,tolerance=1e-13)
  expect_equal(ordered$f.sc,rev(reordered$f.sc),tolerance=1e-8)
  expect_equal(ordered$f.sc.deriv,rev(reordered$f.sc.deriv),tolerance=1e-8)
  factor <- raw$f.sc.integral/raw$f.integral
  expect_equal(adjusted$f.sc,raw$f.sc/factor,tolerance=1e-13)
  expect_equal(adjusted$f.sc.deriv,raw$f.sc.deriv/factor,tolerance=1e-13)
  lograw <- npuniden.sc(X,Y,h=.3,constraint="log-concave")
  logadjusted <- npuniden.sc(X,Y,h=.3,constraint="log-concave",integral.equal=TRUE)
  expect_true(lograw$solve.QP && logadjusted$solve.QP)
  expect_equal(lograw$f.sc.deriv,logadjusted$f.sc.deriv,tolerance=0)
})
