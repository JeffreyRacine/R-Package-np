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

test_that("adaptive reflection retains estimates and reports unavailable density SEs", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  x <- ((seq_len(200) - .5)/200)^2
  y <- c(1, .35, 0, .35)
  donors <- c(x, -x, 2-x)
  notices <- character()
  fit <- withCallingHandlers(
    npuniden.reflect(x, y, h = 24, a = 0, b = 1, bwtype = "adaptive_nn"),
    warning = function(w) {
      notices <<- c(notices, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(notices, 1L)
  expect_match(notices, "adaptive nearest-neighbour.*sd.f = NA.*dependence.*reflections")
  expect_identical(fit$sd.f, rep(NA_real_, length(y)))
  expect_identical(fit$h, 24)
  expect_identical(fit$f, 3*fitted(npudens(tdat = donors, edat = y, bws = 24,
                                           bwtype = "adaptive_nn", se = FALSE)))
  expect_identical(fit$F, 3*fitted(npudist(tdat = donors, edat = y, bws = 24,
                                           bwtype = "adaptive_nn")) - 1)
  expect_identical(fit$sd.F, sqrt(abs(fit$F*(1-fit$F)/length(x))))
})

test_that("reflected density overlap retains signed lobes and the local scale", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  overlap <- getFromNamespace(".np_reflect_overlap", "npRmpi")
  distance <- c(0, .26, .63, 1.09, 1.43, 1.92, 2.4)
  for (k in c("gaussian", "epanechnikov")) for (o in c(2, 4, 6, 8)) {
    conv <- npksum(bws = 1, txdat = c(0, 1), exdat = 2*distance,
                    operator = "convolution", ckertype = k, ckerorder = o,
                    return.kernel.weights = TRUE)$kw[1L, ]
    expect_equal(overlap(distance, k, o), unname(conv/conv[1L]), tolerance = 1e-8)
  }
  expect_equal(overlap(distance, "uniform", 2L), pmax(0, 1-distance))
  for (m in 1:4) {
    K <- function(z) Reduce("+", lapply(seq_len(m), function(j)
      (-1)^(j+1)*choose(m, j)*dnorm(z, sd = sqrt(j))))
    r <- vapply(distance, function(t)
      integrate(function(z) K(z-t)*K(z+t), -Inf, Inf, rel.tol = 1e-10)$value, 0)
    expect_equal(overlap(distance, "beta", 2*m), r/r[1L], tolerance = 1e-9)
  }
  x <- ((seq_len(200) - .5)/200)^2
  y <- c(1, .95, 0, .4)
  donors <- c(x, -x, 2-x)
  h <- vapply(y, function(t) sort(abs(donors-t))[24L], 0)
  expect_gt(length(unique(h)), 1L)
  fit <- npuniden.reflect(x, y, 24, a = 0, b = 1, bwtype = "generalized_nn")
  ordinary <- npudens(tdat = donors, edat = y, bws = 24,
                      bwtype = "generalized_nn", se = TRUE)
  recovered <- fitted(ordinary)/(2*sqrt(pi)*length(donors)*se(ordinary)^2)
  expect_equal(unname(recovered), h, tolerance = 1e-9)
  expect_equal((fit$sd.f/(3*se(ordinary)))^2, 1+exp(-(y/h)^2)+exp(-((1-y)/h)^2),
               tolerance = 1e-9)
})

test_that("univariate uncertainty uses training sample size", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE); on.exit(options(old))
  X <- seq(.02,.98,length.out = 31)
  Y <- c(.15,.43,.8)
  edge <- npuniden.reflect(X, c(0,.18,.5), h=.18, a=0, b=Inf)
  expect_equal(edge$sd.f^2, edge$f * (1+exp(-(c(0,.18,.5)/.18)^2)) /
                 (2*sqrt(pi)*.18*length(X)), tolerance=1e-10)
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

test_that("reflected SEs follow rounded, extended and fixed fit bandwidths", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = TRUE)
  on.exit(options(old), add = TRUE)
  x <- ((seq_len(167) - .37)/167)^1.21
  y <- c(0, .038, .155)
  donors <- c(x, -x)
  for (k in c(10.5, 10.8, 11.5, 338)) {
    fit <- npuniden.reflect(x, y, h = k, b = Inf, bwtype = "generalized_nn")
    lookup <- min(round(k), length(donors) - 1L)
    radius <- vapply(y, function(t) sort(abs(donors-t))[lookup], 0) *
      round(k)/lookup
    density <- vapply(seq_along(y), function(i)
      sum(dnorm(donors, y[i], radius[i]))/length(x), 0)
    expect_equal(fit$f, density, tolerance = 1e-9)
    variance <- density * (1 + exp(-(y/radius)^2)) /
      (2 * sqrt(pi) * length(x) * radius)
    expect_equal(fit$sd.f, sqrt(variance), tolerance = 1e-9)
    expect_identical(fit$h, k)
  }
  notices <- character()
  fixed <- npuniden.reflect(x, y, h = .09, b = Inf)
  resolved <- withCallingHandlers(
    npuniden.reflect(x, y, h = .09, b = Inf, bwtype = "adaptive_nn",
                     bwmethod = "normal-reference"),
    warning = function(w) {
      notices <<- c(notices, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("normal-reference", notices, fixed = TRUE)))
  expect_false(any(grepl("sd.f = NA", notices, fixed = TRUE)))
  expect_equal(resolved, fixed, tolerance = 1e-12)
})
