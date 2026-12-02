test_that("a binding scalar restriction adjusts the original fitted smoother", {
  x <- c(-1, -.58, -.26, -.04, .31, .63, .97)
  y <- c(1.7, 2.3, 3.4, 2.8, 1.9, .97, 1.2)
  b <- npregbw(xdat = data.frame(x), ydat = y, bws = .4, regtype = "ll",
               bandwidth.compute = FALSE)
  fit <- npreg(b)
  sc <- npshape(fit, "isotonic", at = "grid", grid = c(-.5, .5))
  level.row <- function(z) {
    X <- cbind(1, x - z)
    weighted <- dnorm((x - z)/.4) * X
    solve(crossprod(X, weighted), t(weighted))[1L, ]
  }
  row <- (level.row(.5) - level.row(-.5)) * y
  centered <- row - mean(row)
  w <- 1 - sum(row) * centered / sum(centered^2)
  expect_identical(class(sc), class(fit))
  expect_equal(unname(weights(sc)), w, tolerance = 1e-8)
  expect_equal(predict(sc, exdat = data.frame(x = .12)),
               sum(level.row(.12) * w * y), tolerance = 1e-8)
  expect_error(npreg(sc$bws), "constrained")
  expect_error(se(sc), "constrained")
  expect_identical(weights(npshaperefine(sc, .5)), weights(sc))
})

test_that("Gaussian refinement changes the fitted mixture only on request", {
  b <- npudensbw(dat = data.frame(z = c(-1, 1)), bws = .5, bandwidth.compute = FALSE)
  fit <- npshape(npudens(b), "antitonic", at = "sample")
  expect_identical(unname(weights(fit)), c(1, 1))
  expect_warning(p <- plot(fit, output = "data", neval = 3), "npshaperefine")
  expect_lt(p$panels[[1L]]$values$estimate[2L], p$panels[[1L]]$values$estimate[3L])
  s <- npshaperefine(fit, 0)
  # The two-centre inequality includes the documented level allowance.
  slack <- 1e-9 * dnorm(0,sd=.5)*(1+exp(-8))/2
  w2 <- (2*(exp(-2)-exp(-8)) + 2*slack/dnorm(0,sd=.5))/(1-exp(-8))
  expect_equal(unname(weights(s)), c(2 - w2, w2), tolerance = 1e-10)
  expect_identical(unname(weights(fit)), c(1, 1))
})

test_that("fit distance uses the original component levels on refinement", {
  x <- c(-1, -.58, -.26, -.04, .31, .63, .97)
  y <- c(1.7, 2.3, 3.4, 2.8, 1.9, .97, 1.2)
  b <- npregbw(xdat = data.frame(x), ydat = y, bws = .4, regtype = "lc",
               bandwidth.compute = FALSE)
  fit <- npreg(b)
  grid <- c(-.5, -.1, .3)
  level <- function(z) {
    k <- dnorm(outer(z, x, "-") / .4)
    sweep(k / rowSums(k), 2L, y, "*")
  }
  B <- level(grid)
  target <- sum(B[2L, ]) + .05
  constrained <- function(...) npshape(fit, at = "grid", grid = grid,
    lower = c(-Inf, target, -Inf), upper = c(Inf, target, Inf), ...)
  sc <- constrained(distance = "fits")
  sw <- constrained()
  expect_identical(weights(sw), weights(constrained(distance = "weights")))
  newer <- npshaperefine(sc, grid = .7)
  expect_identical(weights(newer), weights(sc))
  expect_identical(newer$shape$reference.nodes, grid)
  expect_error(constrained(distance = "unknown"), "arg")

  # Solve the equality-constrained quadratic by its Lagrange multipliers.
  Bscaled <- B / max(abs(rowSums(B)))
  kkt <- function(rows, rhs) {
    D <- crossprod(Bscaled) + diag(sqrt(.Machine$double.eps), length(x))
    inv <- solve(D, t(rows))
    1 + drop(inv %*% solve(rows %*% inv, rhs))
  }
  E <- rbind(1 + numeric(length(x)), B[2L, ])
  expect_equal(unname(weights(sc)), kkt(E, c(0, .05)), tolerance = 1e-7)
  loss <- function(w) sum((Bscaled %*% (w - 1))^2) / 2 +
    sqrt(.Machine$double.eps) * sum((w - 1)^2) / 2
  expect_lt(loss(weights(sc)), loss(weights(sw)))
  expect_equal(sc$shape$objective, loss(weights(sc)), tolerance = 1e-10)
  a <- level(.8)
  bound <- drop(a %*% weights(sc)) + .02
  r <- npshaperefine(newer, .8, lower = bound, upper = bound)
  expect_equal(unname(weights(r)), kkt(rbind(E, a), c(0, .05, bound - sum(a))),
               tolerance = 2e-7)
  expect_identical(r$shape$reference.nodes, grid)
})

test_that("regression derivative bands share the level weights and reproduce a polynomial oracle", {
  x <- seq(-1, 1, length.out = 12)
  y <- 2 + .4*x + .3*x^2 + .04*sin(4*x)
  h <- .4
  dat <- data.frame(x, y)
  model <- npreg(npregbw(y ~ x, data = dat, bws = h, regtype = "lp",
                         degree = 2L, bandwidth.compute = FALSE))
  grid <- c(-.35, 0, .35)
  # Local weighted least squares in powers centered at each evaluation point.
  row <- function(z, s) {
    level <- function(u) {
      U <- outer(x-u,0:2,"^")
      W <- dnorm((x-u)/h)*U
      solve(crossprod(U,W),t(W))[1L,]*y
    }
    # Five-point differences of independent fitted levels.
    step <- .0005
    switch(s+1L, level(z),
      (level(z-2*step)-8*level(z-step)+8*level(z+step)-level(z+2*step))/(12*step),
      (-level(z+2*step)+16*level(z+step)-30*level(z)+16*level(z-step)-level(z-2*step))/(12*step^2))
  }
  B <- t(vapply(grid, row, numeric(length(x)), s = 0L))
  E <- rbind(rep(1, length(x)), B[1, ], row(0, 1), row(.35, 2))
  delta <- c(0, .02, -.05, .07)
  target <- rowSums(E) + delta
  lower <- c(target[2L], -Inf, -Inf)
  upper <- c(target[2L], Inf, Inf)
  bounds <- list(list(s = 1L, lower = c(-Inf,target[3],-Inf),
                      upper = c(Inf,target[3],Inf)),
                 list(s = 2L, lower = c(-Inf,-Inf,target[4]),
                      upper = c(Inf,Inf,target[4])))
  for (metric in c("weights", "fits")) {
    sc <- npshape(model, at = "grid", grid = grid, lower = lower, upper = upper,
                          bounds = bounds, distance = metric)
    D <- if (metric == "weights") diag(length(x)) else
      crossprod(B/max(abs(rowSums(B)))) + sqrt(.Machine$double.eps) * diag(length(x))
    inv <- solve(D, t(E))
    expected <- 1 + drop(inv %*% solve(E %*% inv, delta))
    expect_equal(unname(weights(sc)), expected, tolerance = 2e-7)
    for (s in 1:2) {
      direct <- vapply(grid, function(z) sum(row(z, s) * weights(sc)), numeric(1))
      expect_equal(predict(sc, component = TRUE, grid = grid, gradient.order = s),
                   direct, tolerance = 1e-8)
    }
    expect_equal(predict(sc, newdata = data.frame(x = grid)), drop(B %*% weights(sc)), tolerance = 1e-8)
    expect_true(all(with(sc$shape$diagnostics, slack >= -tolerance-roundoff)))
  }
  sc0 <- npshape(model, at = "grid", grid = grid, lower = lower, upper = upper)
  named <- npshape(model, at = "grid", grid = grid,
                           bounds = list(list(s = 0, lower = lower, upper = upper)))
  expect_identical(weights(sc0), weights(named))
})

test_that("joint feasibility, refinement and finite-grid derivative diagnostics are explicit", {
  x <- seq(-1, 1, length.out = 14)
  y <- 2 + .6*x + .3*x^2
  model <- npreg(npregbw(xdat = data.frame(x), ydat = y, regtype = "ll",
                        bws = .35, bandwidth.compute = FALSE))
  ceiling <- function(x, intercept = .4) intercept + .05*x
  constraints <- list(list(s = 1, lower = -1), list(s = 1, upper = ceiling))
  g <- c(-.5, .15, .5)
  sc <- npshape(model, "nondecreasing", at = "grid", grid = g,
                        lower = 0, bounds = constraints)
  expect_error(npshaperefine(sc, .3), "resupply")
  expect_error(npshaperefine(sc, .3, bounds = list(list(s = 1, lower = -1),
               list(s = 1, upper = function(x) ceiling(x) + 1))), "differs")
  extended <- npshaperefine(sc, .3, bounds = constraints)
  fresh <- npshape(model, "nondecreasing", at = "grid", grid = c(g,.3),
                           lower = 0, bounds = constraints)
  expect_equal(weights(extended), weights(fresh), tolerance = 1e-7)
  expect_true(all(extended$shape$derivatives[["1"]]$fitted <= ceiling(sort(c(g,.3))) + 1e-8))
  expect_identical(weights(sc), weights(npshaperefine(sc, g, bounds = constraints)))
  expect_error(npshape(model, bounds = list(list(s = 2, upper = 0))), "unavailable")
  expect_error(npshape(model, bounds = list(list(s = .5, upper = 0))), "integer")
  expect_error(npshape(model, bounds = list(list(s = 1, lower = 2), list(s = 1, upper = 1))),
               "incompatible.*s = 1")
  expect_error(npshape(model, "nondecreasing", at = "grid", grid = c(0,1),
                               lower = c(1,0), upper = c(1,0)), "infeasible.*0 and 1")

  global <- npreg(npregbw(xdat = data.frame(x), ydat = y, regtype = "ll",
                          bws = 10, ckertype = "uniform", bandwidth.compute = FALSE))
  expect_error(npshape(global, c("nondecreasing", "nonincreasing"), at = "grid",
               grid = g, bounds = list(list(s = 1, lower = .5))),
               "infeasible.*lower\\(s=1\\)")
})

test_that("single-index bounds constrain the link slope at fixed index weights", {
  t <- seq(-1, 1, length.out = 14)
  x <- data.frame(a = t, b = sin(2*t))
  beta <- c(1, -.2)
  index <- drop(as.matrix(x) %*% beta)
  y <- 2 + index + .4 * index^2
  h <- .35
  fit <- npindex(npindexbw(xdat = x, ydat = y, bws = c(beta,h), regtype = "ll",
                           bandwidth.compute = FALSE))
  grid <- c(-.4, .1, .45)
  band <- list(list(s = 1L, upper = .6))
  sc <- npshape(fit, at = "grid", grid = grid, bounds = band)
  slope <- predict(sc, component = TRUE, grid = grid, gradient.order = 1L)
  manual <- vapply(grid, function(z) {
    X <- cbind(1, index - z)
    WX <- dnorm((index-z)/h)*X
    M <- crossprod(X,WX)
    theta <- solve(M,crossprod(WX,y*weights(sc)))
    dtheta <- solve(M,crossprod(WX,(index-z)/h^2*(y*weights(sc)-drop(X%*%theta))))
    theta[2L]+dtheta[1L]
  }, numeric(1))
  expect_equal(slope, manual, tolerance = 1e-8)
  expect_true(all(slope <= .6 + 1e-8))
  expect_true(sc$shape$solved)
  expect_equal(sc$beta, fit$beta)
  level <- function(u) predict(sc,newdata=data.frame(a=u,b=0))
  step <- 1e-5
  expect_equal((level(grid+step)-level(grid-step))/(2*step), slope, tolerance=1e-7)
  expect_error(npshape(fit, bounds = list(list(s = 2, lower = 0))), "unavailable")
})

test_that("Gaussian density slope and curvature bounds use a common proper mixture", {
  x <- c(-1, .15, 1)
  g <- c(-.3, 0, .35)
  h <- 1.2
  w <- c(.6, 1.3, 1.1)
  model <- npudens(npudensbw(dat = data.frame(x), bws = h, bandwidth.compute = FALSE))
  z <- outer(g, x, "-") / h
  K <- dnorm(z) / (length(x) * h)
  slope <- drop((-z * K / h) %*% w)
  curvature <- drop(((z^2 - 1) * K / h^2) %*% w)
  bounds <- list(list(s = 1L, lower = c(-Inf, slope[2], -Inf), upper = c(Inf, slope[2], Inf)),
                 list(s = 2L, lower = c(-Inf, -Inf, curvature[3]), upper = c(Inf, Inf, curvature[3])))
  for (metric in c("weights", "fits")) {
    sc <- npshape(model, "concave", lower = 0, at = "grid", grid = g,
                          bounds = bounds, distance = metric)
    expect_equal(unname(weights(sc)), w, tolerance = 1e-8)
    expect_equal(predict(sc, component = TRUE, grid = g, gradient.order = 1), slope)
    expect_equal(predict(sc, component = TRUE, grid = g, gradient.order = 2), curvature)
    expect_equal(predict(sc, edat = data.frame(x = g)), drop(K %*% w))
    expect_equal(integrate(function(t) predict(sc, component = TRUE, grid = t),
                           -Inf, Inf)$value, 1, tolerance = 1e-7)
    expect_identical(class(sc), class(model))
  }
  # Each kernel has a finite maximum slope; the simplex cannot exceed it.
  expect_error(npshape(model, at = "grid", grid = 0,
               bounds = list(list(s = 1, lower = 2))), "infeasible")
  expect_error(npshape(model, bounds = list(list(s = 3, upper = 0))), "unavailable")
})

test_that("density derivative hats preserve sign, bandwidth units, RHS columns and omitted rows", {
  x <- c(-1, .1, .8, 1.3)
  tx <- data.frame(x)
  e <- c(-.4, 0, .3, .3)
  bw <- npudensbw(dat = tx, bws = .9, bwscaling = TRUE, bandwidth.compute = FALSE)
  h <- bw$bandwidth$x
  rhs <- cbind(c(.8, .7, 1, 1.5), c(1, 0, 2, 1))
  for (s in 1:2) {
    z <- outer(e, x, "-") / h
    K <- dnorm(z) / (length(x) * h)
    A <- if (s == 1) -z*K/h else (z^2-1)*K/h^2
    H <- npudenshat(bw, tdat = data.frame(x = c(x, NA_real_)),
                    edat = data.frame(x = c(e, NA_real_)), s = s, y = rbind(rhs, c(0,0)))
    expect_equal(unname(as.vector(H)), as.vector(A), tolerance = 1e-10)
    expect_equal(attr(H, "Hy"), A %*% rhs, tolerance = 1e-10)
    expect_identical(attr(H, "s"), as.integer(s))
    expect_equal(npudenshat(bw, tx, data.frame(x = e), s = s, y = rhs, output = "apply"),
                 A %*% rhs, tolerance = 1e-10)
    expect_equal(npudenshat(bw, tx, s = s, y = rhs[,1], output = "apply"),
                 as.vector(npudenshat(bw, tx, tx, s = s) %*% rhs[,1]))
  }
  expect_equal(npudenshat(bw, tx, s = 2, edat = data.frame(x = 1e200),
                          output = "apply", y = rhs[,1]), 0)
  expect_error(npudenshat(bw, tx, s = 1.5), "s must be")
  ep <- npudensbw(dat = tx, bws = .6, ckertype = "epanechnikov", bandwidth.compute = FALSE)
  expect_error(npudenshat(ep, tx, s = 2), "Gaussian")
})

test_that("log-concavity restricts the returned Gaussian mixture on its nodes", {
  x <- c(-1, 1)
  fit <- npudens(npudensbw(dat = x, bws = .5, bandwidth.compute = FALSE))
  for (distance in c("weights", "fits")) {
    sc <- npshape(fit, "log-concave", at = "grid", grid = 0, distance = distance)
    expect_equal(sort(unname(weights(sc))), 1 + c(-1, 1) * sqrt(3-1e-9)/2, tolerance = 1e-10)
    density <- function(x) predict(sc, component = TRUE, grid = x)
    step <- .0001
    curv <- sum(c(1, -2, 1) * log(density(c(-step, 0, step)))) / step^2
    expect_lt(abs(curv), 1e-5)
    expect_identical(weights(npshaperefine(sc, 0)), weights(sc))
  }
  # A slope equality can select a singleton at either log-curvature boundary.
  for (direction in c(-1, 1)) {
    exact <- 1 + direction * x * sqrt(3)/2
    slope <- sum(x * dnorm(0, x, .5) * exact) / (2 * .5^2)
    touch <- npshape(fit, "log-concave", at = "grid", grid = 0,
                             bounds = list(list(s = 1, lower = slope, upper = slope)))
    expect_equal(unname(weights(touch)), exact, tolerance = 1e-12)
  }
  free <- npshape(fit, "log-concave", at = "sample")
  expect_identical(unname(weights(free)), c(1, 1))
  expect_warning(plot(free, output = "data", neval = 3), "log-concave")
  tightened <- npshaperefine(free, 0)
  expect_equal(sort(unname(weights(tightened))), 1 + c(-1, 1) * sqrt(3)/2)
  expect_error(npshape(fit, "log-concave", at = "grid", grid = 0,
               bounds = list(list(s = 1, lower = 0, upper = 0))), "infeasible")
})

test_that("a specified modal node orders both sides and persists on refinement", {
  fit <- npudens(npudensbw(dat = c(-1, 1), bws = .5, bandwidth.compute = FALSE))
  g <- c(-1.2, 0, 1)
  sc <- npshape(fit, c("unimodal", "log-concave"), mode = -1, at = "grid", grid = g)
  ord <- sc$shape$nodes
  expect_equal(ord$x, c(-1.2, -1, 0, 1))
  expect_true(all(diff(ord$fitted) * c(1, -1, -1) >= -1e-10))
  expect_true(all(with(sc$shape$diagnostics, slack >= -tolerance-roundoff)))
  added <- npshaperefine(sc, -.5)
  expect_equal(added$shape$mode, -1)
  expect_true(-.5 %in% added$shape$nodes$x)
  expect_equal(predict(sc, component = TRUE, grid = g),
               drop(outer(g, c(-1, 1), function(a,b) dnorm(a, b, .5)) %*% weights(sc))/2)
  expect_error(npshape(fit, "unimodal"), "finite numeric mode")
  expect_error(npshape(fit, "unimodal", mode = c(0,1)), "finite numeric mode")
  expect_error(npshape(fit, "log-concave", mode = 0), "mode requires")
  mode.only <- npshape(fit, "unimodal", mode = -1, at = "grid", grid = g)
  expect_true(mode.only$shape$solved)
})

test_that("three Gaussian centres satisfy joint curvature and slope at the analytic optimum", {
  x <- c(rep(-1, 3), 0, rep(1, 3))
  fit <- npudens(npudensbw(dat = x, bws = .5, bandwidth.compute = FALSE))
  outer.mass <- 7 / (1 + 3 * exp(-2))
  optimum <- ifelse(x == 0, 7 - outer.mass, outer.mass / 6)
  for (distance in c("weights", "fits")) {
    sc <- npshape(fit, "log-concave", at = "grid", grid = 0, lower = 0,
                          bounds = list(list(s = 1, lower = 0, upper = 0)),
                          distance = distance)
    expect_equal(unname(weights(sc)), optimum, tolerance = 2e-7)
    search <- sc$shape$log.search
    expect_lte(search$upper - search$lower, search$tolerance)
    expect_equal(search$upper, sc$shape$objective)
    expect_equal(sum(weights(sc)), 7)
  }
  withr::local_options(list(np.shape.log.max.nodes = 1))
  expect_error(npshape(fit, "log-concave", at = "grid", grid = 0),
               "search limit.*could not be certified")
})

test_that("partially linear slope bounds refit every linear coefficient", {
  z <- seq(-1, 1, length.out = 27)
  x <- cos(7*z) + .4*z
  group <- rep(c(2, 9, 5), length.out = length(z))
  X <- data.frame(x, group = ordered(group))
  Z <- data.frame(z)
  y <- 2 + sin(2*z) + .6*x - .3*group + .14*cos(8*z)
  h <- c(.31, .47, .39)
  b <- npplregbw(xdat = X, ydat = y, zdat = Z, regtype = "ll",
                 bws = matrix(h, 3), bandwidth.compute = FALSE)
  fit <- npplreg(b, txdat = X, tydat = y, tzdat = Z)
  # Independent local-linear intercept and slope rows in the original z units.
  rows <- function(at, bw, j) t(vapply(at, function(u) {
    design <- cbind(1, z - u)
    weighted <- dnorm((z - u)/bw) * design
    M <- crossprod(design,weighted)
    H <- solve(M,t(weighted))
    if (j==1L) return(H[1L,])
    dW <- (z-u)/bw^2*weighted
    H[2L,]+solve(M, t(dW)-crossprod(design,dW)%*%H)[1L,]
  }, numeric(length(z))))
  residual.x <- cbind(x - rows(z, h[2], 1) %*% x,
                      group - rows(z, h[3], 1) %*% group)
  C <- qr.solve(residual.x, diag(length(z)) - rows(z, h[1], 1))
  G <- function(at) rows(at, h[1], 2) -
    cbind(rows(at, h[2], 2) %*% x, rows(at, h[3], 2) %*% group) %*% C
  a <- drop(G(.15)) * y
  cap <- sum(a) - .4
  centered <- a - mean(a)
  expected <- 1 - .4 * centered / sum(centered^2)
  sc <- npshape(fit, at = "grid", grid = .15,
                        bounds = list(list(s = 1, upper = cap)))
  expect_equal(unname(weights(sc)), expected, tolerance = 1e-8)
  expect_equal(as.numeric(coef(sc)), drop(C %*% (expected * y)), tolerance = 1e-8)
  expect_true(all(abs(coef(sc) - coef(fit)) > 1e-4))
  at <- c(-.3, .15, .42)
  expect_equal(predict(sc, component = TRUE, grid = at, gradient.order = 1),
               drop(G(at) %*% (expected*y)), tolerance = 1e-8)
  expect_equal(sc$shape$derivatives[["1"]]$fitted, cap, tolerance = 1e-8)
  refit <- npplreg(b, txdat = X, tydat = y*expected, tzdat = Z)
  expect_identical(class(sc), class(fit))
  expect_equal(fitted(sc), fitted(refit), tolerance = 1e-8)

  # Count the complete Robinson evaluations during finalization.
  calls <- 0L
  full <- .np_shape_full
  testthat::local_mocked_bindings(.np_shape_full = function(...) {
    calls <<- calls + 1L
    full(...)
  }, .package = "npRmpi")
  expect_identical(.np_shape_finish(fit, sc$shape)$resid, sc$resid)
  expect_identical(calls, 1L)

  external <- npplreg(b, txdat = X, tydat = y, tzdat = Z, exdat = X, ezdat = -Z)
  calls <- 0L
  evaluated <- .np_shape_finish(external, sc$shape)
  expect_identical(calls, 2L)
  expect_identical(evaluated$resid, sc$resid)
  expect_false(identical(fitted(evaluated), fitted(sc)))
  expect_error(npshape(fit, bounds = list(list(s = 2, upper = 0))),
               "s = 2 is unavailable for this npplreg fit")
})

test_that("a selected smooth slope differentiates the moving coefficient fit", {
  z <- seq(-1, 1, length.out = 31)
  X <- data.frame(x = sin(8*z) + .2*z, v = cos(6*z) - .1*z)
  Z <- data.frame(z)
  y <- .7*cos(2*z) + X$x*(1 + sin(3*z)) + X$v*(.6*z^2 - .3)
  h <- .37
  bw <- npscoefbw(xdat = X, ydat = y, zdat = Z, bws = h, regtype = "ll",
                  bandwidth.compute = FALSE)
  fit <- npscoef(bw, txdat = X, tydat = y, tzdat = Z, iterate = FALSE, betas = TRUE)
  D <- cbind(1, z, X$x, X$x*z, X$v, X$v*z)
  # Differentiate independent Gaussian weighted least squares on unit responses.
  rows <- function(u, j) {
    k <- dnorm((z-u)/h)
    dk <- (z-u)*k/h^2
    M <- crossprod(D, k*D)
    theta <- solve(M, t(k*D))
    dtheta <- solve(M, t(dk*D) - crossprod(D, dk*D) %*% theta)
    basis.slope <- theta[2*j, ]
    rbind(curve = basis.slope + dtheta[2*j-1L, ] + u*dtheta[2*j, ],
          basis = basis.slope)
  }
  for (j in 1:2) {
    name <- c("(Intercept)", "x")[j]
    r <- rows(.2, j)
    a <- r[1L, ] * y
    cap <- sum(a) - .35
    centered <- a - mean(a)
    w <- 1 - .35*centered / sum(centered^2)
    sc <- npshape(fit, coefficient = name, at = "grid", grid = .2,
                          bounds = list(list(s = 1, upper = cap)))
    expect_identical(class(sc), class(fit))
    expect_equal(unname(weights(sc)), w, tolerance = 1e-8)
    expect_equal(sc$shape$derivatives[["1"]]$fitted, cap, tolerance = 1e-8)
    at <- c(.2, -.42, .57, .2)
    slopes <- predict(sc, component = TRUE, grid = at, gradient.order = 1)
    expect_equal(slopes, vapply(at, function(u) sum(rows(u,j)[1L, ]*w*y), numeric(1)),
                 tolerance = 1e-8)
    expect_gt(abs(sum(r[2L, ] * w*y) - cap), .01)
    weighted <- npscoef(bw, txdat = X, tydat = y*w, tzdat = Z, iterate = FALSE, betas = TRUE)
    expect_equal(sc$beta, unname(weighted$beta), ignore_attr = TRUE, tolerance = 1e-8)
    expect_equal(fitted(sc), fitted(weighted), tolerance = 1e-8)
  }
  expect_error(npshape(fit, coefficient = "x", bounds = list(list(s=2, upper=0))),
               "s = 2 is unavailable")
})

test_that("a regressor can also be the coefficient smoothing coordinate", {
  z <- seq(-1, 1, length.out = 19)
  Z <- data.frame(z)
  y <- 1 + z + sin(2.1*z)
  bw <- npscoefbw(xdat = Z, ydat = y, bws = .38, bandwidth.compute = FALSE)
  fit <- npscoef(bw, txdat = Z, tydat = y, iterate = FALSE)
  g <- c(-.4, .21, .62)
  sc <- npshape(fit, coefficient = "z", at = "grid", grid = g,
                        bounds = list(list(s = 1L, upper = .5)))
  curve <- function(u) npscoef(bw, txdat = Z, tydat = y*weights(sc),
    exdat = data.frame(z = u), iterate = FALSE, betas = TRUE)$beta[, 2L]
  eps <- 1e-5
  expect_equal(predict(sc, component = TRUE, grid = g, gradient.order = 1L),
               (curve(g+eps)-curve(g-eps))/(2*eps), tolerance = 1e-7)
})

test_that("factor index uses retained contrasts for the certified link", {
  d <- data.frame(x=seq(-1,1,length.out=45), g=ordered(rep(letters[1:3],15)))
  contrasts(d$g) <- contr.sum(3)
  d$y <- 2+sin(3*d$x)+.7*as.numeric(d$g)
  direction <- c(1,.63,-.42)
  axis <- drop(model.matrix(~x+g,d)[,-1]%*%direction)
  fit <- npindex(npindexbw(y~x+g,data=d,bws=c(direction,.35),bandwidth.compute=FALSE))
  old <- options(contrasts=c("contr.treatment","contr.helmert"))
  on.exit(options(old))
  identity <- npshape(fit,lower=-1e3)
  expect_equal(identity$shape$sample,unname(axis))
  expect_equal(fitted(identity),fitted(fit))
  expect_equal(unname(weights(identity)),rep(1,nrow(d)))
  sc <- npshape(fit,"nonincreasing")
  expect_equal(predict(sc,newdata=d),predict(sc,component=TRUE,grid=axis),tolerance=1e-8)
  expect_true(any(abs(weights(sc)-1)>1e-6))
})

test_that("density prediction preserves excluded and repeated evaluation rows", {
  d <- data.frame(x=seq(-1,1,length.out=15))
  f <- npudens(npudensbw(~x,data=d,bws=.3,bandwidth.compute=FALSE))
  sc <- npshape(f,at="grid",grid=0,upper=.4)
  new <- data.frame(x=c(.1,NA,.9,.1))
  old <- options(na.action="na.exclude")
  on.exit(options(old))
  expected <- predict(sc,component=TRUE,grid=new$x[-2L])
  expect_equal(as.numeric(predict(sc,newdata=new)),c(expected[1],NA,expected[-1]))
  options(na.action="na.omit")
  expect_equal(as.numeric(predict(sc,newdata=new)),expected)
})

test_that("tailed conditions return a certified projection below a feasible constant curve", {
  set.seed(770002)
  x <- rt(200,3)
  y <- 3+2*pnorm(x)+sin(3*x)/5+rnorm(200,sd=.25)
  # Expose the roundoff-sensitive tail at the bandwidth in the audit fixture.
  fit <- npreg(npregbw(xdat=data.frame(x),ydat=y,bws=.1504,regtype="lc",bandwidth.compute=FALSE))
  sc <- npshape(fit,"nondecreasing")
  witness <- length(x)/(y*sum(1/y))
  expect_lt(sc$shape$objective,sum((witness-1)^2)/2)
  cert <- sc$shape$optimality
  expect_lte(abs(cert$upper-cert$lower),cert$tolerance)
  expect_true(all(diff(predict(sc,component=TRUE)) >= -1e-8))
})

test_that("only automatically generated nodes acquire rounding aliases", {
  x <- c(-.3,-.23,0,.11,.4)
  y <- 2+x
  fit <- npreg(npregbw(xdat=data.frame(x),ydat=y,bws=.3,regtype="ll",bandwidth.compute=FALSE))
  near <- 2^(-56)
  explicit <- npshape(fit,grid=c(0,near),lower=0)
  expect_true(all(c(0,near) %in% explicit$shape$nodes$x))
  expect_identical(.np_shape_snap_generated(near,x),0)
})

test_that("semiparametric constraints preserve the original excluded rows", {
  old <- options(na.action="na.exclude")
  on.exit(options(old))
  set.seed(211)
  n <- 47L
  d <- data.frame(x=runif(n), z=runif(n), g=factor(rep(letters[1:3], length.out=n)))
  d$y <- 1 + sin(3*d$z) + d$x*(1+d$z)
  d$x[c(6,9)] <- NA
  d$y[c(3,7)] <- NA
  models <- list(
    index=npindex(npindexbw(y~x+g, data=d, subset=z>.05, bws=c(1,.6,-.3,.29), bandwidth.compute=FALSE)),
    partial=npplreg(npplregbw(y~x|z, data=d, subset=z>.05, bws=matrix(c(.21,.31),2), bandwidth.compute=FALSE)),
    coefficient=npscoef(npscoefbw(y~x|z, data=d, subset=z>.05, bws=.35, bandwidth.compute=FALSE), iterate=FALSE))
  for (name in names(models)) {
    f <- models[[name]]
    args <- if (name=="coefficient") list(coefficient="x") else list()
    unit <- do.call(npshape, c(list(object=f, lower=-1e3), args))
    expect_identical(is.na(fitted(unit)), is.na(fitted(f)))
    expect_equal(as.numeric(fitted(unit)), as.numeric(fitted(f)), tolerance=1e-8)
    sc <- do.call(npshape, c(list(object=f, constraint="nonincreasing"), args))
    expect_identical(is.na(fitted(sc)), is.na(fitted(f)))
    if (name=="coefficient") {
      expect_equal(nrow(sc$beta), length(fitted(f)))
      expect_true(all(is.na(sc$beta[is.na(fitted(f)),])))
    }
  }
})

test_that("the smooth-component fit metric preserves weight normalization after whitening", {
  z <- c(-1, -.68, -.36, -.13, .09, .34, .63, .89, 1.07)
  x <- c(.2, 1.1, -.4, .7, .31, 1.2, -.6, .9, .17)
  y <- 2 + sin(3*z) + x*(1 + .5*cos(3*z))
  knots <- c(-.35, .05, .45)
  bw <- npplregbw(xdat=data.frame(x), zdat=data.frame(z), ydat=y,
                  bws=matrix(c(.3,.45),2), bandwidth.compute=FALSE)
  sc <- npshape(npplreg(bw), "nonincreasing", at="grid", grid=knots, distance="fits")
  expect_equal(sum(weights(sc)), length(y), tolerance=1e-13)
  expect_true(all(diff(predict(sc, component=TRUE, grid=knots)) <= 1e-8))
  cert <- sc$shape$optimality
  expect_lte(abs(cert$upper-cert$lower), cert$tolerance)
})

test_that("the scale-relative objective commutes with response units and row order", {
  set.seed(884113)
  x <- rexp(100)
  y <- 3+2*pnorm(x)+sin(3*x)/5+rnorm(100,sd=.25)
  h <- npreg(y~x,regtype="ll")$bws$bw
  run <- function(ix, multiplier, distance) {
    fit <- npreg(npregbw(xdat=data.frame(x=x[ix]),ydat=y[ix]*multiplier,
                         bws=h,regtype="ll",bandwidth.compute=FALSE))
    npshape(fit,"concave",distance=distance)
  }
  for (d in c("weights","fits")) {
    ix <- seq_along(x)
    a <- run(ix,1,d)
    b <- run(rev(ix),1000,d)
    expect_lt(max(abs(unname(weights(a))-rev(unname(weights(b))))),1e-6)
    expect_equal(a$shape$objective,b$shape$objective,tolerance=1e-7)
    cert <- a$shape$optimality
    expect_lte(cert$upper-cert$lower,cert$tolerance)
    if (d=="weights") {
      # Independent 80-digit Gaussian moment and active-set solution.
      expect_equal(a$shape$objective,.0379687813514754,tolerance=1e-7)
    }
  }
})

test_that("fit distance retains all earlier comparisons over two refinements", {
  x <- seq(-1,1,length.out=17)
  y <- 2+sin(4*x)+.2*x
  model <- npreg(npregbw(xdat=data.frame(x),ydat=y,bws=.4,regtype="ll",
                         bandwidth.compute=FALSE))
  bounds <- list(list(s=1L,upper=function(x) .12+.01*x))
  a <- npshape(model,"nondecreasing",at="grid",grid=c(-.6,-.1,.7),
                       distance="fits",bounds=bounds)
  b <- npshaperefine(a,c(.4,-.8),bounds=bounds)
  cfit <- npshaperefine(b,c(-.26,.5),bounds=bounds)
  expect_identical(a$shape$scale,cfit$shape$scale)
  expect_identical(a$shape$reference.nodes,cfit$shape$reference.nodes)
  expect_length(cfit$shape$comparison.grids,3L)
  for (nodes in cfit$shape$comparison.grids) {
    v <- predict(cfit,component=TRUE,grid=nodes)
    expect_gte(min(diff(v)), -1e-9*a$shape$scale$level-1e-12)
  }
  expect_lte(cfit$shape$optimality$upper-cfit$shape$optimality$lower,
             cfit$shape$optimality$tolerance)
})

test_that("named and level restrictions preserve an ordinary global linear fit", {
  set.seed(450101)
  x <- runif(150,0,10)
  y <- 1+2*x+rnorm(length(x),sd=.5)
  fit <- npreg(npregbw(xdat=data.frame(x),ydat=y,bws=200*diff(range(x)),
                       regtype="ll",bandwidth.compute=FALSE))
  ordinary <- lm(y~x)
  expect_equal(unname(fitted(fit)),unname(fitted(ordinary)),tolerance=1e-10)
  for (s in list(npshape(fit,"nondecreasing"),npshape(fit,lower=-1e6),
                 npshape(fit,c("convex","concave"),at="sample"))) {
    expect_equal(unname(weights(s)),rep(1,length(x)),tolerance=0)
    expect_equal(unname(fitted(s)),unname(fitted(fit)),tolerance=1e-12)
  }
  # Force a binding level restriction. The result must remain a single line.
  cfit <- npshape(fit,at="grid",grid=c(1,5,9),upper=c(Inf,8,Inf))
  manual <- lm(I(y*unname(weights(cfit)))~x)
  expect_equal(unname(predict(cfit,newdata=data.frame(x=c(1,5,9)))),
               unname(predict(manual,newdata=data.frame(x=c(1,5,9)))),tolerance=1e-10)
})

test_that("global and finite-bandwidth predictions at the same coordinate agree across query batches", {
  old <- options(np.largeh = TRUE)
  on.exit(options(old), add = TRUE)
  x <- seq(-1, 1, length.out = 33)
  y <- 2 + x + sin(5*x)/4
  grid <- data.frame(x = c(-1.5, -1.5, -.5, 1.5, 3))
  for (method in c("lc", "ll")) {
    bw <- npregbw(xdat = data.frame(x), ydat = y, bws = 60, regtype = method,
                  bandwidth.compute = FALSE)
    fit <- npreg(bw)
    reference <- vapply(grid$x, function(q)
      unname(predict(fit, newdata = data.frame(x = q)))[1L], 0.0)
    joint <- predict(fit, newdata = grid)
    expect_equal(as.double(joint), reference, tolerance = 1e-12)
    H <- npreghat(bw, txdat = data.frame(x), exdat = grid)
    expect_equal(as.double(H %*% y), reference, tolerance = 1e-12)
    single <- npreghat(bw, txdat = data.frame(x), exdat = grid, y = y, output = "apply")
    expect_equal(as.double(single), reference, tolerance = 1e-12)
    weighted <- cbind(y, cos(2*x))
    act <- npreghat(bw, txdat = data.frame(x), exdat = grid, y = weighted, output = "apply")
    expect_equal(unname(act), unname(H %*% weighted), tolerance = 1e-12)
    if (method == "lc") {
      expect_equal(as.double(H[1L, ]), rep(1/length(x), length(x)), tolerance = 1e-14)
      bound <- npshape(fit, lower = -1e6,
        bounds = list(list(s = 1L, lower = 0, upper = 0)))
      expect_equal(as.double(weights(bound)), rep(1, length(x)), tolerance = 0)
      expect_error(npshape(fit, bounds = list(list(s = 1L, lower = .2))),
                   "infeasible")
    } else {
      bound <- npshape(fit, bounds = list(list(s = 1L, upper = .5)))
      manual <- lm(I(as.double(weights(bound))*y) ~ x)
      expect_equal(as.double(predict(bound, component = TRUE, grid = grid$x[1:4],
                                     gradient.order = 1L)),
                   rep(unname(coef(manual)[2L]), 4), tolerance = 1e-10)
      nodes <- bound$shape$nodes$x
      at.nodes <- predict(bound, component = TRUE, grid = nodes)
      with.outlier <- predict(bound, newdata = data.frame(x = c(nodes,3)))
      expect_equal(as.double(with.outlier[seq_along(nodes)]), as.double(at.nodes),
                   tolerance = 1e-12)
    }
    options(np.largeh = FALSE)
    expected <- vapply(grid$x, function(q) {
      k <- exp(-.5*((q-x)/60)^2)
      if (method == "lc") weighted.mean(y, k) else
        unname(predict(lm(y ~ x, weights = k), newdata = data.frame(x = q)))
    }, 0.0)
    expect_equal(as.double(predict(fit, newdata = grid)), expected, tolerance = 1e-12)
    options(np.largeh = TRUE)
  }
})

test_that("the large-bandwidth constant fit preserves the ordinary gradient operator", {
  old <- options(np.largeh = TRUE)
  on.exit(options(old), add = TRUE)
  X <- data.frame(x = seq(-1, 1, length.out = 17))
  y <- 2 + 3*X$x + cos(4*X$x)
  Y <- cbind(y, sin(X$x))
  grid <- data.frame(x = c(.3, -.6, .3))
  for (kernel in c("gaussian", "epanechnikov", "uniform"))
    for (method in c("lc", "lp")) {
      bw <- npregbw(xdat = X, ydat = y, bws = 200, ckertype = kernel,
                    regtype = method, degree = if (method == "lp") 0L else NULL,
                    bandwidth.compute = FALSE)
      ref <- vapply(seq_len(ncol(Y)), function(j)
        as.double(npreg(bw, txdat = X, tydat = Y[, j], exdat = grid,
                        gradients = TRUE, se = FALSE)$grad), numeric(nrow(grid)))
      H <- npreghat(bw, txdat = X, exdat = grid, s = 1L)
      applied <- npreghat(bw, txdat = X, exdat = grid, s = 1L, output = "apply", y = Y)
      expect_lt(max(abs(H %*% Y - ref)), 1e-14)
      expect_lt(max(abs(applied - ref)), 1e-14)
      if (kernel == "gaussian" && method == "lc") {
        fit <- npreg(bw, gradients = TRUE)
        panel <- plot(fit, output = "data", gradients = TRUE, neval = 5,
                      errors = "bootstrap", B = 39, random.seed = 42)$panels[[1L]]
        expect_true(all(panel$intervals$upper > panel$intervals$lower))
        expect_true(all(panel$values$estimate > 0))
        sc <- npshape(fit, bounds = list(list(s = 1L, lower = 0, upper = 0)))
        expect_equal(as.double(predict(sc, component = TRUE, grid = grid$x,
                                      gradient.order = 1L)), rep(0, nrow(grid)),
                     tolerance = 0)
      }
    }
})

test_that("empty LC derivative rows preserve their positions and valid neighbours", {
  old <- options(np.largeh = TRUE)
  on.exit(options(old), add = TRUE)
  X <- data.frame(x = 0:4)
  y <- c(1, 3, 2, 5, 4)
  grid <- data.frame(x = c(50, 1.5, 50, 1.5))
  bw <- npregbw(xdat = X, ydat = y, bws = 5, regtype = "lc", ckertype = "uniform",
                bandwidth.compute = FALSE)
  for (output in c("matrix", "apply", "constraint")) {
    expect_warning(value <- npreghat(bw, txdat = X, exdat = grid, s = 1L,
                                     y = y, output = output), "row.*1, 3")
    result <- switch(output, matrix = drop(value %*% y), apply = value,
                     constraint = colSums(value))
    expect_equal(as.double(result), c(NA_real_, 0, NA_real_, 0))
    if (output == "matrix") expect_equal(attr(value, "ridge.used"), rep(0, 4))
  }
})

test_that("npshape dispatches on a fitted object's class", {
  for (cls in c("default", "npregression", "singleindex", "plregression",
                "smoothcoefficient", "npdensity")) {
    expect_true(is.function(getS3method("npshape", cls)))
  }
  expect_error(npshape(1), "npshape requires a supported fitted estimator", fixed = TRUE)
  npshape.shapeprobe <- function(object, ...) "dispatched"
  expect_identical(npshape(structure(list(), class = "shapeprobe")), "dispatched")
})

test_that("shape regression plots use observed responses and leave unrestricted inference intact", {
  old <- options(np.messages = FALSE, np.plot.progress = FALSE)
  on.exit(options(old), add = TRUE)
  d <- data.frame(income = seq(-.9, .9, length.out = 60L))
  d$spending <- 2 + sin(3 * d$income) + .15 * cos(seq_len(nrow(d)))
  fit <- npreg(npregbw(spending ~ income, data = d, regtype = "ll", bws = .45,
                       bandwidth.compute = FALSE))
  grid <- seq(-.9, .9, length.out = 13L)
  sc <- npshape(fit, at = "grid", grid = grid, upper = replace(rep(Inf, 13L), 7L, 1.85))
  run <- function(shape = NULL) plot(fit, shape = shape, errors = "bootstrap",
    center = "bias-corrected", band = "simultaneous", B = 199L, alpha = .1,
    neval = 13L, random.seed = 173L, output = "data")
  reference <- run()
  comparison <- run(sc)
  p <- comparison$panels[[1L]]
  expect_identical(p$values, reference$panels[[1L]]$values)
  expect_identical(p$intervals, reference$panels[[1L]]$intervals)
  expect_true(all(is.finite(c(p$intervals$lower, p$intervals$upper, p$values$bias_corrected))))
  expect_identical(comparison$inference, reference$inference)
  expect_identical(p$display$shape$interval_owner, "unrestricted")
  expected <- as.double(predict(sc, newdata = data.frame(income = p$grid$eval_1)))
  expect_equal(as.data.frame(comparison)$constrained, expected, tolerance = 1e-10)
  expect_gt(max(abs(expected - p$values$estimate)), .05)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  alone <- plot(sc, neval = 13L, output = "plot-data")
  a <- alone$panels[[1L]]
  expect_identical(a$values$estimate, p$values$estimate)
  expect_equal(a$display$shape$estimate, expected, tolerance = 1e-10)
  expect_identical(a$display$overlay, reference$panels[[1L]]$display$overlay)
  expect_identical(a$display$overlay$value, d$spending)
  expect_identical(a$display$style$xlab, "income")
  expect_identical(trimws(a$display$style$ylab), "spending")
  expect_equal(nrow(a$intervals), 0L)
  custom <- plot(sc, sub = expression(alpha + beta), xlab = "Income", xlim = c(-.4, .7),
                 data.overlay = FALSE, output = "plot-data")
  expect_identical(custom$panels[[1L]]$display$style$sub, expression(alpha + beta))
  expect_identical(custom$panels[[1L]]$display$style$xlim, c(-.4, .7))
  expect_null(custom$panels[[1L]]$display$overlay)
  expect_silent(plot(comparison, legend = FALSE))
  expect_error(plot(fit, shape = fit), "constrained regression")
  via.shape <- plot(sc, errors = "bootstrap", center = "bias-corrected",
    band = "simultaneous", B = 199L, alpha = .1, neval = 13L, random.seed = 173L, output = "data")
  expect_identical(via.shape, comparison)
})

test_that("shape overlays compare the ordinary first gradients and preserve unrestricted intervals", {
  old <- options(np.messages = FALSE, np.plot.progress = FALSE)
  on.exit(options(old), add = TRUE)
  d <- data.frame(income = seq(-.9, .9, length.out = 60L))
  d$spending <- 2 + sin(3 * d$income) + .15 * cos(seq_len(nrow(d)))
  bw <- npregbw(spending ~ income, data = d, regtype = "ll", bws = .45,
                bandwidth.compute = FALSE)
  fit <- npreg(bw)
  sc <- npshape(fit, at = "grid", grid = c(-.9, 0, .9), upper = c(Inf, 1.85, Inf))
  inactive <- npshape(fit, lower = -100)
  expect_true(all(weights(inactive) == 1))
  run <- function(shape = NULL) plot(fit, shape = shape, gradients = TRUE,
    errors = "bootstrap", center = "bias-corrected", band = "all",
    B = 199L, alpha = .1, random.seed = 173L, neval = 13L, output = "data")
  ordinary <- run()
  comparison <- run(sc)
  same <- run(inactive)
  p <- comparison$panels[[1L]]
  expect_identical(p$values, ordinary$panels[[1L]]$values)
  expect_identical(p$intervals, ordinary$panels[[1L]]$intervals)
  expect_identical(comparison$inference, ordinary$inference)
  expect_identical(p$intervals, same$panels[[1L]]$intervals)
  expect_identical(same$panels[[1L]]$display$shape$estimate, p$values$estimate)
  expect_identical(p$display$shape$interval_owner, "unrestricted")
  expect_null(p$display$overlay)
  expect_true(all(is.finite(c(p$values$bias_corrected, p$intervals$lower, p$intervals$upper))))
  # Compute the coefficient of the local linear fit directly at each displayed x.
  wY <- unname(weights(sc)) * d$spending
  x <- p$grid$eval_1
  oracle <- vapply(x, function(at) {
    design <- cbind(1, d$income - at)
    unname(lm.wfit(design, wY, dnorm((d$income - at) / .45))$coefficients[2L])
  }, numeric(1))
  expect_equal(as.data.frame(comparison, band = "simultaneous")$constrained, oracle,
               tolerance = 1e-10)
  expect_gt(max(abs(p$display$shape$estimate - p$values$estimate)), .05)
  expect_identical(trimws(p$display$style$ylab), "d spending / d income")
  standalone <- plot(sc, gradients = TRUE, errors = "bootstrap", center = "bias-corrected",
    band = "all", B = 199L, alpha = .1, random.seed = 173L, neval = 13L, output = "data")
  expect_identical(standalone, comparison)
  expect_error(plot(fit, shape = sc, gradients = TRUE, gradient.order = 2L), "first")
})

test_that("shape plot data pair each single-index gradient with its own weighted target", {
  x <- data.frame(a = seq(-1, 1, length.out = 31L), b = cos(seq_len(31L)))
  y <- 2 + sin(3*x$a) + .3*x$b
  bw <- npindexbw(xdat = x, ydat = y, bws = c(1, .25, .42), bandwidth.compute = FALSE)
  fit <- npindex(bw)
  upper <- as.double(predict(npshape(fit, lower = -10), component = TRUE, grid = 0)) - .1
  sc <- npshape(fit, at = "grid", grid = c(-.5, 0, .5), upper = c(Inf, upper, Inf))
  a <- plot(sc, gradients = TRUE, neval = 7L, output = "data")
  expect_identical(a, plot(fit, shape = sc, gradients = TRUE, neval = 7L, output = "data"))
  first <- as.data.frame(a, target = a$targets$target_id[1L])
  second <- as.data.frame(a, target = a$targets$target_id[2L])
  expect_gt(max(abs(first$constrained - first$estimate)), .001)
  expect_equal(second$constrained, first$constrained * bw$beta[2L] / bw$beta[1L],
               tolerance = 1e-10)
})

test_that("shape projection clears a certified fit and preserves a failed projection's last line", {
  old <- options(np.messages = TRUE)
  on.exit(options(old), add = TRUE)
  project <- function(rows, bounds) {
    capture_progress_shadow_trace(
      .np_shape_linear_projection(rows, bounds, neq = 1L, B = NULL, density = FALSE),
      force_renderer = "single_line")
  }
  events <- function(result) vapply(result$trace, `[[`, "", "event")

  rows <- rbind(c(1, 1), c(1, 0))
  fit <- project(rows, c(2, 1.25))
  expect_equal(fit$value$weights, c(1.25, .75))
  expect_true(any(events(fit) == "render"))
  expect_identical(tail(events(fit), 1L), "finish")
  expect_false(any(events(fit) == "abort"))

  failed <- project(rbind(rows, c(-1, 0)), c(2, 1.25, -.75))
  expect_null(failed$value)
  expect_identical(tail(events(failed), 1L), "abort")
  expect_false(any(events(failed) == "finish"))
})
