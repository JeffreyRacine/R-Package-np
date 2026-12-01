test_that("beta joint scalar rows preserve literal deletion and NN occurrence errors", {
  set.seed(42301)
  d <- data.frame(z = c(0, sort(runif(26)), 1), x = rnorm(28), y = rnorm(28))
  d$u <- factor(rep(0:1, 14))
  for (bt in c("fixed", "generalized_nn", "adaptive_nn")) {
    w <- c(if (bt == "fixed") .16 else 9, .2)
    a <- list(bws = w, ckertype = "beta", ckerbound = "fixed", ckerlb = 0,
              ckerub = 1, bwtype = bt, bandwidth.compute = FALSE)
    bw <- do.call(npplregbw, c(list(formula = y ~ x | z + u, data = d, plmethod = "joint.cv"), a))
    h <- npplreghat(bw, output = "matrix")
    expect_equal(drop(h %*% d$y), fitted(npplreg(bw)), tolerance = 1e-10)
    folds <- c(1L, 9L, 28L)
    obs <- .np_pljoint_apply(bw$smoother, d[c("z","u")], cbind(d$y), folds = folds)
    for (i in seq_along(folds)) {
      j <- folds[i]
      sm <- do.call(npregbw, c(list(xdat = d[-j, c("z","u")], ydat = d$y[-j]), a))
      expect_equal(as.numeric(obs[i, ]), as.numeric(npreg(sm, exdat = d[j, c("z","u")])$mean),
                   tolerance = 1e-11)
    }
  }
  d$z[1:5] <- 0
  expect_error(npplreg(npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", ckertype = "beta",
                         ckerbound = "fixed", ckerlb = 0, ckerub = 1, bwtype = "generalized_nn",
                         bws = 2, bandwidth.compute = FALSE)), class = "np_nn_zero_radius")
})

test_that("joint beta training and query rows agree with ordinary multivariate beta fits", {
  set.seed(47389)
  n <- 33L
  d <- data.frame(z = sort(runif(n)), v = runif(n), u = factor(rep(0:2, length.out = n)),
                  x = rnorm(n), y = rnorm(n))
  z <- d[c("z", "v", "u")]
  q <- c(1L, 9L, 33L)
  for (type in c("fixed", "generalized_nn", "adaptive_nn")) {
    a <- list(bws = c(rep(if (type == "fixed") .23 else 12, 2), .16), ckertype = "beta",
              ckerbound = "fixed", ckerlb = c(0, 0), ckerub = c(1, 1),
              bwtype = type, bandwidth.compute = FALSE)
    bw <- do.call(npplregbw, c(list(xdat = d["x"], zdat = z, ydat = d$y, plmethod = "joint.cv"), a))
    fit <- npplreg(bw)
    slope <- unname(coef(fit))
    partial <- d$y - d$x * slope
    sm <- do.call(npregbw, c(list(xdat = z, ydat = partial), a))
    for (field in c("sdev", "nconfac", "ncatfac", "sfactor", "sumNum"))
      expect_equal(bw$smoother[[field]], sm[[field]], tolerance = 1e-12, ignore_attr = TRUE)
    expect_equal(fitted(npreg(bw$smoother, txdat = z, tydat = partial)),
                 fitted(npreg(sm, txdat = z, tydat = partial)), tolerance = 1e-11)
    expected <- d$x * slope + fitted(npreg(sm, txdat = z, tydat = partial))
    expect_equal(as.double(fitted(fit)), as.double(expected), tolerance = 1e-11)
    expect_equal(as.double(npplreghat(bw, y = d$y)), as.double(expected), tolerance = 1e-11)
    prediction <- d$x[q] * slope + npreg(sm, txdat = z, tydat = partial, exdat = z[q, ])$mean
    expect_equal(as.double(predict(fit, exdat = d[q, "x", drop = FALSE], ezdat = z[q, ])),
                 as.double(prediction), tolerance = 1e-11)
  }
})

test_that("signed beta CV uses the signed donor total in each deleted fit", {
  set.seed(47389)
  n <- 33L
  d <- data.frame(z = sort(runif(n)), v = runif(n), u = factor(rep(0:2, length.out = n)),
                  x = rnorm(n), y = rnorm(n))
  z <- d[c("z", "v", "u")]
  rhs <- as.matrix(d[c("y", "x")])
  a <- list(bws = c(.21, .21, .16), ckertype = "beta", ckerorder = 4L,
            ckerbound = "fixed", ckerlb = c(0, 0), ckerub = c(1, 1))
  bw <- do.call(npplregbw, c(list(xdat = d["x"], zdat = z, ydat = d$y, plmethod = "joint.cv",
                                 bandwidth.compute = FALSE), a))
  oracle <- t(vapply(seq_len(n), function(i) {
    w <- as.double(do.call(npksum, c(list(txdat = z[-i, ], exdat = z[i, ],
                                          return.kernel.weights = TRUE, bandwidth.divide = TRUE), a))$kw)
    c(sum(w), drop(crossprod(w, rhs[-i, ])) / sum(w))
  }, numeric(3)))
  expect_true(any(oracle[, 1L] < 0))
  deleted <- .np_pljoint_apply(bw$smoother, z, rhs, folds = seq_len(n))
  expect_equal(as.double(deleted), as.double(oracle[, -1L]), tolerance = 1e-10)
  residual <- rhs - oracle[, -1L]
  slope <- sum(residual[, 1L] * residual[, 2L]) / sum(residual[, 2L]^2)
  fit <- npplreg(bw)
  expect_equal(as.double(coef(fit)), slope, tolerance = 1e-10)
  expect_equal(fit$fval, mean((residual[, 1L] - slope * residual[, 2L])^2), tolerance = 1e-10)
})

test_that("second-order joint beta local-linear fits use the physically deleted row", {
  set.seed(9813)
  d <- data.frame(z = c(0, runif(18), 1), x = rnorm(20), y = rnorm(20))
  args <- list(bws = .18, ckertype = "beta", regtype = "ll", ckerbound = "fixed",
               ckerlb = 0, ckerub = 1, bandwidth.compute = FALSE)
  joint <- do.call(npplregbw, c(list(formula = y ~ x | z, data = d, plmethod = "joint.cv"), args))
  at <- 1L
  ordinary <- do.call(npregbw, c(list(xdat = d[-at, "z", drop = FALSE], ydat = d$y[-at]), args))
  expected <- npreg(ordinary, txdat = d[-at, "z", drop = FALSE], tydat = d$y[-at],
                    exdat = d[at, "z", drop = FALSE])$mean
  actual <- .np_pljoint_apply(joint$smoother, d["z"], cbind(d$y, d$x), folds = at)
  expect_equal(as.numeric(actual[1L, 1L]), as.numeric(expected), tolerance = 1e-10)
  args$regtype <- "lp"
  args$degree <- 2L
  expect_error(do.call(npplregbw, c(list(formula = y ~ x | z, data = d, plmethod = "joint.cv"), args)),
               "positive-degree joint beta")
})

test_that("joint beta local-linear ridge decisions respect the coordinate system of the stored support", {
  set.seed(1201)
  n <- 36L
  z <- round(rbeta(n, .6, .6) * 2^20) / 2^20
  z[c(1, 2, n)] <- c(0, 0, 1)
  z[5:7] <- z[5]
  x <- rnorm(n)
  y <- sin(2*pi*z) + .5*x + .3*rnorm(n)
  u <- factor(rep(c("a", "b"), length.out = n))
  rows <- function(origin, scale) {
    d <- data.frame(x, y, u, z = origin + scale*z)
    b <- npplregbw(y ~ x | z + u, data = d, bws = c(.05*scale, .24),
                   bandwidth.compute = FALSE, plmethod = "joint.cv", regtype = "ll",
                   ckertype = "beta", ckerbound = "fixed", ckerlb = origin,
                   ckerub = origin + scale)
    .np_pljoint_apply(b$smoother, d[c("z", "u")], as.matrix(d[c("y", "x")]),
                      folds = seq_len(n))
  }
  reference <- rows(0, 1)
  for (scale in c(1, 64)) {
    transformed <- rows(1000, scale)
    expect_identical(attr(transformed, "ridge.used"), attr(reference, "ridge.used"))
    expect_lt(max(abs(transformed-reference)), 1e-9)
  }
})

test_that("joint beta local-linear rank refusal suggests removing redundant predictors", {
  set.seed(171)
  d <- data.frame(z = runif(32), x = rnorm(32), y = rnorm(32))
  d$v <- d$z
  bw <- npplregbw(y ~ x | z + v, data = d, bws = c(.2, .2), regtype = "ll",
                  plmethod = "joint.cv", ckertype = "beta", ckerbound = "fixed",
                  ckerlb = c(0, 0), ckerub = c(1, 1), bandwidth.compute = FALSE)
  expect_error(npplreg(bw),
               "rank deficient\\. Check for redundant or nearly collinear continuous predictors\\.$")
})
