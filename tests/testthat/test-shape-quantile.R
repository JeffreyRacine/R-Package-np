test_that("the location-scale level operator acts on the retained shifted response", {
  x <- seq(-1, 1, length.out = 29L)
  d <- data.frame(x, y = 1 + x + .8*x^2 + .4*sin(3*x) + .22*sin(21*x))
  b <- nplsqregbw(bws = y ~ x, data = d, bw = .32, delta = .65, tau = .75,
                  scale = rep(.6, length(x)), regtype = "ll", bandwidth.compute = FALSE)
  fit <- nplsqreg(bws = b)
  e <- data.frame(x = c(-.8, -.53, -.27, 0, .26, .54, .8))
  h <- nplsqreghat(fit, e)
  expect_equal(drop(h %*% b$qdat), as.double(predict(fit, exdat = e)), tolerance = 1e-9)
  expect_equal(as.double(nplsqreghat(fit, output = "apply")), as.double(fitted(fit)))
  rhs <- cbind(b$qdat, d$y)
  expect_equal(unname(as.matrix(nplsqreghat(b, e, rhs, "apply"))),
               unname(as.matrix(h %*% rhs)), ignore_attr = TRUE)
  expect_gt(max(abs(h %*% d$y - h %*% b$qdat)), .1)

  external <- nplsqreg(bws = b, exdat = data.frame(x = c(.3, NA, .6)))
  expect_equal(as.double(nplsqreghat(external) %*% b$qdat), as.double(fitted(external)))
  with.resid <- npshape(nplsqreg(bws = b, residuals = TRUE), "concave", at = "grid", grid = e$x)
  expect_equal(as.double(residuals(with.resid)), d$y - as.double(fitted(with.resid)))
  ordinary <- with.resid$unrestricted
  implicit <- plot(ordinary, shape=with.resid, output="data")
  explicit <- plot(ordinary, shape=with.resid, gradients=FALSE, xlab=NULL, output="data")
  expect_identical(implicit$request$argument_origin, list(version=1L, supplied="output"))
  expect_setequal(explicit$request$argument_origin$supplied, c("gradients","xlab","output"))
  expect_identical(explicit$panels[[1L]]$values, implicit$panels[[1L]]$values)
  for (distance in c("weights", "fits")) {
    sc <- npshape(fit, "concave", at = "grid", grid = e$x, distance = distance)
    child <- npshape(fit$fit, "concave", at = "grid", grid = e$x, distance = distance)
    expect_equal(weights(sc), weights(child))
    expect_equal(as.double(predict(sc, newdata = e)), as.double(h %*% (b$qdat * weights(sc))),
                 tolerance = 1e-8)
    expect_identical(npshaperefine(sc, e$x[1]), sc)
    expect_true(.13 %in% npshaperefine(sc, .13)$nodes)
  }
})

test_that("quantile restrictions re-invert one conditional distribution at new coordinates", {
  skip_if_not_installed("nloptr")
  x <- seq(-1, 1, length.out = 29L)
  d <- data.frame(x, y = 1 + x + .8*x^2 + .4*sin(3*x) + .22*sin(21*x))
  e <- c(-.8, -.55, -.27, 0, .26, .54, .8)
  b <- npcdistbw(y ~ x, data = d, bws = c(.14, .28), regtype = "lc", bandwidth.compute = FALSE)
  fit <- npqreg(bws = b, tau = .55, tol = 1e-12, small = 1e-12)
  for (restriction in c("nondecreasing", "convex", "concave")) {
    sc <- npshape(fit, restriction, at = "grid", grid = c(e, e[1L]))
    w <- as.double(weights(sc))
    v <- as.double(predict(sc, newdata = data.frame(x = e)))
    slack <- switch(restriction, nondecreasing = diff(v), concave = -diff(diff(v)/diff(e)),
                    convex = diff(diff(v)/diff(e)))
    expect_gte(min(slack), -1e-7)
    expect_gt(max(abs(w - 1)), .01)
    expect_gte(min(w), 0)
    expect_equal(sum(w), length(x), tolerance = 1e-10)
    # An independent scalar G(y|x) inversion at points outside the solve.
    for (z in c(-.61, .19, .72)) {
      mass <- dnorm((x-z)/.28) * w
      root <- uniroot(function(q) sum(mass*(pnorm((q-d$y)/.14) - .55)),
                      range(d$y), tol = 1e-12)$root
      expect_equal(as.double(predict(sc, exdat = data.frame(x = z))), root, tolerance = 1e-8)
    }
  }
  sc <- npshape(fit, "nondecreasing", at = "grid", grid = c(0, .2, .4))
  expect_true(all(weights(sc) == 1))
  expect_identical(fitted(sc), fitted(fit))
  p <- plot(fit, output = "data", neval = 9)
  comp <- plot(sc, output = "data", neval = 9)
  expect_identical(p$panels[[1L]]$values, comp$panels[[1L]]$values)
  expect_identical(p$panels[[1L]]$intervals, comp$panels[[1L]]$intervals)
  expect_identical(comp$panels[[1L]]$display$shape$estimate, p$panels[[1L]]$values$estimate)
  expect_error(plot(sc, band.target = "constrained"), "unrestricted intervals")
  expect_error(npshape(npqreg(bws = b, tau = c(.3,.7)), "convex"), "one tau")
  expect_error(npshape(fit, "convex", distance = "fits"), "weights")
})

test_that("reflected convex and concave quantiles give the same dense-grid weights", {
  skip_if_not_installed("nloptr")
  x <- seq(-1, 1, length.out = 29L)
  y <- 1 + x + .8*x^2 + .4*sin(3*x) + .22*sin(21*x)
  solve.shape <- function(y, tau, shape) {
    b <- npcdistbw(bws = c(.14,.28), xdat = data.frame(x), ydat = data.frame(y),
                   regtype = "lc", bandwidth.compute = FALSE)
    npshape(npqreg(bws = b, tau = tau, tol = 1e-12, small = 1e-12), shape)
  }
  a <- solve.shape(y, .55, "concave")
  b <- solve.shape(-y, .45, "convex")
  expect_equal(weights(a), weights(b), tolerance = 1e-7)
  expect_equal(as.double(fitted(a)), -as.double(fitted(b)), tolerance = 1e-8)
  expect_gt(length(a$nodes), length(x))
  expect_gte(a$certificate$min.slack, -a$certificate$tolerance)
})
