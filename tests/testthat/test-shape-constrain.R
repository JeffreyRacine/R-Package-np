test_that("a binding scalar restriction adjusts the original fitted smoother", {
  x <- c(-1, -.58, -.26, -.04, .31, .63, .97)
  y <- c(1.7, 2.3, 3.4, 2.8, 1.9, .97, 1.2)
  b <- npregbw(xdat = data.frame(x), ydat = y, bws = .4, regtype = "ll",
               bandwidth.compute = FALSE)
  fit <- npreg(b)
  sc <- shape.constrain(fit, "isotonic", at = "grid", grid = c(-.5, .5))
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
  expect_identical(weights(refine_shape(sc, .5)), weights(sc))
})

test_that("Gaussian refinement changes the fitted mixture only on request", {
  b <- npudensbw(dat = data.frame(z = c(-1, 1)), bws = .5, bandwidth.compute = FALSE)
  fit <- shape.constrain(npudens(b), "antitonic", at = "sample")
  expect_identical(unname(weights(fit)), c(1, 1))
  expect_warning(p <- plot(fit, output = "data", neval = 3), "refine_shape")
  expect_lt(p$panels[[1L]]$values$estimate[2L], p$panels[[1L]]$values$estimate[3L])
  s <- refine_shape(fit, 0)
  w2 <- 2 * (exp(-2) - exp(-8)) / (1 - exp(-8))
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
  constrained <- function(...) shape.constrain(fit, at = "grid", grid = grid,
    lower = c(-Inf, target, -Inf), upper = c(Inf, target, Inf), ...)
  sc <- constrained(distance = "fits")
  sw <- constrained()
  expect_identical(weights(sw), weights(constrained(distance = "weights")))
  newer <- refine_shape(sc, grid = .7)
  expect_identical(weights(newer), weights(sc))
  expect_identical(newer$shape$reference.nodes, grid)
  expect_error(constrained(distance = "unknown"), "arg")

  # Solve the equality-constrained quadratic by its Lagrange multipliers.
  kkt <- function(rows, rhs) {
    D <- crossprod(B) + diag(sqrt(.Machine$double.eps), length(x))
    inv <- solve(D, t(rows))
    1 + drop(inv %*% solve(rows %*% inv, rhs))
  }
  E <- rbind(1 + numeric(length(x)), B[2L, ])
  expect_equal(unname(weights(sc)), kkt(E, c(0, .05)), tolerance = 1e-7)
  loss <- function(w) sum((B %*% (w - 1))^2) / 2 +
    sqrt(.Machine$double.eps) * sum((w - 1)^2) / 2
  expect_lt(loss(weights(sc)), loss(weights(sw)))
  expect_equal(sc$shape$objective, loss(weights(sc)), tolerance = 1e-10)
  a <- level(.8)
  bound <- drop(a %*% weights(sc)) + .02
  r <- refine_shape(newer, .8, lower = bound, upper = bound)
  expect_equal(unname(weights(r)), kkt(rbind(E, a), c(0, .05, bound - sum(a))),
               tolerance = 2e-7)
  expect_identical(r$shape$reference.nodes, grid)
})
