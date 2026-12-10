test_that("nested IV starts compose the initial instrument smoother", {
  w <- seq(-1, 1, length.out = 27L)
  z <- 0.6*w + 0.21*sin(2*seq_along(w))
  y <- 1 + z + 0.4*cos(seq_along(w))
  grid <- data.frame(z = z[c(7, 2, 12, 2)])
  bw <- list(bw.E.y.w = .55, bw.E.y.z = .45,
             bw.resid.w = matrix(c(.35, .65), 2L),
             bw.resid.fitted.w.z = matrix(c(.6, .4), 2L), norm.index = 2L)
  fit <- function(y, weights) npregiv(y = y, z = z, w = w, zeval = grid,
    bw = bw, regtype = "lp", degree = 2L, start.from = "EEywz",
    return.weights.phi = weights, return.weights.phi.deriv.1 = weights,
    return.weights.phi.deriv.2 = weights)
  initial <- fit(y, TRUE)
  delta <- sin(seq_along(y))
  direct <- fit(y + delta, FALSE)
  for (target in c("phi", "phi.eval", "phi.deriv.1", "phi.deriv.eval.1",
                   "phi.deriv.2", "phi.deriv.eval.2")) {
    response.map <- initial[[paste0(target, ".weights")]]
    expect_equal(as.numeric(response.map %*% delta),
                 as.numeric(direct[[target]] - initial[[target]]), tolerance = 1e-9)
  }
})

test_that("supplied IV starts accept a vector evaluation grid with weights", {
  w <- seq(-1, 1, length.out = 22L)
  z <- w + 0.2 * sin(seq_along(w))
  grid <- z[c(7, 2, 12, 2)]
  b <- list(bw.E.y.w = .55, bw.E.y.z = .45, bw.resid.w = matrix(.35),
            bw.resid.fitted.w.z = matrix(.6), norm.index = 1L)
  fit <- function(at) npregiv(y = cos(w), z = z, w = w, zeval = at, bw = b,
    regtype = "lp", degree = 2L, starting.values = sin(z), return.weights.phi = TRUE,
    return.weights.phi.deriv.1 = TRUE, return.weights.phi.deriv.2 = TRUE)
  v <- fit(grid)
  d <- fit(data.frame(z = grid))
  for (target in c("phi.eval.weights", "phi.deriv.eval.1.weights", "phi.deriv.eval.2.weights"))
    expect_equal(unname(v[[target]]), unname(d[[target]]))
})

test_that("IV polynomial retries advance in the caller on a failed Cholesky", {
  factor <- .np_iv_glp_inverse(matrix(c(1, 1, 1, 1), 2L),
                               c(0, .05, .10), diag(2))
  expect_equal(factor$ridge, .05)
  expect_equal(factor$inverse, solve(matrix(c(1.05,1,1,1.05),2L)))
})
