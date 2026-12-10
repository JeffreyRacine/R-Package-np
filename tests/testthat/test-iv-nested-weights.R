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
