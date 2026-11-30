test_that("beta GNN check loss deletes one donor before selecting each radius", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = TRUE)
  on.exit(options(old), add = TRUE)
  x <- c(-1.98, -1.98, -1.98, seq(-1.9, 2.99, length.out = 35L))
  y <- sin(2*x) + cos(5*x)/4
  k <- 8L
  u <- (x + 2)/5
  scale <- 0.2 + u/3
  tau <- 0.35
  delta <- 0.8
  shifted <- y + qnorm(delta)*scale
  score <- function(count.self, requested = k) {
    predictions <- vapply(seq_along(x), function(i) {
      donors <- seq_along(x) != i
      distances <- abs(x - x[i])
      if (!count.self) distances <- distances[donors]
      lookup <- min(requested, length(distances) - 1L)
      radius <- sort(distances, partial = lookup)[lookup] * (requested/lookup)
      rho <- (radius/5)^2
      weights <- dbeta(u[donors], 1 + u[i]/rho, 1 + (1 - u[i])/rho)
      unname(lm.wfit(cbind(1, x[donors] - x[i]), shifted[donors], weights)$coefficients[1L])
    }, numeric(1))
    residual <- y - predictions
    mean(residual * (tau - (residual < 0)))
  }
  expected <- score(FALSE)
  expect_gt(abs(expected - score(TRUE)), 1e-6)
  cfg <- list(tau = tau, scale = scale, delta = delta, bwtype = "generalized_nn",
              ckertype = "beta", ckerorder = 2L, ckerbound = "fixed", ckerlb = -2,
              ckerub = 3, regtype = "lp", degree = 1L, bernstein.basis = TRUE,
              bandwidth.compute = FALSE)
  native <- list(xdat = data.frame(x), ydat = y, bws = k)
  formula <- list(bws = y ~ x, data = data.frame(x, y), bw = k)
  for (input in list(native, formula)) {
    bw <- do.call(nplsqregbw, c(input, cfg))
    expect_lt(abs(bw[["objective"]] - expected), 1e-10)
    expect_equal(unname(as.numeric(bw[["bw"]])), as.numeric(k))
  }
  # At this count the deleted sample requires the extended-NN radius.
  folded <- length(x) - 1L
  large <- do.call(nplsqregbw, c(modifyList(native, list(bws = folded)), cfg))
  expect_lt(abs(large[["objective"]] - score(FALSE, folded)), 1e-10)
  expect_error(do.call(nplsqregbw, c(modifyList(native, list(bws = k + 0.25)), cfg)),
               "integer")
  expect_error(do.call(nplsqregbw, c(native, modifyList(cfg, list(bwtype = "adaptive_nn")))),
               "beta check loss")
})
