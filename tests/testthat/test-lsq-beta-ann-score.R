test_that("degree-one beta adaptive check loss uses donor radii from each deleted sample", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = TRUE)
  on.exit(options(old), add = TRUE)
  x <- c(-1.92, -1.92, seq(-1.8, 2.9, length.out = 31L))
  y <- sin(2*x) + cos(5*x)/4
  tau <- 0.35
  delta <- 0.8
  u <- (x + 2)/5
  scale <- 0.2 + u/3
  shifted <- y + qnorm(delta)*scale
  rows <- seq_along(x)
  score <- function(k, drop.target = TRUE) {
    predictions <- vapply(rows, function(i) {
      donors <- rows[-i]
      in.fold <- if (drop.target) donors else rows
      lookup <- min(k, length(in.fold) - 1L)
      radii <- vapply(donors, function(j) {
        distances <- abs(x[in.fold[in.fold != j]] - x[j])
        sort(distances, partial = lookup)[lookup] * (k/lookup)
      }, numeric(1))
      rho <- (radii/5)^2
      weights <- dbeta(u[donors], 1 + u[i]/rho, 1 + (1 - u[i])/rho)
      unname(lm.wfit(cbind(1, x[donors] - x[i]), shifted[donors], weights)$coefficients[1L])
    }, numeric(1))
    residual <- y - predictions
    mean(residual * (tau - (residual < 0)))
  }
  cfg <- list(tau = tau, delta = delta, scale = scale, bandwidth.compute = FALSE,
              bwtype = "adaptive_nn", ckertype = "beta", ckerbound = "fixed",
              ckerlb = -2, ckerub = 3, regtype = "lp", degree = 1L, bernstein.basis = TRUE)
  for (k in c(8L, length(x) - 1L)) {
    expected <- score(k)
    expect_gt(abs(expected - score(k, FALSE)), 1e-7)
    for (input in list(list(bws = k, xdat = data.frame(x), ydat = y),
                       list(bws = y ~ x, data = data.frame(x,y), bw = k))) {
      bw <- do.call(nplsqregbw, c(input, cfg))
      expect_lt(abs(bw[["objective"]] - expected), 1e-10)
      expect_equal(as.numeric(bw[["bw"]]), as.numeric(k))
    }
  }
  expect_error(do.call(nplsqregbw, c(list(bws = 8.5, xdat = data.frame(x), ydat = y), cfg)),
               "integer nearest-neighbour count")
})
