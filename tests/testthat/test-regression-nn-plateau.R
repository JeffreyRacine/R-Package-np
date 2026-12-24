test_that("adaptive regression on a score plateau retains the deletion objective", {
  i <- seq_len(48L)
  w <- seq(-1, 1, length.out = length(i))
  z <- .7 * w + .23 * sin(i)
  y <- cos(1.4 * z) + .2 * sin(i)
  b <- npregivbw(y = y, z = z, w = w, bwtype = "adaptive_nn",
                 ckertype = "gaussian", ckerorder = 4L,
                 iterate.max = 5L, nmulti = 1L, random.seed = 42L)
  s <- b$regression.stages
  apply.stage <- function(x, bw, response) {
    .np_iv_ad_local({
      dat <- data.frame(x)
      H <- .np_iv_local_rows(dat, dat, bw, 0L, seq_along(x))
      drop(.np_iv_ad_action(H, response))
    })
  }
  r <- apply.stage(w, s$residual, y - apply.stage(z, s$pilot, y))
  bw <- npregbw(xdat = data.frame(z), ydat = r, regtype = "lp",
                degree = 1L, bwtype = "adaptive_nn",
                ckertype = "gaussian", ckerorder = 4L,
                nmulti = 1L, random.seed = 42L)
  expect_equal(as.numeric(bw$bw), as.numeric(s$reverse$bw), tolerance = 0)
  expect_lt(abs(bw$fval - s$reverse$fval), 1e-12)
  # Validate the actual selected count, without assuming every platform
  # locates the same local minimum or takes the same number of steps.
  k <- as.integer(bw$bw)
  expect_true(k >= 1L && k <= length(i) - 2L)
  pred <- vapply(i, function(j) {
    donors <- i[-j]
    h <- vapply(donors, function(a)
      sort(abs(z[a] - z[-c(a, j)]))[k], numeric(1L))
    u <- (z[donors] - z[j]) / h
    weights <- stats::dnorm(u) * (3 - u^2) / (2 * h)
    X <- cbind(1, z[donors] - z[j])
    solve(crossprod(X, weights * X), crossprod(X, weights * r[donors]))[1L]
  }, numeric(1L))
  expect_lt(abs(mean((pred - r)^2) - bw$fval), 1e-12)
})
