test_that("fixed beta check loss uses the deleted shifted fit and observed response", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  x <- seq(0.03, 0.97, length.out = 32L)
  y <- sin(5*x) + cos(13*x)/4
  h <- 0.14
  scale <- 0.1 + x/5
  tau <- 0.65
  delta <- 0.8
  shifted <- y + scale * qnorm(delta)
  deleted <- vapply(seq_along(x), function(i) {
    donors <- seq_along(x) != i
    weights <- dbeta(x[donors], 1 + x[i]/h^2, 1 + (1 - x[i])/h^2)
    fit <- lm.wfit(cbind(1, x[donors] - x[i]), shifted[donors], weights)
    unname(fit$coefficients[1L])
  }, numeric(1))
  residual <- y - deleted
  expected <- mean(residual * (tau - (residual < 0)))
  controls <- list(tau = tau, delta = delta, scale = scale, bandwidth.compute = FALSE,
                   ckertype = "beta", ckerorder = 2L, ckerbound = "fixed",
                   ckerlb = 0, ckerub = 1, regtype = "lp", degree = 1L,
                   bernstein.basis = TRUE)
  native <- list(bws = h, xdat = data.frame(x), ydat = y)
  formula <- list(bws = y ~ x, data = data.frame(x, y), bw = h)
  for (input in list(native, formula)) {
    result <- do.call(nplsqregbw, c(input, controls))
    expect_lt(abs(result[["objective"]] - expected), 1e-10)
  }
  expect_error(do.call(nplsqregbw, c(native, modifyList(controls, list(degree = 2L)))),
               "degree-one Bernstein GLP")
  expect_error(do.call(nplsqregbw, c(native, modifyList(controls, list(ckerorder = 4L)))),
               "order-two kernel")
  expect_lt(abs(do.call(nplsqregbw, c(native, controls))[["objective"]] - expected), 1e-10)
  controls$scale <- NULL
  automatic <- do.call(nplsqregbw, c(native, controls))
  expect_true(inherits(automatic[["mean.fit"]], "npregression"))
  expect_true(inherits(automatic[["scale.fit"]], "npregression"))
  expect_identical(automatic[["scale.type"]], "pilot-ll")
  supplied <- do.call(nplsqregbw, c(native, controls, list(scale = automatic[["scale"]])))
  expect_identical(automatic[["objective"]], supplied[["objective"]])
  expect_identical(automatic[["qdat"]], supplied[["qdat"]])
})
