test_that("a supplied pilot control survives serialization and is distinguished from omission", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(85)
  x <- runif(200)
  y <- x + exp(-200 * (x - .5)^2) + rnorm(200, sd = .2)
  fit <- npreg(y ~ x, regtype = "lp", degree = 2, bernstein.basis = TRUE)
  control <- np_bias_control()
  getplot <- function(...) suppressWarnings(plot(fit, output = "data", gradients = TRUE,
    neval = 11L, B = 199L, center = "bias-corrected", errors = "bootstrap",
    band = "simultaneous", ...))
  auto <- getplot()
  explicit <- unserialize(serialize(getplot(bias.control = control), NULL))
  expect_identical(explicit$request$bias_control, control)
  expect_true(all(summary(explicit)$bands$bias_control_argument == "explicit"))
  expect_true(all(grepl("bias.control", summary(auto)$bands$omit_to_repeat, fixed = TRUE)))
  expect_false(any(grepl("bias.control", summary(explicit)$bands$omit_to_repeat, fixed = TRUE)))
})

test_that("categorical quantile labels identify the actual estimand", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(808)
  x <- runif(150)
  f <- factor(sample(c("a", "b"), 150, TRUE))
  y <- x + (f == "b") + rnorm(150)
  for (degree in 0:1) {
    fit <- npqreg(y ~ x + f, tau = .5, regtype = "lp", degree = degree,
                  bernstein.basis = TRUE)
    p <- plot(fit, gradients = TRUE, errors = "asymptotic", output = "data", neval = 9L)
    label <- if (degree) "Quantile difference" else "Density-scaled CDF contrast"
    expect_true(any(grepl(label, p$targets$label, fixed = TRUE)))
    # The reference category has a collapsed interval. Replay must still
    # draw the nonzero bars without asking graphics for zero-length arrows.
    grDevices::pdf(NULL)
    tryCatch(expect_warning(plot(p), NA), finally = grDevices::dev.off())
    text <- capture.output(print(summary(p)))
    expect_true(any(grepl(if (degree) "upper quantile minus" else "lower minus upper CDF", text)))
  }
})
