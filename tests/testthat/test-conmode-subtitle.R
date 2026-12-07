test_that("first class render forwards explicit subtitles to the panel", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(743L)
  d <- data.frame(z = runif(120))
  d$y <- factor(rbinom(nrow(d), 1, plogis(3*d$z-1)))
  fit <- npconmode(y ~ z, data=d, probabilities=TRUE)
  seen <- list()
  local_mocked_bindings(.np_plot_conmode_panel = function(..., plot.user.args) {
    seen <<- c(seen, list(plot.user.args[["sub"]]))
  })
  for (label in list("Class subtitle", "", expression(omega+123))) {
    seen <- list()
    plot(fit, perspective=FALSE, sub=label)
    expect_true(length(seen)>0L)
    expect_true(all(vapply(seen, identical, logical(1), y=label)))
  }
})
