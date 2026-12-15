test_that("a fitted CDF selects the same automatic quantile interval as its bandwidth", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  d <- data.frame(x = seq(-1, 1, length.out = 84L))
  d$y <- sin(d$x) + cos(seq_len(nrow(d)))
  bw <- npcdistbw(y ~ x, data = d, bws = c(.45, .6), bwscaling = FALSE,
                  bandwidth.compute = FALSE)
  fit <- npcdist(bws = bw)
  target <- npqreg(bws = bw, tau = .5)
  run <- function(object, ...) plot(object, center = "bias-corrected", band = "simultaneous",
    neval = 5L, random.seed = 833L, output = "data", ...)
  for (method in c("asymptotic", "bootstrap")) {
    draw <- function(object, ...) if (method == "bootstrap")
      run(object, ..., errors = method, B = 199L)
    else
      run(object, ..., errors = method, gaussian.draws = 199L)
    a <- draw(fit, quantreg = TRUE, tau = .5)
    expect_identical(a$panels[[1L]]$intervals, draw(target)$panels[[1L]]$intervals)
    expect_identical(a$panels[[1L]]$intervals,
                     draw(bw, quantreg = TRUE, tau = .5)$panels[[1L]]$intervals)
    expect_true(all(summary(a)$bands$interval == "score-envelope"))
  }
  plain <- function(object) plot(object, quantreg = TRUE, tau = .5, errors = "bootstrap",
    center = "bias-corrected", neval = 3L, output = "data", B = 199L, random.seed = 515L)
  expect_identical(plain(fit)$panels, plain(bw)$panels)
})
