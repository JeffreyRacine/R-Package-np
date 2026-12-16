test_that("a supplied direction propagates fitted polynomial correction", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  k <- seq_len(64L)
  x <- seq(-1, 1, length.out = length(k))
  z <- sin(k)/4
  t <- x - .5*z
  dat <- data.frame(x, z, y = t^2 + .2*sin(6*t) + .13*cos(3*k))
  bw <- npindexbw(y ~ x + z, data = dat, bws = c(1, -.5, .4),
                  method = "ichimura", regtype = "ll", bandwidth.compute = FALSE)
  fit <- npindex(bw)
  set.seed(435)
  before <- .Random.seed
  for (grad in c(FALSE, TRUE)) {
    obj <- plot(fit, errors = "bootstrap", center = "bias-corrected",
                gradients = grad, neval = 9, B = 199L, output = "data")
    expect_identical(.Random.seed, before)
    expect_identical(obj$inference[[1]]$construction, "index-polynomial-wild")
    panel <- obj$panels[[1]]
    g <- panel$grid[[1]]
    expect_equal(g, seq(min(t), max(t), length.out = 9L), tolerance = 1e-12)
    d <- as.integer(grad)
    # Refit the pilot independently at each site and add the estimated
    # difference between its target and its main-bandwidth local line.
    corrected <- vapply(g, function(s) {
      u <- t - s
      a <- cbind(1, u)
      p <- outer(u, 0:(2 + d), "^")
      h <- .4 * length(t)^(.2 - 1/(7 + 2*d))
      pilot <- stats::lm.wfit(p, dat$y, exp(-.5*(u/h)^2))
      delta <- stats::lm.wfit(a, pilot$residuals, exp(-.5*(u/.4)^2))
      unname((pilot$coefficients + c(delta$coefficients, rep(0, 1+d)))[1 + d])
    }, numeric(1))
    target <- if (grad) c(corrected, -.5*corrected) else corrected
    expect_equal(as.numeric(panel$values$bias_corrected), unname(target), tolerance = 1e-10)
    expect_true(all(is.finite(panel$values$std_error)))
    expect_true(all(panel$intervals$lower <= panel$intervals$upper))
  }

  # An exact tie can make adjacent differences depend on sorting by y.
  # A zero coefficient leaves the tie intact despite a distinct second input.
  dat$x[2L] <- dat$x[1L]
  bw.tied <- npindexbw(y ~ x + z, data = dat, bws = c(1, 0, .4),
                       method = "ichimura", regtype = "ll", bandwidth.compute = FALSE)
  tied <- npindex(bw.tied)
  for (grad in c(FALSE, TRUE)) {
    alerts <- new.env(parent = emptyenv())
    alerts$messages <- character()
    before <- .Random.seed
    value <- withCallingHandlers(
      plot(tied, errors = "bootstrap", center = "bias-corrected",
           gradients = grad, neval = 9, B = 199L, output = "data"),
      warning = function(w) {
        alerts$messages <- c(alerts$messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    expect_identical(.Random.seed, before)
    expect_identical(value$inference[[1]]$construction, "index-polynomial-wild")
    expect_match(value$inference[[1]]$studentization, "within-tie")
    expect_true(all(is.finite(value$panels[[1]]$values$std_error)))
    expect_length(alerts$messages, 0L)
  }
})

test_that("repeated-index variance averages all within-tie orders", {
  x <- c(-3, -2, -2, -1, 0, 1, 1, 2, 3)
  y <- sin(seq_along(x)) + x/3
  L <- rbind(exp(-x^2/4), x - 1)
  direct <- getFromNamespace(".np_index_wild_difference", "npRmpi")
  averaged <- getFromNamespace(".np_index_tied_difference", "npRmpi")
  permutations <- list(y, y[c(1, 3, 2, 4:9)], y[c(1:5, 7, 6, 8, 9)],
                       y[c(1, 3, 2, 4, 5, 7, 6, 8, 9)])
  expected <- Reduce("+", lapply(permutations, function(v) direct(x, v, L))) / 4
  got <- averaged(x, y, L)
  expect_equal(got, expected[c("df", "variance"), , drop = FALSE], tolerance = 1e-11)
  expect_equal(averaged(rev(x), rev(y), L[, 9:1]), got, tolerance = 1e-11)
  L[1, 2] <- L[1, 2] + .01
  expect_null(averaged(x, y, L))
})
