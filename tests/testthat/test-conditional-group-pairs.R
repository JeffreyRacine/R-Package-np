test_that("corrected CDF bands share group scores and protect data-derived thresholds", {
  o <- ordered(rep(c("L", "M", "H"), c(3, 9, 24)), levels = c("H", "L", "M"))
  y <- (seq_along(o) %% 7) / 5 + as.integer(o)
  d <- data.frame(o, y)
  b <- npcdistbw(y ~ o, data = d, bws = c(.4, .25), regtype = "lc",
                 bandwidth.compute = FALSE, bwscaling = FALSE)
  f <- npcdist(b)
  get.plot <- function(...) plot(f, errors = "bootstrap", output = "data",
    center = "bias-corrected", B = 199L, neval = 7L, random.seed = 27L, ...)
  old <- .np_rng_scope_capture()
  z <- get.plot()
  after <- .np_rng_scope_capture()
  if (isTRUE(old$absent)) expect_true(after$absent) else expect_identical(old, after)
  expect_false(".np.group.cdf" %in% z$request$supplied)
  info <- z$inference[[1L]]
  expect_identical(info$construction, "group-cdf-pairs")
  expect_match(info$conditioning, "target uses the displayed threshold")
  expect_match(info$conditioning, "score SD holds that threshold fixed")
  expect_true(any(grepl("displayed threshold", capture.output(print(summary(z))),
                        fixed = TRUE)))
  expect_identical(info$std_error_reference, "bias-corrected")
  expect_identical(info$components$pointwise$calibration, "DKW-protected pairs")
  expect_match(info$components$pointwise$endpoint_construction, "uniform empirical")
  p <- z$panels[[1L]]
  q <- p$grid
  group <- as.character(q[[1L]])
  Fhat <- function(g, t) mean(y[o == g] <= t)
  mu <- unname(mapply(Fhat, group, q[[2L]]))
  expect_equal(p$values$bias_corrected, mu)
  expect_true(all(p$intervals$lower <= mu & mu <= p$intervals$upper))
  a <- get.plot(gradients = TRUE, perspective = FALSE, band = "all")
  p <- a$panels[[1L]]
  w <- .np_with_seed(27L, stats::rmultinom(199L, length(o), rep(1/length(o), length(o))))
  score <- function(g, t) {
    i <- which(as.integer(o) == g)
    hit <- y[i] <= t
    m <- length(i)
    as.numeric(crossprod(hit - mean(hit), w[i, , drop = FALSE])) / m
  }
  hi <- pmax(2L, match(as.character(p$grid[[1L]]), levels(o)))
  for (i in seq_along(hi)) {
    u <- hi[i]
    t <- p$grid[[2L]][i]
    theta <- Fhat(levels(o)[u], t) - Fhat(levels(o)[u - 1L], t)
    expect_equal(p$values$bias_corrected[i], theta)
    expect_equal(p$values$std_error[i], stats::sd(score(u, t) - score(u - 1L, t)),
                 tolerance = 1e-10)
    bounds <- function(g) {
      f0 <- Fhat(levels(o)[g], t)
      r <- sqrt(log(2 / (1 - .95^(1/3))) / (2 * sum(as.integer(o) == g)))
      c(max(0, f0 - r), min(1, f0 + r))
    }
    protected <- bounds(u) - rev(bounds(u - 1L))
    b <- p$intervals[p$intervals$band == "simultaneous", ]
    expect_true(b$lower[i] <= protected[1L] + 1e-12)
    expect_true(b$upper[i] >= protected[2L] - 1e-12)
  }
  expect_error(get.plot(interval = "percentile"), "correction")
  expect_error(get.plot(.np.group.cdf = TRUE), "unused plot argument")
})
