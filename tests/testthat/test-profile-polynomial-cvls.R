test_that("fixed polynomial CVLS retains individual deletions in mixed repeated designs", {
  old <- options(np.tree = FALSE, np.messages = FALSE, np.profile.compress = TRUE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(232L)
  x <- data.frame(x = c(i[-232L] %% 7, 7) / 6, f = factor(i %% 3))
  y <- cos(.4 * i) + i %% 7
  h <- c(.29, .2)
  # Explicit individual leave-one-out fits in a different polynomial basis.
  w <- exp(-.5 * (outer(x$x, x$x, "-") / h[1L])^2)
  same <- outer(as.integer(x$f), as.integer(x$f), "==")
  w <- w * ifelse(same, 1 - h[2L], h[2L] / 2)
  diag(w) <- 0
  for (d in c(1L, 2L, 4L)) {
    b <- if (d == 1L)
      npregbw(xdat = x, ydat = y, bws = h, regtype = "ll",
              bandwidth.compute = FALSE) else
      npregbw(xdat = x, ydat = y, bws = h, regtype = "lp", degree = d,
              degree.select = "manual", bernstein.basis = TRUE,
              bandwidth.compute = FALSE)
    design <- outer(x$x, 0:d, "^")
    fit <- vapply(i, function(k) {
      beta <- stats::lm.wfit(design, y, w[k, ])$coefficients
      sum(design[k, ] * beta)
    }, numeric(1L))
    value <- .npregbw_eval_only(x, y, b, invalid.penalty = "dbmax")$objective
    expect_equal(value, mean((y - fit)^2), tolerance = 1e-9)
  }
  b <- npregbw(xdat = x, ydat = y, bws = h, regtype = "lp", degree = 2L,
               degree.select = "manual", bernstein.basis = TRUE, nmulti = 1L)
  rec <- b[["profile.counts", exact = TRUE]][[1L]]
  expect_equal(c(rec$rows, rec$distinct), c(length(i), nrow(unique(x))))
  expect_true(isTRUE(rec$used) && rec$evaluations > 0)
})
