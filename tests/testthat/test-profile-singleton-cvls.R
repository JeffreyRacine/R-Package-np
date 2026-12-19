test_that("scalar CVLS deletes a singleton using its actual donor support", {
  old <- options(np.tree=FALSE, np.messages=FALSE, np.macMseries.accelerate=FALSE)
  on.exit(options(old), add=TRUE)
  i <- seq_len(232L)
  x <- data.frame(x=c(i[-232L] %% 7, 7))
  y <- cos(.4*i) + i %% 7
  direct <- function(h) {
    w <- exp(-0.5 * (outer(x$x, x$x, "-") / h)^2)
    diag(w) <- 0
    mean((y - drop(w %*% y) / rowSums(w))^2)
  }
  eval.at <- function(h, use) {
    options(np.profile.compress=use)
    b <- npregbw(xdat=x, ydat=y, bws=h, bandwidth.compute=FALSE)
    .npregbw_eval_only(x, y, b, invalid.penalty="dbmax")$objective
  }
  for (use in c(FALSE, TRUE)) {
    expect_equal(eval.at(.2, use), direct(.2), tolerance=1e-10)
    expect_identical(eval.at(.01, use), .Machine$double.xmax)
    expect_equal(eval.at(.2, use), direct(.2), tolerance=1e-10)
  }
  options(np.profile.compress=TRUE)
  b <- npregbw(xdat=x, ydat=y, bws=.2, nmulti=1L)
  rec <- b[["profile.counts", exact=TRUE]][[1L]]
  expect_equal(c(rec$rows, rec$distinct), c(232L, 8L))
  expect_true(isTRUE(rec$used) && rec$evaluations > 0)
  expect_equal(b$fval, direct(b$bw[1L]), tolerance=1e-10)
})
