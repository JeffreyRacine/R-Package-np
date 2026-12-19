test_that("ordinary CVLS and regression use occupied sites across former ratio gates", {
  old <- options(np.tree=FALSE, np.messages=FALSE, np.profile.compress=TRUE,
                 np.macMseries.accelerate=FALSE)
  on.exit(options(old), add=TRUE)
  i <- seq_len(192L)
  x <- data.frame(a=(i %% 129L)/129)
  y <- sin(5*x$a) + cos(i*.41)/4
  b <- npregbw(xdat=x, ydat=y, nmulti=1L)
  use <- b[["profile.counts", exact=TRUE]][[1L]]
  expect_true(isTRUE(use$used) && use$evaluations > 0)
  expect_equal(c(use$rows, use$distinct), c(192L, 129L))
  weights <- exp(-0.5 * (outer(x$a,x$a,"-")/b$bw[1L])^2)
  diag(weights) <- 0
  expect_equal(b$fval, mean((y-drop(weights %*% y)/rowSums(weights))^2),
               tolerance=1e-10)

  b <- npregbw(xdat=x, ydat=y, bws=.31, bandwidth.compute=FALSE)
  reduced <- npreg(bws=b, txdat=x, tydat=y, se=TRUE)
  expect_true(isTRUE(reduced[["profile.counts", exact=TRUE]][[1L]]$used))
  options(np.profile.compress=FALSE)
  direct <- npreg(bws=b, txdat=x, tydat=y, se=TRUE)
  expect_equal(fitted(reduced), fitted(direct), tolerance=1e-10)
  expect_equal(se(reduced), se(direct), tolerance=1e-10)
})
