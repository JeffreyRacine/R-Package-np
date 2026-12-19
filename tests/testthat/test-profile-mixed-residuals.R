test_that("mixed Gaussian training keeps every response in its own variance calculation", {
  old <- options(np.messages = FALSE, np.tree = FALSE, np.categorical.compress = TRUE,
                 np.profile.compress = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(580L)
  x <- data.frame(x = (i %% 29)/14 - 1, u = factor(i %% 3), o = ordered(i %% 5 > 1))
  y <- cos(i*.4) + i %% 7
  y[1] <- 1e6
  for (ix in list(i, rev(i))) {
    a <- x[ix, , drop = FALSE]
    b <- npregbw(xdat = a, ydat = y[ix], bws = c(.7, .13, .17),
                 bandwidth.compute = FALSE, regtype = "lp",
                 degree = 2L, degree.select = "manual", bernstein.basis = TRUE)
    run <- function(enabled) {
      options(np.profile.compress = enabled)
      npreg(bws = b, txdat = a, tydat = y[ix], gradients = TRUE, se = TRUE, residuals = TRUE)
    }
    full <- run(FALSE)
    reduced <- run(TRUE)
    expect_equal(reduced[["profile.counts"]][[1L]][["distinct"]], nrow(unique(x)))
    for (k in c("mean", "merr", "grad", "gerr", "resid")) {
      expect_identical(is.finite(full[[k]]), is.finite(reduced[[k]]))
      expect_lt(max(abs(reduced[[k]] - full[[k]])/(1+abs(full[[k]])), na.rm = TRUE), 1e-8)
    }
  }
})
