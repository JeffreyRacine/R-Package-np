test_that("fixed Gaussian LP training reuses evaluations while retaining each residual", {
  old <- options(np.messages = FALSE, np.profile.compress = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(232)
  x <- data.frame(z = (i %% 29)/14 - 1)
  y <- cos(i*.4) + i %% 7
  for (d in c(1L, 2L, 6L, 8L)) {
    b <- npregbw(xdat = x, ydat = y, bws = .7, bandwidth.compute = FALSE,
                 regtype = "lp", degree = d, degree.select = "manual",
                 bernstein.basis = TRUE)
    fit <- function(on) {
      options(np.profile.compress = on)
      npreg(bws = b, txdat = x, tydat = y, gradients = TRUE,
            se = TRUE, residuals = TRUE)
    }
    original <- fit(FALSE)
    shared <- fit(TRUE)
    expect_true(shared$trainiseval)
    expect_true(shared[["profile.counts"]][[1L]][["used"]])
    expect_identical(shared[["profile.counts"]][[1L]][["distinct"]], 29L)
    fields <- c("mean", "merr", "grad", "gerr", "resid",
                "R2", "MSE", "MAE", "MAPE", "CORR", "SIGN")
    expect_equal(shared[fields], original[fields], tolerance = 1e-10)
    external <- function(on) {
      options(np.profile.compress = on)
      at <- data.frame(z = c(-.777, .15, .15, .417, -.777))
      npreg(bws = b, txdat = x, tydat = y, exdat = at, gradients = TRUE, se = TRUE)
    }
    dense <- external(FALSE)
    fast <- external(TRUE)
    expect_equal(fast[fields[1:4]], dense[fields[1:4]], tolerance = 1e-10)
  }
})
