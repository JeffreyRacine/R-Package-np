test_that("large common kernel units preserve individual HC0 residuals", {
  old <- options(np.messages = FALSE, np.tree = FALSE,
                 np.profile.compress = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(192L)
  u <- ((7L * i) %% 23L + .5) / 23
  x <- data.frame(u = u, v = cos(4 * u))
  y <- sin(5 * u) + cos(i * .41) / 4
  for (type in c("ll", "lp")) {
    bw <- if (type == "ll")
      npregbw(xdat = x, ydat = y, regtype = "ll", bandwidth.compute = FALSE,
              bws = c(995.87121108278996, .32873559724668111)) else
      npregbw(xdat = x, ydat = y, regtype = "lp", bandwidth.compute = FALSE,
              bws = c(995.87121108278996, .32873559724668111),
              degree = c(2L, 1L), basis = "additive", bernstein.basis = FALSE)
    run <- function(enabled) {
      options(np.profile.compress = enabled)
      npreg(bws = bw, txdat = x, tydat = y, gradients = TRUE,
            se = TRUE, residuals = TRUE)
    }
    reference <- run(FALSE)
    # A uniformly scaled or refined row may require no recenter at all.
    # If the bounded extra scan is used it must be disclosed.
    notices <- character()
    grouped <- withCallingHandlers(run(TRUE), warning = function(w) {
      msg <- conditionMessage(w)
      if (startsWith(msg, "np.profile.compress=TRUE: regression HC0 used ")) {
        notices <<- c(notices, msg)
        invokeRestart("muffleWarning")
      }
    })
    expect_true(length(notices) <= 1L)
    if (length(notices)) {
      expect_match(notices, "used [1-9][0-9]* additional donor scan")
      expect_true(endsWith(notices, "Compression remained active."))
    }
    profile <- grouped[["profile.counts"]][[1L]]
    expect_true(profile[["used"]])
    expect_identical(profile[["distinct"]], 23L)
    for (key in c("mean", "merr", "grad", "gerr", "resid")) {
      a <- reference[[key]]
      b <- grouped[[key]]
      expect_true(length(a) >= length(y) && all(is.finite(a)))
      expect_identical(dim(a), dim(b))
      expect_lt(max(abs(b - a) / (1 + abs(a))), 1e-8)
    }
  }
})
