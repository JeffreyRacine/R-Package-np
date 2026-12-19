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

test_that("off-diagonal uncertainty keeps individual responses at tied targets", {
  old <- options(np.messages = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(232)
  x <- data.frame(z = (i %% 29)/14 - 1)
  y <- cos(i * .4) + i %% 7
  y[1] <- 1e8
  for (degree in c(1L, 2L, 9L)) {
    for (index in list(i, rev(i))) {
      d <- x[index, , drop = FALSE]
      v <- y[index]
      bw <- npregbw(xdat = d, ydat = v, bws = .7, bandwidth.compute = FALSE,
                    regtype = "lp", degree = degree, degree.select = "manual",
                    bernstein.basis = TRUE)
      fit <- function(use) {
        options(np.profile.compress = use)
        npreg(bws = bw, txdat = d, tydat = v, gradients = TRUE,
              se = TRUE, residuals = TRUE)
      }
      ref <- fit(FALSE)
      got <- fit(TRUE)
      expect_identical(got[c("mean", "grad", "resid")], ref[c("mean", "grad", "resid")])
      for (field in c("merr", "gerr")) {
        a <- got[[field]]
        b <- ref[[field]]
        expect_true(length(a) == length(i) && all(is.finite(a)))
        expect_identical(attributes(a), attributes(b))
        expect_lt(max(abs(a-b)/(1+abs(b))), 1e-8)
      }
    }
  }
})

test_that("external NN reuse keeps training donors and reports physical uncertainty rows", {
  old <- options(np.messages = FALSE, np.tree = FALSE, np.profile.compress = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(192L)
  x <- data.frame(u = sin(i * .317) + i / 195)
  query <- transform(x, u = u + .001)
  bw <- npudensbw(dat = x, bws = 19, bwtype = "adaptive_nn",
                  ckertype = "uniform", bandwidth.compute = FALSE)
  at <- function(q, on) {
    options(np.profile.compress = on)
    warnings <- character()
    f <- withCallingHandlers(npudens(bws = bw, tdat = x, edat = q, se = TRUE),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(values = fitted(f), errors = f$derr, warnings = warnings,
         counts = f[["profile.counts"]])
  }
  missing <- is.na(at(query, FALSE)$errors)
  expect_true(any(missing) && !all(missing))
  ids <- c(rep(which(missing)[1L], 91L), rep(which(!missing)[1L], 37L))
  q <- query[ids, , drop = FALSE]
  baseline <- at(q, FALSE)
  shared <- at(q, TRUE)
  expect_equal(shared$values, baseline$values, tolerance = 1e-10)
  expect_equal(shared$errors, baseline$errors, tolerance = 1e-10)
  expect_identical(shared$warnings, baseline$warnings)
  expect_length(shared$warnings, 1L)
  expect_match(shared$warnings, "91 evaluation", fixed = TRUE)
  expect_equal(sum(is.na(shared$errors)), 91L)
  expect_true(shared$counts[[1L]]$used)
  expect_identical(shared$counts[[1L]]$distinct, 2L)
  expect_false(.np_profile_query_type("generalized_nn", TRUE))
  expect_false(.np_profile_query_type("adaptive_nn", TRUE))
  expect_true(.np_profile_query_type("generalized_nn", FALSE))
})
