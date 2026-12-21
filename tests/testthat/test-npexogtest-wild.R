test_that("Paired HLR and Lapenta-Lavergne retain observation-level contributions", {
  if (!isTRUE(.npRmpi_session_fact("npRmpi.profile.active", FALSE)) &&
      !.npRmpi_has_active_slave_pool()) {
    skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
    on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  }
  old <- options(np.messages = FALSE, np.profile.compress = FALSE)
  on.exit(options(old), add = TRUE)
  i <- 0:119
  j <- i %% 60
  z <- ((17*j) %% 61)/61
  x <- ((13*j) %% 67)/67
  w <- ((19*i) %% 127)/127
  y <- cos(i*.7) + z + .35*sin(2*pi*w)
  a <- data.frame(y, z, w, x, g = ordered(i %% 2))
  ll <- "lapenta-lavergne"
  hlr <- "hsiao-li-racine"
  set.seed(449L)
  seed <- .Random.seed
  expect_identical(formals(npexogtest)$B, 399L)
  fit <- npexogtest(y ~ z | w | x, data = a)
  explicit <- npexogtest(y, z, w, x = x, method = hlr, B = 399L,
                         control = list(scale = "range"), calibration = "refined")
  expect_equal(fit$statistic, explicit$statistic)
  expect_identical(fit$p.value, explicit$p.value)
  expect_identical(fit$calibration$scale, "range")
  expect_identical(sum(fit$calibration$multipliers.by.rank), 399L)
  expect_equal(sum(fit$rows.by.rank), length(y))
  expect_equal(npexogtest(y, 7*z + 3, 11*w, x = .2*x)$statistic,
               fit$statistic, tolerance = 1e-8)
  # Changing response units must not change the joint calibration.
  tiny <- npexogtest(y*1e-14, z, w, x = x)
  expect_equal(tiny$statistic, fit$statistic, tolerance = 1e-9)
  expect_identical(tiny$p.value, fit$p.value)
  # Equal D profiles have different instruments and outcomes.
  for (compress in c(FALSE, TRUE)) {
    options(np.profile.compress = compress)
    h <- npexogtest(y ~ z | w | x + g, data = a, B = 73L,
                    control = list(scale = "as-is"))
    expect_equal(h$p.value, 5/74)
    expect_equal(sum(h$rows.by.rank), length(y))
    expect_equal(length(h$support$blocks), 2L)
    # Independent dense reference, including the projected diagonal
    # for HLR and transpose of the normalized smoother for LR.
    stats <- c(bc = 1.155602, lr = 1.150448, icm = 1.150290)
    for (s in names(stats)) {
      f <- npexogtest(y, z, w, x = x, method = ll, statistic = s,
                      B = 73L)
      expect_identical(f$calibration$rule, "refined")
      expect_equal(as.numeric(f$statistic), stats[[s]], tolerance = 1e-6)
      expect_equal(f$p.value, if (s == "icm") 2/74 else 1/74)
      expect_equal(sum(f$rows.by.rank), length(y))
      expect_equal(sum(f$calibration$grid.by.rank), 31)
    }
    expect_identical(.Random.seed, seed)
  }
  expect_error(npexogtest(y, z, w, method = "hsiao"), "in full")
  expect_error(npexogtest(y, z, w, calibration = "original"), "requires refined")
  expect_error(npexogtest(y, z, w, B = 1), "integer")
  expect_error(npexogtest(y, z, w, statistic = "cvm"), "statistic")
  expect_error(npexogtest(y, z, w, control = list(scale = "rang")), "in full")
  expect_error(npexogtest(y, z, w, x = z), "rank deficient")
  expect_error(npexogtest(y, z, w, x = w), "residual instrument")
  expect_error(npexogtest(y, z, w, method = ll), "choose statistic")
  expect_error(npexogtest(y, z, w, x = x, method = ll, statistic = "bc",
                          calibration = "original"), "refined")
  expect_error(npexogtest(y, z, w, method = ll, calibration = "refined",
                          statistic = "bc"), "one numeric control")
  expect_error(npexogtest(y, z, w, method = "blundell-horowitz",
                          calibration = "original", control = list(draws = 100L)), "incompatible")
  # The finest candidate has insufficient residual degrees of freedom.
  # The error arises in a rank-owned task. Verify subsequent pool reuse.
  expect_error(npexogtest(y[1:20], 1:20, w[1:20], x = x[1:20],
                          calibration = "refined", method = ll, statistic = "lr"),
               "AICc trace")
  expect_s3_class(npexogtest(y, z, w, B = 2L), "htest")
  expect_identical(.Random.seed, seed)
})
