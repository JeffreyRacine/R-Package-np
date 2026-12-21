test_that("exogeneity transformations, mixed controls and exact limits agree", {
  if (!isTRUE(.npRmpi_session_fact("npRmpi.profile.active", FALSE)) &&
      !.npRmpi_has_active_slave_pool()) {
    skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
    on.exit(close_mpi_slaves(), add = TRUE)
  }
  i <- seq_len(144)
  d <- data.frame(y = 4 + sin(i), z = i %% 13, g = c(.5, 2, 5)[1 + i %% 3],
                  w = i %% 7, x = i %% 2, keep = i > 6)
  d$y[9] <- NA
  row.names(d) <- paste0("row-", i)
  ix <- which(d$keep & is.finite(d$y))
  z <- data.frame(a = d$z[ix]/2, g = ordered(d$g[ix]))
  w <- ordered(d$w[ix])
  x <- factor(d$x[ix])
  y <- log(d$y[ix])
  scope <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(scope), add = TRUE)
  set.seed(2941L)
  before <- .Random.seed
  sy <- "song-yuan"
  bh <- "blundell-horowitz"
  for (m in c(sy, bh)) {
    fit <- function(control, u = x)
      npexogtest(y, z, w, x = u, method = m, calibration = "refined", control = control)
    ctl <- list(mean.lambda = c(.2, 0))
    zero <- list(mean.lambda = 0)
    if (m == bh) {
      ctl$projection.lambda <- c(.1, .3, 0)
      zero$projection.lambda <- 0
    }
    f <- npexogtest(log(y) ~ I(z/2) + ordered(g) | ordered(w) | factor(x),
                    data = d, subset = keep, na.action = na.omit, method = m,
                    calibration = "refined", control = ctl)
    expect_identical(f$retained, row.names(d)[ix])
    expect_equal(as.integer(f$na.action), 3L)
    expect_identical(f$calibration, fit(ctl)$calibration)
    expect_identical(f$statistic, fit(ctl)$statistic)
    expect_identical(f$calibration$mean.lambda, c(.2, 0))
    expect_identical(f$p.value, fit(ctl, factor(x, levels = c("1","0")))$p.value)
    expect_identical(fit(zero), fit(list()))
    expect_equal(sum(f$rows.by.rank), length(y))
    expect_identical(before, .Random.seed)
    if (m == bh) {
      op <- fit(c(ctl,list(engine = "operator")))
      expect_equal(op$statistic, f$statistic, tolerance = 1e-9)
      expect_equal(op$calibration$spectrum$trace, f$calibration$spectrum$trace,
                   tolerance = 1e-9)
      expect_equal(f$calibration$tail$draw.width, 78)
      expect_identical(f$calibration$projection.lambda, c(.1, .3, 0))
    }
  }
  expect_error(npexogtest(y ~ z | log(z), data = d, method = sy), "distinct")
  expect_error(npexogtest(y ~ z | w | x, data = d[-5], method = sy), "columns")
  for (lambda in list(-.1, 1, .Machine$double.xmax, NA, (1:4)/5, NULL,
                      matrix(.2), c(a = .2), TRUE)) {
    expect_error(fit(list(mean.lambda = lambda)), "mean.lambda")
    expect_error(fit(list(projection.lambda = lambda)), "projection.lambda")
  }
  expect_error(npexogtest(y, z, w, x = x, method = bh, calibration = "original",
                          control = ctl), "incompatible")
  expect_error(npexogtest(y, z, w, method = sy, calibration = "refined",
                          control = list(projection.lambda = .2)), "mean.lambda")
  expect_error(npexogtest(y, z$a, w, method = sy, calibration = "refined",
                          control = list(mean.lambda = .2)), "categorical axis")
  # Smooth X in the density only. Integrate the X test function with
  # separate indicators for each level, so opposing moments cannot cancel.
  a <- ordered(i %% 3L)
  b <- factor(i %% 5L)
  g <- factor(i %% 2L)
  u <- sin(i) + (i %% 5L) * (-1)^i
  n <- length(i)
  h <- npexogtest(u, a, b, x = g, method = bh, calibration = "refined",
                  control = list(projection.lambda = c(0, 0, .2)))
  e <- u - ave(u, a, g)
  K <- outer(b, b, "==") * ifelse(outer(g, g, "=="), 1, .2) / (1.2 * n)
  diag(K) <- 0
  P <- K %*% model.matrix(~ a - 1)
  expected <- sum(crossprod(P * e, model.matrix(~ g - 1))^2) / n
  expect_equal(unname(h$statistic), expected, tolerance = 1e-10)
  expect_identical(before, .Random.seed)
})

test_that("ordered projection retains gaps and integrates over declared levels", {
  v <- ordered(c(.5, 2, 5, .5))
  mass <- .np_exog_mass(v, .3)
  levels <- c(.5, 2, 5)
  K <- .3^abs(outer(levels, levels, "-"))
  K <- sweep(K, 2L, colSums(K), "/")
  for (j in 1:3)
    expect_equal(.np_exog_mass_pair(mass, 1:3, rep(j, 3)), crossprod(K)[,j])
  expect_equal(.np_exog_similarity(v, .3)[1,2], .3^1.5)
  expect_error(.np_exog_mass(ordered(c(2,1), levels = c(2,1)), .3),
               "increasing")
  expect_error(.np_exog_similarity(ordered(c(2,1), levels = c(2,1)), .3),
               "increasing")
  # An extra negligible eigenvalue leaves the dominant draws in place.
  a <- .np_bh_tail(3, c(2,1), 201L, 52L, 4L)
  b <- .np_bh_tail(3, c(2,1,1e-15), 201L, 52L, 4L)
  expect_identical(a$exceed, b$exceed)
})
