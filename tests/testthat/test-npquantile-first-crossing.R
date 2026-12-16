test_that("bounded quantiles validate training rows independently of the grid", {
  skip_on_cran()
  owns.pool <- !.mpi_pool_active()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  if (owns.pool) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  x <- (seq_len(200) - .5)/200
  bw <- npudistbw(dat = data.frame(x), bws = .08, bandwidth.compute = FALSE,
                   ckerbound = "fixed", ckerlb = 0, ckerub = 1)
  p <- c(.25, .75)
  q <- npquantile(x, p, num.eval = 201, bws = bw)
  expect_true(all(is.finite(q) & q >= 0 & q <= 1))
  expect_error(npquantile(c(-.01, x[-1]), p, num.eval = 201, bws = bw),
               "training data.*lower kernel bound")
  expect_error(npquantile(c(x[-200], 1.01), num.eval = 201, bws = bw),
               "training data.*upper kernel bound")
})

test_that("unconditional inverse returns the first crossing for stepped and decreasing estimates", {
  x <- seq(0, 1, length.out = 12L)
  tau <- c(1, .4, 0, .2, .4, .75)
  rows <- function(x) rep_len(c(.15, .4, .4, .2, .75, .5), length(x))
  b <- structure(list(xnames = "x"), class = "dbandwidth")
  expect_error(.npRmpi_with_local_regression(npquantile(x, tau, bws = b, ckertype = stop("forced"))),
               "unused argument.*ckertype")
  local_mocked_bindings(npudist = function(tdat, edat, bws)
    list(fitted.values = rows(edat)), .package = "npRmpi")
  grid <- sort(c(seq(-1, 2, length.out = 100L), quantile(x, tau)))
  target <- pmin(.75, pmax(.15, tau))
  expected <- vapply(target, function(t) min(grid[rows(grid) >= t]), numeric(1L))
  names(expected) <- paste0(100 * target, "%")
  observed <- .npRmpi_with_local_regression(npquantile(x, tau, num.eval = 100L, bws = b))
  expect_identical(observed, expected)

  b$ckerlb <- 0
  b$ckerub <- 1
  grid <- sort(c(seq(0, 1, length.out = 100L), quantile(x, tau)))
  expected[] <- vapply(target, function(t) min(grid[rows(grid) >= t]), numeric(1L))
  expect_identical(.npRmpi_with_local_regression(npquantile(x, tau, num.eval = 100L, bws = b)), expected)
})
