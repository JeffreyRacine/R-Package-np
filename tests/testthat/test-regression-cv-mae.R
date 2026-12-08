# Compact regression contracts shared by serial and MPI packages.
test_that("absolute delete-one risk distinguishes scores and categorical optima", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.categorical.compress = TRUE)
  on.exit(options(old), add = TRUE)
  score <- function(x, y, h, method) {
    b <- npregbw(xdat = x, ydat = y, bws = h, bandwidth.compute = FALSE,
                 bwmethod = method)
    .npregbw_eval_only(x, y, b)$objective
  }
  x <- data.frame(g = factor(rep(1:2, each = 4)))
  y <- c(0, 0, 0, 0, 1, 1, 1, 13)
  for (method in c("cv.mae", "cv.ls")) {
    observed <- vapply(c(0, .5), function(h) score(x, y, h, method), numeric(1))
    expected <- if (method == "cv.mae") c(3, 22/7) else c(24, 160/7)
    expect_equal(observed, expected, tolerance = 1e-12)
  }
  for (n in c(127L, 131L)) {
    group <- rep(1:2, length.out = n)
    z <- data.frame(g = factor(group))
    for (values in list(c(-5, 0, 0, 5), c(-4, -3, 3, 4))) {
      y <- rep(values, length.out = n)
      deleted <- (ave(y, group, FUN = sum) - y)/(ave(y, group, FUN = length) - 1)
      expect_equal(score(z, y, 0, "cv.mae"), mean(abs(y - deleted)), tolerance = 1e-12)
    }
  }
})

test_that("cv.mae preserves ordinary mixed-data deleted fits across bandwidth types", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(812)
  n <- 31L
  x <- data.frame(u = runif(n), g = factor(rep(1:3, length.out = n)))
  y <- cos(5*x$u) + as.integer(x$g)/3 + rnorm(n, sd = .3)
  for (type in c("fixed", "generalized_nn", "adaptive_nn")) {
    h <- if (type == "fixed") .24 else 10
    for (degree in 0:2) {
      deleted <- vapply(seq_len(n), function(i) {
        donor <- (seq_len(n))[-i]
        radius <- switch(type, fixed = h, generalized_nn = sort(abs(x$u[donor] - x$u[i]))[h],
          adaptive_nn = vapply(donor, function(j) sort(abs(x$u[setdiff(donor, j)] - x$u[j]))[h], numeric(1)))
        delta <- x$u[donor] - x$u[i]
        w <- dnorm(delta / radius) / radius * ifelse(x$g[donor] == x$g[i], .8, .1)
        lm.wfit(outer(delta, 0:degree, "^"), y[donor], w)$coefficients[1]
      }, numeric(1))
      for (method in c("cv.mae", "cv.ls")) {
        opts <- list(xdat = x, ydat = y, bws = c(h, .2), bandwidth.compute = FALSE,
                     regtype = c("lc", "ll", "lp")[degree + 1L], bwmethod = method, bwtype = type)
        if (degree == 2L) opts$degree <- degree
        b <- do.call(npregbw, opts)
        expected <- if (method == "cv.mae") mean(abs(y - deleted)) else mean((y - deleted)^2)
        expect_equal(.npregbw_eval_only(x, y, b)$objective, expected, tolerance = 1e-9,
                     info = paste(type, degree, method))
      }
    }
  }
})

test_that("the MAE invalid-candidate penalty uses response units", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  y <- c(-3, -1, 0, 0, 1, 2, 4, 8)
  x <- data.frame(u = seq_along(y))
  b <- npregbw(xdat = x, ydat = y, bws = 1, bandwidth.compute = FALSE,
               bwmethod = "cv.mae", ckertype = "uniform")
  b$bw[] <- 0
  null <- mean(abs(y - mean(y))) * length(y)/(length(y) - 1)
  expect_equal(.npregbw_eval_only(x, y, b)$objective, 10 * null)
  expect_identical(.npregbw_eval_only(x, y, b, invalid.penalty="dbmax")$objective,
                   .Machine$double.xmax)
})

test_that("MAE searches return the deleted objective at the selected tuning", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(74)
  x <- data.frame(u = runif(41L))
  y <- sin(4*x$u) + rnorm(nrow(x), sd = .2)
  modes <- list(list(), list(bwsolver = "mads"), list(bwsolver = "mads+powell"))
  for (method in c("coordinate", "exhaustive"))
    modes <- c(modes, list(list(regtype="lp", degree.select=method, search.engine="cell")))
  for (engine in c("nomad", "nomad+powell"))
    modes <- c(modes, list(list(regtype="lp", degree.select="coordinate", search.engine=engine)))
  for (mode in modes) {
    if (!is.null(mode$degree.select)) mode <- c(mode, list(degree.min=0L, degree.max=1L))
    b <- do.call(npregbw, c(list(xdat=x, ydat=y, bwmethod="cv.mae", nmulti=1L, itmax=12L), mode))
    expect_identical(b$method, "cv.mae")
    expect_equal(as.double(b$fval), as.double(.npregbw_eval_only(x, y, b)$objective), tolerance=1e-9)
  }
  expect_identical(npregbw(xdat=x, ydat=y, bws=.25, bandwidth.compute=FALSE)$method, "cv.ls")
})

test_that("supplied regression templates retain their declared loss", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(np.messages = FALSE)
  x <- data.frame(x = seq_len(18L)); y <- sin(x$x)
  b <- npregbw(xdat = x, ydat = y, bws = 2, bandwidth.compute = FALSE,
               bwmethod = "cv.mae")
  keep <- npregbw(bws = b, xdat = x, ydat = y, bandwidth.compute = FALSE,
                  bwmethod = "cv.mae")
  expect_identical(keep$method, b$method)
  expect_error(npregbw(bws = b, xdat = x, ydat = y, bandwidth.compute = FALSE,
                       bwmethod = "cv.ls"), "conflicts with the supplied bandwidth")
  expect_error(npindexbw(y ~ x, data = data.frame(x = x$x, y = y),
                         bwmethod = "cv.mae"), "bwmethod")
  expect_error(npindex(y ~ x, data = data.frame(x = x$x, y = y),
                       bwmethod = "cv.mae"), "bwmethod")
})
