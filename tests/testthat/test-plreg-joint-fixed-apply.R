test_that("fixed joint deleted means agree with the literal influence rows", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.tree = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(4219)
  n <- 50L
  z <- rep(round(rnorm(n/2), 1), 2L)
  u <- factor(rep(c(1, 2, 2, 1, 1), length.out = n))
  x <- rnorm(n)
  data <- data.frame(y = sin(z) + x + rnorm(n), x, z, u)
  for (type in c("lc", "ll", "lp")) {
    controls <- list(formula = y ~ x | z + u, data = data, plmethod = "joint.cv",
                     regtype = type, bandwidth.compute = FALSE)
    if (type == "lp") controls$degree <- 2L
    cache <- NULL
    for (h in if (type == "lc") c(.4, 200, 1e6) else .4) {
      for (lambda in if (type == "lc") c(0, .2, .5) else .2) {
        bw <- do.call(npplregbw, c(controls, list(bws = c(h, lambda))))
        b <- bw$smoother
        d <- bw$training
        rhs <- .np_pljoint_rhs(d)
        if (type == "lc" && is.null(cache)) cache <- .np_pljoint_cell_cache(d$z, rhs)
        spec <- npValidatedConditionalRegSpec(b, where = "joint CV", ncon.field = "ncon")
        hat <- .npreghat_exact_lp_matrix_from_regression_core(
          b, d$z, degree = spec$degree.engine, basis = spec$basis.engine,
          bernstein.basis = spec$bernstein.basis.engine, leave.one.out = TRUE)
        expected <- hat %*% rhs
        for (folds in list(seq_len(n), 9:21, c(3L, 6L, 29L))) {
          literal <- expected[folds, , drop = FALSE]
          actual <- .np_pljoint_apply(b, d$z, rhs, folds = folds)
          expect_equal(as.numeric(actual), as.numeric(literal), tolerance = 1e-11)
          if (type == "lc") {
            closed <- cache(b, folds)
            expect_equal(as.numeric(closed), as.numeric(literal), tolerance = 1e-11)
          }
        }
      }
    }
  }
  # Separate fits may share tuning and predictor values but have different responses.
  b <- npplregbw(y ~ x | z + u, data = data, bws = c(.4, 0),
                 plmethod = "joint.cv", bandwidth.compute = FALSE)$smoother
  rhs <- cbind(x, rev(x))
  first <- .np_pljoint_cell_cache(data[c("z", "u")], rhs)
  second <- .np_pljoint_cell_cache(data[c("z", "u")], -rhs)
  expect_equal(as.numeric(second(b, 3:16)), -as.numeric(first(b, 3:16)))
  expect_null(.np_pljoint_cell_cache(data[c("z", "u")], rhs * 1e200))
})

test_that("binary LC winners certify when a large linear signal cancels", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.tree = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(931)
  n <- 80L
  d <- data.frame(x = rnorm(n), w = rnorm(n), z = runif(n, -2, 2),
                  u = factor(sample.int(2L, n, replace = TRUE)))
  d$y <- 1e4 * (2*d$x - d$w) + sin(1.5*d$z) + .6*(d$u == "2") + rnorm(n, sd = .01)
  for (engine in c("nomad", "nomad+powell")) {
    b <- npplregbw(y ~ x + w | z + u, data = d, plmethod = "joint.cv",
                   search.engine = engine, nmulti = 1L,
                   nomad.opts = list(MAX_BB_EVAL = 5L))
    expect_true(b$search$certified)
    expect_equal(b$search$objective, npplreg(b)$fval, tolerance = 1e-12)
  }
})

test_that("an isolated donor leaves the other LC rows invariant to fold blocks", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.tree = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(744)
  n <- 64L
  d <- data.frame(z = runif(n, -1, 1), u = factor(sample.int(2L, n, TRUE)),
                  x = rnorm(n), w = rnorm(n))
  d$z[n] <- max(d$z[-n]) + 2.85
  d$y <- 1e5*(2*d$x - d$w) + sin(d$z)
  b <- npplregbw(y ~ x + w | z + u, data = d, plmethod = "joint.cv",
                 bws = c(.1, .1), bandwidth.compute = FALSE)
  tr <- b$training
  rhs <- .np_pljoint_rhs(tr)
  for (cells in list(NULL, .np_pljoint_cell_cache(tr$z, rhs))) {
    rows <- function(i) .np_pljoint_apply(b$smoother, tr$z, rhs, folds = i, cells = cells)
    full <- rows(seq_len(n))
    parts <- rbind(rows(seq_len(n-1L)), rows(n))
    expect_identical(as.numeric(full), as.numeric(parts))
  }
})

test_that("heartbeat blocks share a cached bandwidth and unsupported rows reject early", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.tree = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  n <- 64L
  d <- data.frame(z = seq(-1, 1, length.out = n), u = factor(rep(1:2, n/2)),
                  x = sin(seq_len(n)), y = cos(seq_len(n)))
  d$z[n] <- 12
  b <- npplregbw(y ~ x | z + u, data = d, plmethod = "joint.cv",
                 bws = c(.02, .2), bandwidth.compute = FALSE)
  rhs <- .np_pljoint_rhs(b$training)
  expect_error(.np_pljoint_apply(b$smoother, b$training$z, rhs, folds = seq_len(n),
               cells = function(...) stop("unexpected full cache pass")),
               "zero effective mass in a deleted row")
  owned <- 17:48
  cache <- .np_pljoint_cell_cache(b$training$z, rhs, owned)
  for (outside in list(1:10, c(17L, 16L, 48L), c(17L, 49L, 48L)))
    expect_error(cache(b$smoother, outside), "outside its assigned partition")
  expect_length(environment(cache)$entries, 0L)
  for (h in 1:8) {
    bw <- npplregbw(y ~ x | z + u, data = d, plmethod = "joint.cv",
                    bws = c(h, .2), bandwidth.compute = FALSE)
    first <- cache(bw$smoother, 17:37)
    last <- cache(bw$smoother, 38:48)
    expect_identical(as.numeric(cache(bw$smoother, owned)), as.numeric(rbind(first, last)))
  }
  entries <- environment(cache)$entries
  expect_length(entries, 8L)
  expect_true(all(vapply(entries, function(e)
    nrow(e$same) == length(owned) && !anyNA(e$same[,1L]) && !anyNA(e$other[,1L]), TRUE)))
})

test_that("an empty coordinator recognizes eligible worker caches", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  # Exercise the coordinator decision with the ordinary one-worker test pool.
  local_mocked_bindings(.np_pljoint_folds = function(...) integer(), .package = "npRmpi")
  z <- data.frame(z = 1:6, u = factor(rep(1:2, 3)))
  rhs <- cbind(y = sin(z$z), x = z$z)
  cache.used <- function(rows) isTRUE(attr(rows, "np.pljoint.cells", exact = TRUE))
  expect_true(.np_pljoint_run(z, rhs, cache.used, reuse.cells = TRUE))
  expect_false(.np_pljoint_run(z["z"], rhs, cache.used, reuse.cells = TRUE))
})
