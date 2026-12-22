test_that("tied IV scores keep all donors and reject mismatched rank operators", {
  for (n in c(513L, 1025L, 1655L)) {
    for (r in c(2L, 4L, 65L)) {
      parts <- .np_iv_tied_partition(n, r)
      expect_identical(unlist(parts, use.names = FALSE), seq_len(n))
      expect_true(all(head(lengths(parts), -1L) %% 32L == 0L))
      expect_true(diff(range(ceiling(lengths(parts) / 32))) <= 1)
    }
  }
  x <- matrix(1, 2L, 4L)
  part <- function(i) structure(matrix(1, 1L, 4L), cases = i,
    primal = seq_len(4L), operator = list(1, 2), ties = matrix(1, 2L, 2L))
  p <- list(part(1:2), part(3:4))
  expect_identical(.np_iv_tied_collect(x, p, NULL)$squares, rep(2, 4L))
  expect_error(.np_iv_tied_collect(x, rev(p), NULL), "partition")
  attr(p[[2]], "operator") <- list(1, 3)
  expect_error(.np_iv_tied_collect(x, p, NULL), "operators disagree")
})

test_that("a final singleton retains its original scatter and RNG owner", {
  local_mocked_bindings(.npRmpi_bootstrap_worker_count = function(comm) 1L,
                        .package = "npRmpi")
  for (n in c(513L, 514L, 1025L, 1026L)) {
    z <- seq_len(n)
    z[513L] <- z[512L]
    s <- list(design = list(z = rev(z), w = z), response = z,
              selection = list(method = "landweber-fridman"))
    for (d in c(FALSE, TRUE))
      expect_identical(is.null(.np_iv_tied_plan(s, z, d, d)), n %% 512L == 1L)
  }
})

test_that("the donor schedule keeps a full task for rank zero", {
  workers <- 16L
  local_mocked_bindings(.npRmpi_bootstrap_worker_count = function(comm) workers,
                        .package = "npRmpi")
  z <- seq_len(514L)
  z[513L] <- z[512L]
  s <- list(response = z, design = list(w = z, z = rev(z)),
            selection = list(method = "landweber-fridman"))
  for (d in c(FALSE, TRUE)) {
    workers <- 16L
    expect_false(is.null(.np_iv_tied_plan(s, z, d, d)))
    workers <- 17L
    expect_null(.np_iv_tied_plan(s, z, d, d))
  }
})

test_that("donor sharing checks every rank before the IV score calculation", {
  status <- cbind(0:2, rep(1, 3L))
  local_mocked_bindings(.npRmpi_bootstrap_worker_count = function(comm) 2L,
    .npRmpi_bootstrap_fanout_enabled = function(...) TRUE,
    .npRmpi_bootstrap_run_fanout = function(tasks, worker, ...) {
      stopifnot(length(tasks) == 3L, identical(worker, .np_iv_tied_probe))
      status
    }, .package = "npRmpi")
  expect_true(.np_iv_tied_compatible())
  status[3L, 2L] <- 0
  expect_false(.np_iv_tied_compatible())
  status[2L, 1L] <- 0
  expect_error(.np_iv_tied_compatible(), "Incomplete IV plot rank check")
})
