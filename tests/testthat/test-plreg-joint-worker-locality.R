test_that("joint worker computations restore the incoming native and R context", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  # Substitute only the numerical leaf. No communicator traffic belongs
  # inside the local section, including when the leaf signals an error.
  worker <- npRmpi:::.np_pljoint_worker_part
  env <- new.env(parent = environment(worker))
  environment(worker) <- env
  state <- function() {
    old <- .Call("C_np_set_local_regression_mode", TRUE, PACKAGE = "npRmpi")
    .Call("C_np_set_local_regression_mode", old, PACKAGE = "npRmpi")
    list(getOption("npRmpi.autodispatch.disable"),
         getOption("npRmpi.autodispatch.context"),
         getOption("npRmpi.local.regression.mode"), old)
  }
  env$.np_pljoint_mpi_part <- function(b, data, folds) {
    if (b) stop("fold error")
    list(folds, state())
  }
  original <- state()
  on.exit({
    options(npRmpi.autodispatch.disable = original[[1L]],
            npRmpi.autodispatch.context = original[[2L]],
            npRmpi.local.regression.mode = original[[3L]])
    .Call("C_np_set_local_regression_mode", original[[4L]], PACKAGE = "npRmpi")
  }, add = TRUE, after = FALSE)
  # Exercise the real loop against a single scripted request. The gather
  # must see the original communicator and the assigned rank's rows.
  loop <- npRmpi:::.np_pljoint_worker
  environment(loop) <- env
  env$.np_pljoint_worker_part <- worker
  env$mpi.comm.rank <- function(...) 1L
  env$mpi.comm.size <- function(...) 2L
  messages <- list(list(count = 4L), FALSE, NULL)
  i <- 0L
  env$mpi.bcast.Robj <- function(...) {
    i <<- i + 1L
    messages[[i]]
  }
  sent <- NULL
  env$.npRmpi_gather_object <- function(packet, ...) {
    sent <<- list(packet, state())
  }
  loop()
  expect_identical(sent, list(list(3:4, rep(list(TRUE), 4L)), original))
  for (nested in c(FALSE, TRUE)) {
    options(npRmpi.autodispatch.disable = nested,
            npRmpi.autodispatch.context = NULL,
            npRmpi.local.regression.mode = nested)
    .Call("C_np_set_local_regression_mode", nested, PACKAGE = "npRmpi")
    before <- state()
    expect_identical(worker(FALSE, NULL, state()), list(before, rep(list(TRUE), 4L)))
    expect_identical(state(), before)
    expect_error(worker(TRUE, NULL, integer()), "fold error")
    expect_identical(state(), before)
  }
})
