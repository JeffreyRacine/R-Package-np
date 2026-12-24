test_that("conditional fits initialize unused native gradient buffers before masking", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  # Observe the unmasked return on a private copy of the method.
  probe <- function() {
    old <- options(np.messages = FALSE, np.tree = FALSE, np.profile.compress = FALSE, npRmpi.autodispatch = FALSE)
    on.exit(options(old))
    ns <- asNamespace("npRmpi")
    native <- get(".np_conditional_native_call", ns)
    i <- seq_len(17L)
    x <- data.frame(x = i / 20)
    y <- data.frame(y = sin(i / 4))
    run <- function(cdf, se) {
      bw <- if (cdf) npcdistbw else npcdensbw
      b <- bw(xdat = x, ydat = y, bws = c(.25, .35),
              bandwidth.compute = FALSE, bwscaling = FALSE, regtype = "lc")
      fit <- get(if (cdf) "npcdist.condbandwidth" else "npcdens.conbandwidth", ns)
      observed <- NULL
      capture <- function(...) {
        value <- native(...)
        observed <<- value
        value
      }
      environment(fit) <- list2env(list(.np_conditional_native_call = capture),
                                   parent = environment(fit))
      fit(bws = b, txdat = x, tydat = y, exdat = x[1:3, , drop = FALSE],
          eydat = y[1:3, , drop = FALSE], gradients = FALSE, se = se)
      observed
    }
    list(run(FALSE, FALSE), run(FALSE, TRUE), run(TRUE, FALSE), run(TRUE, TRUE))
  }
  environment(probe) <- asNamespace("npRmpi")
  out <- .npRmpi_bcast_cmd_expr(substitute(FUN(), list(FUN = probe)))
  expect_length(out, 4L)
  for (j in seq_along(out)) {
    z <- out[[j]]
    expect_true(all(is.finite(z[["condens"]])))
    expect_identical(writeBin(z[["congrad"]], raw()), raw(24L))
    if (j %% 2L == 0L)
      expect_identical(writeBin(z[["congerr"]], raw()), raw(24L))
    else
      expect_null(z[["congerr"]])
  }
})
