test_that("kernel-sum offsets and native counts are checked before narrowing", {
  # Capture the R arguments only. Never allocate or pass an oversized result.
  f <- npksum.default
  e <- new.env(parent = environment(f))
  environment(f) <- e
  e$.npRmpi_master_local_entry_needed <- function(...) FALSE
  e$.npRmpi_autodispatch_active <- function(...) FALSE
  e$.npRmpi_npksum_should_localize <- function(...) FALSE
  e$intercept <- function(sym, ..., PACKAGE) {
    args <- list(...)
    stopifnot(identical(sym, "C_np_kernelsum"))
    stop(paste("captured", args[[17L]]), call. = FALSE)
  }
  body(f) <- do.call(substitute, list(body(f), list(.Call = as.name("intercept"))))
  stopifnot(!".Call" %in% all.names(body(f)), "intercept" %in% all.names(body(f)))
  e$.np_with_nn_radius_context <- function(expr, ...) {
    stopifnot(as.character(substitute(expr)[[1L]]) %in% c("intercept", "eval.native"))
    force(expr)
  }
  before <- options(np.tree = FALSE, np.profile.compress = FALSE)
  on.exit(options(before), add = TRUE)
  width <- function(n, derivative = FALSE) {
    x <- data.frame(u = seq_len(n)/n)
    if (derivative) x$v <- x$u^2
    f(txdat = x, exdat = x, bws = rep(.21, ncol(x)),
      return.kernel.weights = TRUE,
      permutation.operator = if (derivative) "derivative" else "none")
  }
  expect_error(width(46340L), "captured 2147395600")
  expect_error(width(46341L), "2147488281 elements.*weights buffer")
  expect_error(width(32767L, TRUE), "captured 1073676289")
  expect_error(width(32768L, TRUE), "2147483648 elements.*derivative.weights buffer")
})
