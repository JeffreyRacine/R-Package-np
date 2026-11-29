test_that("npindex validates named and positional formulas against a saved index", {
  if (!spawn_mpi_slaves()) skip("MPI slaves unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(40L)
  d <- data.frame(x = i / 40, z = cos(i), w = sin(i / 4), y = sin(i) + i / 20)
  f <- y ~ x + z
  for (method in c("ichimura", "kleinspady")) {
    if (method == "kleinspady") d$y <- as.integer(sin(i) + cos(i / 3) > 0)
    bw <- npindexbw(f, data = d, bws = c(1, .5, .3), method = method,
                    bandwidth.compute = FALSE)
    reference <- fitted(npindex(bw, se = FALSE))
    expect_identical(fitted(npindex(bw, formula = f, data = d, se = FALSE)), reference)
    expect_identical(fitted(npindex(bw, f, data = d, se = FALSE)), reference)
    expect_identical(fitted(npindex(bw, formula = NULL, se = FALSE)), reference)
    # These bindings deliberately disagree with the data used for selection.
    x <- d$w
    z <- rev(d$z)
    y <- rev(d$y)
    matched <- npindex(bw, formula = f, se = FALSE)
    expect_identical(fitted(matched), reference)
    expect_identical(getCall(matched)[["bws"]], quote(bw))
    expect_identical(getCall(matched)[["formula"]], quote(f))
    expect_identical(fitted(eval(getCall(matched))), reference)
    expect_identical(fitted(npindex(bw, f, se = FALSE)), reference)
    expect_identical(fitted(npindex(bw, formula = f, data = NULL, se = FALSE)), reference)
    replacement <- data.frame(x = x, z = z, y = y)
    expected <- fitted(npindex(bw, data = replacement, se = FALSE))
    expect_false(isTRUE(all.equal(expected, reference)))
    expect_identical(fitted(npindex(bw, formula = f, data = replacement, se = FALSE)), expected)
    expect_identical(fitted(npindex(bw, f, replacement, se = FALSE)), expected)
    expect_error(npindex(bw, formula = y ~ x + w, data = d), "supplied formula conflicts")
    expect_error(npindex(bw, y ~ x + w, data = d), "supplied formula conflicts")
    expect_error(npindex(bw, formula = local(y ~ x + z)), "different environment")
    native <- npindexbw(xdat = d[c("x", "z")], ydat = d$y, bws = c(1, .5, .3),
                        method = method, bandwidth.compute = FALSE)
    expect_identical(fitted(npindex(native, txdat = d[c("x", "z")], tydat = d$y,
                                    se = FALSE)), reference)
    expect_error(npindex(native, formula = f, data = d), "no stored formula")
  }
})
