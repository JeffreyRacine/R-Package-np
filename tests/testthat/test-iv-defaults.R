test_that("ordinary IV bootstrap defaults resolve without changing the saved call", {
  i <- seq_len(48L)
  w <- seq(-1, 1, length.out = length(i))
  z <- .7 * w + .23 * sin(i)
  y <- cos(1.4 * z) + .2 * sin(i)
  for (fit in list(npregiv, npregivderiv)) {
    f <- fit(y, z = z, w = w, nmulti = 1L, iterate.max = 5L)
    a <- plot(f, errors = "bootstrap", B = 49L, neval = 5L, output = "data")
    b <- plot(f, errors = "bootstrap", center = "estimate", bootstrap = "inid",
              interval = "sd", band = "pointwise", random.seed = 42L,
              B = 49L, neval = 5L, output = "data")
    expect_identical(a$request$bootstrap, "inid")
    expect_identical(a$request$center, "estimate")
    expect_false(any(c("center", "bootstrap") %in% a$request$supplied))
    expect_identical(a$panels[[1L]]$values, b$panels[[1L]]$values)
    expect_identical(a$panels[[1L]]$intervals, b$panels[[1L]]$intervals)
    expect_error(plot(f, errors = "bootstrap", bootstrap = NULL, B = 49L),
                 "explicit bootstrap")
    expect_identical(plot(f, output = "data")$request$errors, "none")
  }
})
