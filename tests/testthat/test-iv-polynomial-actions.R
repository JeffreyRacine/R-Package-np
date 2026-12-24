test_that("a fixed polynomial factor acts on each response with the original mask", {
  t <- seq(-1, 1, length.out = 24L)
  w <- cbind(exp(-t^2), 1 + t^2, rep(0, length(t)))
  y <- cbind(cos(t), t, t*t, t^3)
  for (degree in c(1L, 2L, 4L)) {
    x <- outer(t, 0:degree, "^")
    solve.block <- function(y) .Call(C_np_iv_case_qr, x, w, y, c(FALSE, FALSE, TRUE))
    expected <- vapply(seq_len(ncol(y)), function(j) c(solve.block(y[,j])),
                       numeric(ncol(x) * ncol(w)))
    expect_identical(solve.block(y), expected)
    expect_identical(solve.block(y[,1L,drop = FALSE]), expected[,1L,drop = FALSE])
    expect_error(solve.block(t(y)), "invalid IV response block")
    expect_error(solve.block(y[,FALSE,drop = FALSE]), "invalid IV response block")
    y.bad <- y
    y.bad[1,4] <- NA_real_
    expect_error(solve.block(y.bad), "invalid IV response")
  }
})

test_that("ordered IV pairs respect the finite draw and display budgets", {
  old <- options(np.plot.wild.chunk.size = 16L)
  on.exit(options(old), add = TRUE)
  expect_equal(.np_iv_ordinary_span(100, 15, 20, 9999, "sd"), 9999)
  for (method in c("sd", "percentile")) {
    span <- .np_iv_ordinary_span(1655, 1647, 1655, 999, method)
    expect_true(span >= 2 && span < 999)
    expect_error(.np_iv_ordinary_span(100, 20000, 20000, 999, method), "memory")
  }
  expect_lt(.np_iv_ordinary_span(100, 2000, 2000, 999, "normal-sd"), 999)
  expect_false(.np_iv_ordinary_match(1 + 3e-12, 1))
  expect_false(.np_iv_ordinary_match(c(1, 2), 1))
  expect_true(.np_iv_ordinary_match(1 + 1e-12, 1))
  for (law in list(NULL, "wild", "fixedx", "geometric")) {
    request <- list(bootstrap = law)
    expect_error(.np_iv_ordinary_bands(NULL, "npregiv", FALSE, request,
      list(), "data", FALSE, FALSE, NULL, NULL, NULL), "explicit bootstrap")
  }
})

test_that("large duplicate site sets retain typed keys without a dense cache", {
  n <- 1200L
  at <- data.frame(x = rep(seq_len(901L), 2L))
  map <- .np_iv_site_map(at, n)
  expect_identical(map$index, at$x)
  owner <- .np_iv_site_rows(n, map, function(j) outer(as.double(j), seq_len(n)))
  expect_true(length(owner$tiles) > 1L)
  select <- c(4L, 903L, 12L, 905L)
  expect_equal(owner$rows(select), outer(as.double(at$x[select]), seq_len(n)))
})

test_that("ordinary IV labels distinguish the three calibrations on replay", {
  for (interval in c("sd", "normal-sd", "percentile")) {
    req <- list(band = if (interval == "normal-sd") "pointwise" else "all", interval = interval)
    a <- .np_iv_ordinary_caption(req, list())
    b <- .np_iv_ordinary_caption(req, list(sub = "User subtitle"))
    expect_identical(a$construction, b$construction)
    expect_true(b$suppressed)
    label <- .np_plot_variability_descriptor("bootstrap", req$band, .05, "estimate",
                                             construction = a$construction)$candidates
    expect_true(all(grepl("IV pairs", label, fixed = TRUE)))
    expect_false(any(grepl("corrected", label, fixed = TRUE)))
    expect_true(all(grepl(switch(interval, sd = "empirical", "normal-sd" = "normal",
                                 percentile = "percentiles"), label, fixed = TRUE)))
    if (req$band == "all") {
      legend <- .np_plot_all_band_legend_labels("bootstrap", b$construction)
      expect_false(any(grepl("corrected|normal", legend)))
      expect_true(grepl(if (interval == "sd") "maximum" else "ranks", legend[["simultaneous"]]))
    }
  }
})

test_that("IV empirical panels preserve ranks, tails and dependence", {
  for (B in c(9L, 18L, 99L)) {
    y <- outer(seq_len(B), 1:7, function(i, j) (i + j * i^2) %% 13)
    mu <- colMeans(y)
    for (interval in c("sd", "percentile")) {
      req <- list(band = "all", interval = interval, alpha = .25)
      reference <- suppressWarnings(.np_plot_structural_boot_bounds(y, mu, "all",
        if (interval == "sd") "symmetric-sd" else interval, .25))
      for (width in c(1L, 3L, 7L))
        expect_identical(suppressWarnings(.np_iv_ordinary_empirical(y, mu, req, width)), reference)
    }
  }
  expect_error(.np_iv_ordinary_empirical(y * 0, mu, req, 1L), "variation")
})

test_that("Taylor residuals visit each fitted term in order", {
  x <- as.double(1:11) / 7
  V <- cbind(x, sin(x))
  a <- outer(x, x[1:3])
  cases <- c(4L, 4L, 1L)
  B <- list(V)
  terms <- list()
  score <- function(j) .Call(C_np_iv_taylor_scores, a, V, cases, j, B, terms)
  for (order in 0:5) {
    if (order) {
      terms[[order]] <- a^order
      B[[order + 1L]] <- V / (order + 1)
    }
    r <- rep(V[cases, 2], each = 11) - V[, 2]
    for (k in seq_len(order)) r <- r - terms[[k]] * B[[k + 1L]][, 2]
    expect_identical(score(2L), a * r)
  }
  expect_error(score(3L), "index")
  cases[1L] <- NA_integer_
  expect_error(score(1L), "donor")
})
