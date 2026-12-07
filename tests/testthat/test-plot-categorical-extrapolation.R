test_that("categorical extrapolation preserves the complete finite donor operator", {
  k <- ordered(rep(1:4, c(7, 14, 9, 10)), levels = 1:4)
  x <- data.frame(k = k)
  ev <- x[match(1:4, as.integer(k)), , drop = FALSE]
  b <- npudistbw(dat = x, bws = .33, bandwidth.compute = FALSE, okertype = "racineliyan")
  s <- .np_categorical_plot_prepare(b, x, TRUE, "asymptotic", "inid", "bias-corrected", NULL)
  a <- .np_categorical_plot_inference(s, ev, .05, 99L, "pointwise", normal = TRUE)
  full <- function(h) {
    bw <- npudistbw(dat = x, bws = h, bandwidth.compute = FALSE, okertype = "racineliyan")
    p <- .np_plot_density_unconditional(bw, x, ev, TRUE)
    list(mean = p$estimate, A = p$A)
  }
  m <- full(.33); h <- full(.165)
  expect_equal(a$center, 2*h$mean-m$mean, tolerance = 1e-12)
  expect_equal(a$se, sqrt(rowSums((2*h$A-m$A)^2)*nrow(x)/(nrow(x)-1)), tolerance = 1e-12)
  expect_identical(tail(a$center, 1L), 1)
  expect_identical(tail(a$se, 1L), 0)
  expect_identical(a$settings$draws, 0L)
  expect_error(.np_categorical_plot_prepare(b, x, TRUE, "bootstrap", "fixed",
      "bias-corrected", "pairs-percentile"), "iid percentiles")
})

test_that("categorical extrapolation honors the explicit scope and iid law", {
  x <- data.frame(k = factor(rep(1:4, c(9, 13, 18, 10))))
  b <- npudensbw(dat = x, bws = .2, bandwidth.compute = FALSE)
  arg <- list(x = b, xdat = x, errors = "bootstrap", bootstrap = "inid", B = 99L,
              center = "bias-corrected", interval = "reference-pairs", band = "all", output = "data",
              random.seed = 440L, bias.control = np_udens_bias_control("categorical-extrapolation"))
  set.seed(615L); start <- .Random.seed
  o <- suppressWarnings(do.call(plot, arg))
  expect_identical(.Random.seed, start)
  z <- lapply(c("pointwise", "simultaneous", "bonferroni"),
              function(k) as.data.frame(o, panel = 1L, target = 1L, band = k))
  expect_equal(z[[1L]]$bias_corrected, as.numeric(table(x$k))/nrow(x), tolerance = 1e-13)
  expect_true(all(z[[3L]]$lower <= z[[2L]]$lower & z[[2L]]$lower <= z[[1L]]$lower &
                  z[[3L]]$upper >= z[[2L]]$upper & z[[2L]]$upper >= z[[1L]]$upper))
  expect_identical(o$inference[[1L]]$components$pointwise$interval, "reference-pairs")
})
