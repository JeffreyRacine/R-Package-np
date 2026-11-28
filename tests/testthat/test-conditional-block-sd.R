test_that("ordered-pairs SD pivots preserve tiny representable slopes and sidedness", {
  draws <- rbind(c(-2, 0, 1, 4), c(-2, 0, 1, 4)*1e-210,
                 c(0, 1, 4, 2), c(0, 0, 0, 0))
  for (asymmetric in c(FALSE, TRUE)) {
    a <- .np_plot_ordered_pairs_sd(draws, .25, 4L, asymmetric, TRUE)
    expect_equal(a$scales[2L, ]/1e-210, a$scales[1L, ])
    expect_equal(a$se[2L]/1e-210, sd(draws[1L, ]))
    expect_equal(a$cuts[2L, ], a$cuts[1L, ])
    expect_identical(a$scales[4L, ], c(0, 0))
    expect_true(all(is.finite(a$maximum)))
    directed <- if (asymmetric) {
      v <- draws[1L, ]
      sqrt(2*c(mean(pmax(v, 0)^2), mean(pmax(-v, 0)^2)))
    } else rep(sd(draws[1L, ]), 2)
    expect_equal(a$scales[1L, ], directed)
    if (asymmetric) expect_identical(a$scales[3L, 2L], 0)
  }
  expect_error(.np_plot_ordered_pairs_sd(matrix(1, 1, 9), .05, 1, FALSE, TRUE),
               "nonzero conditional block error")
  z <- .np_plot_ordered_pairs_sd(matrix(0, 1, 9), .05, 1, FALSE, FALSE)
  expect_null(z$maximum)
})

test_that("ordered SD bands label the calibration and preserve requested scopes", {
  set.seed(671)
  d <- data.frame(x = rnorm(61), y = rnorm(61))
  b <- npcdistbw(y~x, data = d, bws = c(.45,.4), bandwidth.compute = FALSE)
  control <- np_conditional_bias_control("block-reference")
  for (mode in c("asymmetric-sd", "symmetric-sd")) {
    label <- .np_conditional_display_construction(control, mode)
    expect_match(.np_plot_all_band_legend_labels("bootstrap", label)[1L],
                 "standardized")
    p <- function(scope) suppressWarnings(plot(b, band = scope, center = "bias-corrected",
      errors = "bootstrap", bootstrap = "geom", interval = mode, bias.control = control,
      output = "data", B = 79L, neval = 5L))
    before <- .Random.seed
    all <- p("all")
    single <- p("pointwise")
    expect_identical(before, .Random.seed)
    check <- function(z, scope)
      as.data.frame(z, panel = 1L, target = 1L, band = scope)
    one <- check(single, "pointwise")
    point <- check(all, "pointwise")
    expect_identical(one$lower, point$lower)
    expect_identical(one$upper, point$upper)
    joint <- check(all, "simultaneous")
    expect_true(all(joint$lower <= point$lower & joint$upper >= point$upper))
    expect_true(all(vapply(all$inference[[1L]]$components, function(z)
      identical(z$interval, mode), logical(1))))
    if (mode == "symmetric-sd")
      expect_equal(joint$bias_corrected-joint$lower, joint$upper-joint$bias_corrected)
  }
})

