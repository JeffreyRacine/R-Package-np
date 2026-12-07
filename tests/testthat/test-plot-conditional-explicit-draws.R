test_that("explicit response intervals use corrected curve ranks and coordinate scales", {
  x <- data.frame(x = seq(-1, 1, length.out = 39))
  y <- data.frame(y = sin(3 * x$x) + .5 * cos(5 * x$x))
  ex <- x[c(20, 12, 20, 7), , drop = FALSE]
  ey <- y[c(20, 11, 20, 32), , drop = FALSE]
  bw <- npcdistbw(xdat = x, ydat = y, bws = c(.3, .4), bwscaling = FALSE,
                  bandwidth.compute = FALSE, regtype = "lp", degree = 1L)
  h <- c(x = .4, y = .3)
  B <- 83L
  alpha <- .1
  prep <- .np_conditional_lp_prepare(bw, x, y, ex, ey, TRUE, h)
  withr::local_seed(58)
  tasks <- .np_conditional_tasks(prep$z, B)
  curves <- do.call(rbind, lapply(tasks, .np_conditional_lp_response_block, plan = prep$plan))
  ordered <- apply(curves, 2L, sort)
  k <- 1L + floor(B * alpha / 2)
  site.sd <- apply(curves, 2L, stats::sd)
  roots <- sweep(sweep(curves, 2L, prep$target), 2L, site.sd, "/")
  critical <- unname(stats::quantile(apply(abs(roots), 1L, max), 1 - alpha, type = 1L))
  for (kind in c("sd", "percentile")) {
    set.seed(58)
    out <- .np_conditional_lp_draw_intervals(bw, x, y, ex, ey, TRUE, h, B, alpha, "all", kind)
    expect_equal(out$se, site.sd, tolerance = 1e-12)
    expect_identical(out$bands$simultaneous[1L, ], out$bands$simultaneous[3L, ])
    if (kind == "sd") {
      expect_equal(unname(out$bands$simultaneous),
                   cbind(prep$center - critical * site.sd, prep$center + critical * site.sd),
                   tolerance = 1e-12)
    } else {
      expect_equal(unname(out$bands$pointwise), unname(t(ordered[c(k, B + 1L - k), ])))
      bounds <- out$bands$simultaneous
      covered <- sweep(curves, 2L, bounds[, 1L], ">=") & sweep(curves, 2L, bounds[, 2L], "<=")
      expect_gte(sum(rowSums(covered) == ncol(curves)), ceiling(B * (1 - alpha)))
    }
  }
})

test_that("response SD and raw percentiles retain distinct captions in all scopes", {
  for (scope in c("pointwise", "bonferroni", "simultaneous", "all")) {
    for (construction in c("lp-response-coordinate-sd", "lp-response-direct-ranks")) {
      labels <- .np_plot_variability_descriptor("bootstrap", scope, .05,
        "bias-corrected", construction = construction)$candidates
      pattern <- if (construction == "lp-response-coordinate-sd") "SD" else "percentile"
      expect_true(all(grepl(pattern, labels, fixed = TRUE)))
      legend <- .np_plot_all_band_legend_labels("bootstrap", construction)
      expect_identical(names(legend), c("pointwise", "simultaneous", "bonferroni"))
    }
  }
})
