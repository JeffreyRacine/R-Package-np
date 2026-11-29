test_that("ordinary conditional percentiles use the qualified scalar LC construction", {
  d <- data.frame(x = seq(-1, 1, length.out = 60))
  d$y <- sin(2*d$x) + .2*cos(seq_len(nrow(d)))
  base <- list(center = "bias-corrected", errors = "bootstrap", band = "simultaneous",
               neval = 3L, B = 79L, random.seed = 419L, output = "data")
  for (cdf in c(FALSE, TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    bw <- make(y ~ x, data = d, bws = c(.3, .4), regtype = "lc", bandwidth.compute = FALSE)
    fit <- if (cdf) npcdist(bw) else npcdens(bw)
    construction <- if (cdf) "pairs-score" else "density-spacing"
    control <- np_conditional_bias_control(construction)
    for (object in list(bw, fit)) {
      opts <- c(list(x = object), base)
      chosen <- suppressWarnings(do.call(plot, opts))
      explicit <- suppressWarnings(do.call(plot, c(opts, list(bias.control = control))))
      expect_identical(chosen$panels, explicit$panels)
      expect_identical(chosen$inference, explicit$inference)
      expect_identical(chosen$inference[[1L]]$correction, construction)
    }
    percentile <- list(center="bias-corrected",errors="bootstrap",interval="percentile")
    expect_identical(.np_conditional_percentile_default(bw, percentile)$bias.control, control)
    for (change in list(list(center="estimate"),list(errors="asymptotic"),
                        list(bootstrap="fixed"),list(bootstrap="geom"),list(interval="normal-sd"),
                        list(interval="symmetric-sd"),list(interval="asymmetric-sd"),
                        list(boot.control=np_boot_control(nonfixed="frozen")),
                        list(boot.control=np_boot_control(blocklen=3L)),
                        list(gradients=TRUE),list(quantreg=TRUE),list(bias.control=np_conditional_bias_control("analytic")))) {
      a <- modifyList(percentile,change)
      expect_identical(.np_conditional_percentile_default(bw,a),a)
    }
    for (change in list(list(type="adaptive_nn"),list(type="generalized_nn"),list(regtype="lp"),
                        list(regtype="ll"),list(cxkerorder=4L),list(cykerorder=4L),
                        list(cxkertype="uniform"),list(cykertype="epanechnikov"),
                        list(cykerbound="fixed"),list(cxkerbound="range"),
                        list(xndim=2L),list(yncon=0L))) {
      copy <- bw
      for (k in names(change)) copy[[k]] <- change[[k]]
      expect_identical(.np_conditional_percentile_default(copy,percentile),percentile)
    }
    neither <- percentile[c("center","errors")]
    expect_identical(.np_conditional_percentile_default(bw,neither),neither)
  }
})
