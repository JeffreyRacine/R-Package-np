test_that("corrected slices retain their score process on the displayed grid", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.plot.progress = FALSE)
  on.exit(options(old), add = TRUE)
  j <- seq_len(120L)
  x <- rep(seq(-1, 1, length.out = 40L), each = 3L)
  g <- ordered(rep(1:3, 40L))
  y <- sin(x) + as.integer(g) / 3 + .4 * sin(7 * j) - .1 * cos(5 * j)
  d <- data.frame(x, g, y)
  verify <- function(fit, gradient, owner) {
    a <- list(x = fit, gradients = gradient, errors = "bootstrap",
              center = "bias-corrected", B = 199L, neval = 7L, output = "data")
    set.seed(419)
    before <- .Random.seed
    implicit <- do.call(plot, a)
    expect_identical(.Random.seed, before)
    expect_false(".np.move" %in% implicit$request$supplied)
    named <- do.call(plot, c(a, list(bootstrap = "inid", band = "pointwise")))
    expect_identical(implicit$panels, named$panels)
    expect_identical(.Random.seed, before)
    expect_true(length(implicit$inference) > 0L)
    for (info in implicit$inference) {
      expect_identical(info$construction, owner)
      expect_identical(info$resampling_law, "inid")
      p <- info$components$pointwise
      expect_identical(p$calibration, info$calibration)
      expect_identical(p$endpoint_construction, info$endpoint_construction)
      if (owner == "mixed-median-score") {
        expect_identical(p$interval, info$calibration)
        expect_match(info$conditioning, "transformed conditional mean")
      }
      crit <- info$calibration_details$critical_components
      expect_equal(crit$rank, 190)
      expect_identical(isTRUE(crit$original.scale),
                       identical(info$calibration, "original-scale pairs score"))
    }
    for (panel in implicit$panels) {
      t <- panel$intervals
      expect_true(all(is.finite(t$lower), is.finite(t$upper), t$lower <= t$upper))
    }
    expect_identical(summary(implicit), summary(unserialize(serialize(implicit, NULL))))
    expect_identical(.Random.seed, before)
  }
  density <- npcdens(npcdensbw(y ~ x + g, data = d, bws = c(.4, .4, .3),
                               regtype = "lc", bandwidth.compute = FALSE))
  verify(density, FALSE, "conditional-transport-score")
  verify(density, TRUE, "conditional-transport-score")
  distribution <- npcdist(npcdistbw(y ~ x + g, data = d, bws = c(.4, .4, .3),
                                     regtype = "ll", bandwidth.compute = FALSE))
  verify(distribution, FALSE, "conditional-transport-score")
  verify(distribution, TRUE, "conditional-transport-score")
  supplied <- nplsqreg(nplsqregbw(bws = y ~ x + g, data = d, bw = c(.24, .18),
                                  tau = .5, delta = .65, scale = rep(.4, nrow(d)),
                                  regtype = "ll", bandwidth.compute = FALSE))
  verify(supplied, FALSE, "mixed-median-score")
  verify(supplied, TRUE, "mixed-median-score")
})
