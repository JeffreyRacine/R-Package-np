test_that("beta fitted-shift admissions distinguish level, slope and scale policy", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  x <- data.frame(x = seq(.05, .95, length.out = 32L))
  y <- sin(4 * x$x) + .25 * cos(seq_len(nrow(x)))
  for (type in c("generalized_nn", "adaptive_nn")) {
    one <- nplsqregbw(xdat = x, ydat = y, tau = .5, bwtype = type,
      ckertype = "beta", ckerbound = "fixed", ckerlb = 0, ckerub = 1,
      regtype = "lp", degree = 1L, bernstein.basis = TRUE)
    for (tau in c(.25, .4, .5, .75)) for (slope in c(FALSE, TRUE)) {
      one$tau <- tau
      screened <- tau %in% c(.25, .5, .75)
      excluded <- type == "adaptive_nn" && ((slope && tau == .25) || (!slope && tau == .5))
      expect_identical(.np_plot_lsq_beta_eligible(one, slope), screened && !excluded)
      supplied <- one
      supplied$scale.type <- "supplied"
      expect_identical(.np_plot_lsq_beta_eligible(supplied, slope), screened)
    }
  }
})
