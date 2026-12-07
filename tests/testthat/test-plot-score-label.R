test_that("inverted quantile scores retain their construction with a caller subtitle", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  d <- data.frame(x = seq(-1, 1, length.out = 84L))
  d$y <- sin(d$x) + cos(seq_len(nrow(d)))
  bw <- npcdistbw(y ~ x, data = d, bws = c(.45, .6), bwscaling = FALSE,
                  bandwidth.compute = FALSE)
  fit <- npqreg(bws = bw, tau = .5)
  for (method in c("asymptotic", "bootstrap")) {
    args <- list(x = fit, errors = method, center = "bias-corrected", output = "data",
                 sub = "My subtitle", band = "all", neval = 5L, random.seed = 42L)
    args[[if (method == "bootstrap") "B" else "gaussian.draws"]] <- 199L
    z <- suppressWarnings(do.call(plot, args))
    tag <- z$panels[[1L]]$display$caption$construction
    expect_identical(tag, "experimental quantile score inversion")
    labels <- .np_plot_all_band_legend_labels(method, tag)
    expect_true(all(grepl("score inversion", labels)))
    expect_identical(z$panels[[1L]]$display$graphics$sub, "My subtitle")
  }
})
