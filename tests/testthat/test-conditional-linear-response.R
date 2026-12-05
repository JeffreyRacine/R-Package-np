test_that("explicit conditional response uses actual local-linear and raw degree-one rows", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add=TRUE)
  d <- data.frame(x=seq(-1,1,length.out=79))
  d$y <- sin(2*d$x) + cos(seq_len(nrow(d)))
  for (cdf in c(FALSE,TRUE)) {
    bw <- if (cdf) npcdistbw else npcdensbw
    control <- np_conditional_bias_control("lp-response",pilot.bandwidth=c(x=.4,y=.35),
      simultaneous=if (cdf) "slice-bonferroni")
    ans <- lapply(c("ll","raw","bern"),function(kind) {
      b <- if (kind=="ll")
        bw(y~x,data=d,regtype="ll",bws=c(.4,.5),bwscaling=FALSE,bandwidth.compute=FALSE)
      else
        bw(y~x,data=d,regtype="lp",degree=1L,bernstein.basis=kind=="bern",
           bws=c(.4,.5),bwscaling=FALSE,bandwidth.compute=FALSE)
      eligible <- .np_conditional_lp_eligible
      expect_identical(eligible(b), cdf || kind == "bern")
      expect_true(eligible(b, explicit = TRUE))
      for (override in list(list(type = "adaptive_nn"), list(type = "generalized_nn"),
                            list(cxkertype = "uniform"), list(cykerorder = 4L),
                            list(cxkerbound = "range"), list(xndim = 2L),
                            list(degree = 3L), list(degree = 2L, bernstein.basis = FALSE))) {
        other <- b
        other[names(override)] <- override
        cubic.cdf <- cdf && kind == "bern" && identical(override, list(degree = 3L))
        expect_identical(eligible(other, explicit = TRUE), cubic.cdf)
      }
      set.seed(17)
      before <- globalenv()$.Random.seed
      p <- suppressWarnings(plot(b,errors="bootstrap",bootstrap="conditional-pilot",
        interval="symmetric-sd",band="all",center="bias-corrected",bias.control=control,
        random.seed=42L,B=133L,perspective=TRUE,neval=5L,output="data"))
      expect_identical(globalenv()$.Random.seed,before)
      expect_true(all(summary(p)$bands$resampling=="conditional-pilot"))
      if (cdf && kind != "bern") {
        auto <- suppressWarnings(plot(b, errors="bootstrap", center="bias-corrected",
          band="all", random.seed=42L, B=133L, perspective=TRUE, neval=5L, output="data"))
        expect_identical(globalenv()$.Random.seed, before)
        expect_identical(auto$request$bootstrap_selection, "default")
        expect_true(all(summary(auto)$bands$resampling == "conditional-pilot"))
      }
      z <- np_plot_bounds(p, band = "simultaneous", population = TRUE)
      expect_equal(z$estimate,as.data.frame(p,band="pointwise")$estimate)
      damaged <- p
      family <- z$family_id[[1L]]
      members <- p$coverage_families[[family]]$members
      damaged$coverage_families[[family]]$members <- members[-1L, , drop = FALSE]
      expect_error(np_plot_bounds(damaged, band = "simultaneous", population = TRUE),
                   "complete within-panel")
      lapply(c("pointwise", "simultaneous", "bonferroni"), function(scope) {
        tab <- as.data.frame(p, band = scope)
        tab[c("estimate", "bias_corrected", "lower", "upper")]
      })
    })
    expect_equal(ans[[1]],ans[[3]],tolerance=1e-8)
    expect_equal(ans[[2]],ans[[3]],tolerance=1e-8)
  }
})
