test_that("population bounds and observed extremes have distinct uncertainty", {
  d <- data.frame(x=seq(.03,.97,length.out=71L)^1.2)
  for (type in c("adaptive_nn","generalized_nn")) for (mode in c("fixed","range")) {
    a <- list(dat=d,bws=9,bwtype=type,bandwidth.compute=FALSE,ckerbound=mode)
    if (mode=="fixed") a <- c(a,list(ckerlb=0,ckerub=1))
    b <- do.call(npudistbw,a)
    st <- .np_udist_plot_prepare(np_udist_bias_control("orthant-envelope"),b,d,"bias-corrected",
                                 "bootstrap","inid","all",NULL,FALSE,"pairs-percentile")
    g <- data.frame(x=c(b$ckerlb,b$ckerub))
    set.seed(214L); before <- .Random.seed
    z <- .np_udist_nn_empirical_envelope(st,g,.05,99L,c("pointwise","simultaneous","bonferroni"))
    if (mode=="fixed") {
      expect_identical(z$settings$draws,0L); expect_identical(.Random.seed,before)
      for (sc in z$intervals) expect_equal(unname(sc[,,1]),cbind(c(0,1),c(0,1)))
    } else {
      expect_identical(z$settings$draws,99L)
      for (sc in z$intervals) expect_true(all(sc[,2L,1L]>sc[,1L,1L]))
    }
  }
})
test_that("literal zero-radius CDF draw respects a support face and an interior tie", {
  x <- c(1,2,3,4,5); count <- c(0L,0L,5L,0L,0L)
  for (ann in c(TRUE,FALSE)) {
    plan <- list(sorted=x,order=seq_along(x),grid=c(1,3,5),rank=2L,ann=ann,
                 kernel="uniform",bounded=TRUE,bounds=c(1,5))
    expect_equal(.np_udist_nn_pairs_value(plan,count),c(0,.5,1))
  }
})

test_that("known beta support admits the scalar iid empirical percentile", {
  d <- data.frame(x = seq(.03, .97, length.out = 71L)^1.2)
  scopes <- c("pointwise", "simultaneous", "bonferroni")
  for (type in c("adaptive_nn", "generalized_nn")) {
    b <- npudistbw(dat = d, bws = 9L, bwtype = type, bandwidth.compute = FALSE,
                   ckertype = "beta", ckerbound = "fixed", ckerlb = 0, ckerub = 1)
    state <- .np_udist_orthant_prepare(b, d, "bias-corrected", "bootstrap", "inid",
                                      "pairs-percentile", "all")
    grid <- data.frame(x = c(0, min(d$x), .5, max(d$x), 1))
    res <- .np_with_seed(214L, .np_udist_nn_empirical_envelope(state, grid, .05, 199L, scopes))
    expect_identical(res$settings$stochastic.family.size, 3L)
    expect_identical(res$settings$law, "inid")
    for (band in res$intervals) {
      expect_equal(unname(band[c(1L,5L),,1L]), cbind(c(0,1),c(0,1)))
      expect_true(all(band[2:4,2L,1L] > band[2:4,1L,1L]))
    }
    for (law in c("gaussian", "inid")) {
      gaussian <- law == "gaussian"
      sd.state <- .np_udist_orthant_prepare(b, d, "bias-corrected",
        if (gaussian) "asymptotic" else "bootstrap", if (gaussian) NULL else law,
        if (gaussian) NULL else "symmetric-sd", "all")
      sd.result <- .np_with_seed(214L, .np_udist_nn_empirical_envelope(sd.state, grid, .05, 199L, scopes))
      expect_identical(sd.result$settings$law, law)
      expect_identical(sd.result$settings$stochastic.family.size, 3L)
      for (band in sd.result$intervals) {
        expect_equal(unname(band[c(1L,5L),,1L]), cbind(c(0,1),c(0,1)))
        expect_equal(unname(rowMeans(band[,,1L])), sd.result$center, tolerance = 1e-12)
      }
    }
    expect_error(.np_udist_orthant_prepare(b, d, "bias-corrected", "bootstrap", "inid",
                                          "tail-envelope", "all"), "supports")
  }
})
