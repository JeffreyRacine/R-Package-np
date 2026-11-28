test_that("scalar bounded CDF normal intervals use the actual selected uncertainty law", {
  set.seed(2121)
  X <- data.frame(x=rbeta(97,2,3))
  control <- np_udist_bias_control("orthant-envelope")
  for(type in c("adaptive_nn","generalized_nn")){
    b <- npudistbw(dat=X,bws=15L,bwtype=type,ckertype="uniform",ckerbound="fixed",
      ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
    for(pairs in c(FALSE,TRUE)){
      opts <- list(x=b,xdat=X,neval=7L,output="data",center="bias-corrected",band="pointwise",
        bias.control=control,errors=if(pairs)"bootstrap" else "asymptotic",random.seed=331L,xtrim=.1)
      if(pairs){opts$B<-199L;opts$bootstrap<-"inid"}
      invoke <- function(interval,trim=.1){
        opts$interval<-interval;opts$xtrim<-trim;suppressWarnings(do.call(plot,opts))
      }
      seed <- .Random.seed
      literal <- invoke("normal-sd")
      protected <- invoke("symmetric-sd")
      l <- as.data.frame(literal);p<-as.data.frame(protected)
      expect_identical(.Random.seed,seed)
      expect_identical(l$estimate,p$estimate)
      expect_identical(l$bias_corrected,p$bias_corrected)
      expect_identical(l$std_error,p$std_error)
      expect_equal(l$lower,l$bias_corrected-qnorm(.975)*l$std_error,tolerance=1e-14)
      expect_equal(l$upper,l$bias_corrected+qnorm(.975)*l$std_error,tolerance=1e-14)
      expect_identical(literal$inference[[1L]]$draws,if(pairs)199L else 0L)
      expect_error(invoke("normal-sd",0),"10th and 90th")
    }
  }
})

test_that("bounded beta central normal intervals retain CDF units across the tail pivot", {
  X <- data.frame(x = 2 + 3 * seq(.02, .98, length.out = 79L)^1.3)
  grid <- data.frame(x = as.numeric(quantile(X$x, c(.2, .5, .8))))
  for (type in c("adaptive_nn", "generalized_nn")) {
    make <- function(mode)
      npudistbw(dat = X, bws = 12L, bwtype = type, ckertype = "beta",
                ckerbound = mode, ckerlb = if (mode == "fixed") 2 else NULL,
                ckerub = if (mode == "fixed") 5 else NULL, bandwidth.compute = FALSE)
    for (mode in c("fixed", "range")) for (paired in c(FALSE, TRUE)) {
      b <- make(mode)
      method <- if (paired) "bootstrap" else "asymptotic"
      law <- if (paired) "inid" else NULL
      prepare <- function(bw, calibration, scope)
        .np_udist_orthant_prepare(bw, X, "bias-corrected", method, law, calibration, scope)
      state <- prepare(b, NULL, "pmzsd")
      literal <- .np_with_seed(43L, .np_udist_nn_empirical_envelope(state, grid, .05, 99L, "pointwise"))
      protected <- prepare(b, if (paired) "symmetric-sd" else NULL, "pointwise")
      ref <- .np_with_seed(43L, .np_udist_nn_empirical_envelope(protected, grid, .05, 99L, "pointwise"))
      expect_identical(literal$center, ref$center)
      expect_identical(literal$original.center, ref$original.center)
      expect_identical(literal$se, ref$se)
      expect_identical(literal$settings$draws, if (paired) 99L else 0L)
      expect_gt(literal$original.center[3L], .5)
      expect_error(.np_udist_nn_empirical_envelope(state, X[1L,,drop=FALSE], .05, 99L, "pointwise"), "10th and 90th")
      expect_identical(state$known, identical(mode, "fixed"))
    }
  }
})

test_that("bounded adaptive CDF plots request uncertainty from the selected interval", {
  d <- data.frame(x = (seq_len(80L) + sin(seq_len(80L))/2)/82)
  for (kernel in c("gaussian", "epanechnikov", "uniform", "beta")) {
    b <- npudistbw(dat = d, bws = 15L, bwtype = "adaptive_nn", ckertype = kernel,
                   ckerbound = "fixed", ckerlb = 0, ckerub = 1, bandwidth.compute = FALSE)
    expect_no_warning(p <- plot(b, xdat = d, center = "bias-corrected", errors = "asymptotic",
                                bias.control = np_udist_bias_control("orthant-envelope"),
                                band = "pointwise", interval = "normal-sd", xtrim = .1,
                                neval = 9L, output = "data"))
    v <- as.data.frame(p)
    expect_true(all(is.finite(v$std_error)))
    expect_equal(v$upper - v$bias_corrected, qnorm(.975) * v$std_error)
  }
})
