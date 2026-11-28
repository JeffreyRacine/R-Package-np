test_that("bounded nearest-neighbour CDF SD intervals distinguish fitted and known faces", {
  d <- data.frame(x=seq(.07,.94,length.out=85L)^1.12)
  for (mode in c("fixed","range")) for (cal in c("symmetric-sd","tail-envelope","asymmetric-sd")) {
    ar <- list(dat=d,bws=12,bwtype="generalized_nn",ckertype="epanechnikov",
               bandwidth.compute=FALSE,ckerbound=mode)
    if (mode=="fixed") ar <- c(ar,list(ckerlb=0,ckerub=1))
    b <- do.call(npudistbw,ar)
    st <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid",cal,"all")
    g <- data.frame(x=c(b$ckerlb,b$ckerub))
    set.seed(199);original <- .Random.seed
    z <- .np_udist_nn_empirical_envelope(st,g,.05,99L,c("pointwise","simultaneous","bonferroni"))
    expect_identical(z$settings$draws,0L)
    if (cal=="asymmetric-sd") {
      expect_null(z$settings$raw.critical)
      expect_identical(z$settings$calibration,cal)
    }
    expect_identical(.Random.seed,original)
    expect_identical(z$settings$calibration,cal)
    for (v in z$intervals) {
      if (mode=="fixed") expect_equal(unname(v[,,1]),cbind(0:1,0:1))
      else expect_true(all(v[,2,1]>v[,1,1]))
    }
    g <- data.frame(x=c(b$ckerlb,.43,.65,.43,b$ckerub))
    z <- .np_udist_nn_empirical_envelope(st,g,.05,99L,c("pointwise","simultaneous","bonferroni"))
    expect_identical(z$settings$stochastic.family.size,if(mode=="fixed") 2L else 4L)
    family <- z$settings$stochastic.family.size
    tails <- 99*.05/c(1,1,family)
    expect_equal(z$resolution$nominal_tail_draws,tails)
    expect_equal(z$resolution$order_index,ceiling(99-tails))
    expect_identical(z$resolution$resolution_limited,tails<1)
    for (v in z$intervals) {
      expect_equal(v[2L,,1L],v[4L,,1L])
      if (cal=="symmetric-sd") expect_equal(rowMeans(v[,,1L]),z$center,tolerance=1e-13)
    }
    literal <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid",NULL,"pmzsd")
    expect_identical(literal$plot.calibration,"normal-sd")
    expect_error(.np_udist_nn_empirical_envelope(literal,g,.05,99L,"pointwise"),"10th and 90th")
    expect_error(.np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid",cal,"pmzsd"),
                 "orthant-envelope")
  }
})

test_that("directional beta NN fitted CDF faces retain population uncertainty", {
  d <- data.frame(y=seq(.05,.91,length.out=101L)^1.2)
  for (bw in c("adaptive_nn","generalized_nn")) {
    b <- npudistbw(dat=d,bws=15L,ckertype="beta",ckerbound="range",bwtype=bw,bandwidth.compute=FALSE)
    state <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid","asymmetric-sd","all")
    expect_false(state$known)
    expect_equal(state$bounds,c(b$ckerlb,b$ckerub))
    grid <- data.frame(y=rev(state$bounds))
    z <- .np_udist_nn_empirical_envelope(state,grid,.05,99L,c("pointwise","simultaneous","bonferroni"))
    expect_identical(z$settings$draws,0L)
    expect_null(z$settings$raw.critical)
    expect_length(z$settings$structural.endpoints,0L)
    expect_equal(z$settings$stochastic.family.size,2L)
    for(v in z$intervals) expect_true(all(v[,2,1]>v[,1,1]))
  }
})
