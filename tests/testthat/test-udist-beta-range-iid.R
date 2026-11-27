test_that("estimated beta NN support faces retain population uncertainty under independent sampling", {
  d <- data.frame(x=seq(.03,.93,length.out=93L)^1.2+3)
  for (type in c("generalized_nn","adaptive_nn")) {
    b <- npudistbw(dat=d,bws=12L,bwtype=type,ckertype="beta",ckerbound="range",
                   bandwidth.compute=FALSE)
    grid <- data.frame(x=c(b$ckerlb,d$x[70],d$x[70],b$ckerub))
    original <- as.numeric(fitted(npudist(bws=b,tdat=d,edat=grid)))
    for (cal in c("pairs-percentile","symmetric-sd","tail-envelope","gaussian")) {
      normal <- identical(cal,"gaussian")
      st <- .np_udist_orthant_prepare(b,d,"bias-corrected",if(normal) "asymptotic" else "bootstrap",
        if(normal) NULL else "inid",if(normal) NULL else cal,"all")
      z <- .np_with_seed(846L,.np_udist_nn_empirical_envelope(st,grid,.05,79L,
        c("pointwise","simultaneous","bonferroni")))
      expect_equal(z$original.center,original,tolerance=1e-12)
      expect_equal(z$center[c(1L,4L)],c(0,1))
      expect_identical(z$settings$stochastic.family.size,3L)
      for (v in z$intervals) {
        expect_equal(v[2L,,1L],v[3L,,1L])
        expect_gt(v[1L,2L,1L],0)
        expect_lt(v[4L,1L,1L],1)
      }
    }
  }
})

