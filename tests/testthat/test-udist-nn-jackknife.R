test_that("selected-rank jackknife is the literal deletion with original observation order", {
  x <- c(.53,.25,.66,.11,.78,.9,.37)
  d <- length(x)
  for (ann in c(FALSE,TRUE)) for (ker in c("beta","gaussian","epanechnikov","uniform")) {
    plan <- list(grid=c(.15,.65,.89),sorted=sort(x),order=order(x),rank=3L,ann=ann,kernel=ker,
                 bounds=if(ker=="beta") c(0,1))
    a <- .np_udist_nn_jackknife(plan)
    leave <- vapply(seq_len(d),function(i) {
      o <- x[-i]; p <- plan;p$sorted <- sort(o);p$order <- order(o)
      .np_udist_nn_pairs_value(p,rep.int(1L,d-1L),observed=TRUE)
    },numeric(3L))
    expect_equal(a,-sqrt((d-1)/d)*(leave-rowMeans(leave)),tolerance=5e-12)
  }
  plan$ann <- TRUE;plan$rank <- d-1L
  expect_error(.np_udist_nn_jackknife(plan),"cannot be retained")
})
test_that("symmetric CDF process retains exact endpoint and normal-SD semantics", {
  d <- data.frame(x=seq(.02,.99,length.out=65)^1.3)
  b <- npudistbw(dat=d,bws=8,bwtype="generalized_nn",ckertype="beta",
                 ckerbound="fixed",ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
  st <- .np_udist_plot_prepare(np_udist_bias_control("nearest-jackknife"),b,d,
                               "bias-corrected","asymptotic","inid","all",NULL,FALSE,NULL)
  set.seed(537);before <- .Random.seed
  z <- .np_udist_nn_symmetric(st,data.frame(x=c(0,1)),.05,99L,"simultaneous",FALSE)
  expect_identical(z$settings$draws,0L);expect_identical(.Random.seed,before)
  expect_equal(unname(z$intervals$simultaneous[,,1L]),cbind(c(0,1),c(0,1)))
  z <- .np_udist_nn_symmetric(st,data.frame(x=c(.45,.45)),.05,99L,"pointwise",FALSE)
  expect_identical(z$settings$draws,0L);expect_identical(z$settings$stochastic.family.size,1L)
  expect_identical(.Random.seed,before)
  h <- z$intervals$pointwise[,,1L];expect_equal(unname(rowMeans(h)),z$center)
  expect_error(.np_udist_plot_prepare(np_udist_bias_control("nearest-jackknife"),b,d,
    "bias-corrected","asymptotic","inid","pmzsd",NULL,FALSE,NULL),"radial pointwise")
})

