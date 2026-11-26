test_that("density paired SD tails invert the positive estimation error", {
  draws <- matrix(c(-1,0,1,5, -2,-1,0,1, -1,-.5,0,1),nrow=3L,byrow=TRUE)
  mu <- c(.1,-.3,0)
  local <- cbind(mu,mu)
  actual <- .np_udens_nn_sd_limits(draws,mu,mu,local,.25,"pointwise",TRUE)
  for (i in seq_len(3L)) {
    err <- draws[i,]-mu[i]
    pos <- sqrt(2*mean(pmax(err,0)^2))
    neg <- sqrt(2*mean(pmin(err,0)^2))
    cut <- unname(sort(pmax(err/pos,-err/neg))[3L])
    expect_equal(as.numeric(actual$widths$pointwise[i,,1L]),c(mu[i]-pos*cut,mu[i]+neg*cut))
  }
  expect_error(.np_udens_nn_sd_limits(draws+10,mu,mu,local,.25,"simultaneous",TRUE),"one-sided")
  expect_error(.np_udens_nn_sd_limits(draws*0,mu,mu,local,.25,"simultaneous",FALSE),"variation")
})

test_that("paired density pivot draw resolution counts one upper tail", {
  d <- data.frame(x=seq(.07,.91,length.out=87)^1.15)
  g <- data.frame(x=c(.19,.31,.48,.74))
  for (bounded in c(FALSE,TRUE)) {
    arg <- list(dat=d,bws=13L,bwtype="generalized_nn",ckertype="epanechnikov",bandwidth.compute=FALSE)
    if (bounded) arg <- c(arg,list(ckerbound="fixed",ckerlb=0,ckerub=1))
    b <- do.call(npudensbw,arg)
    state <- .np_udens_nn_pairs_prepare(b,d,"bootstrap","inid","bias-corrected","asymmetric-sd")
    infer <- .np_with_seed(275L,.np_udens_nn_pairs_public(state,g,.05,81L,"all"))$inference
    expect_equal(infer$resolution$nominal_tail_draws,81*.05/c(1,1,4))
    expect_identical(infer$resolution$resolution_limited,rep(FALSE,3))
  }
})

test_that("repeated density targets preserve the Bonferroni family", {
  d <- data.frame(x=.np_with_seed(849L,rbeta(103L,1.2,1.5)))
  g <- data.frame(x=c(.055,.25,.53,.91))
  idx <- c(3L,1:4,rep(2L,12L),1L)
  for (known in c(FALSE,TRUE)) {
    args <- list(dat=d,bws=20L,bwtype="adaptive_nn",ckertype="epanechnikov",bandwidth.compute=FALSE)
    if (known) args <- c(args,list(ckerbound="fixed",ckerlb=0,ckerub=1))
    b <- do.call(npudensbw,args)
    for (method in c("pairs-percentile","asymmetric-sd")) {
      state <- .np_udens_nn_pairs_prepare(b,d,"bootstrap","inid","bias-corrected",method)
      ev <- function(grid) suppressWarnings(.np_with_seed(983L,
        .np_udens_nn_pairs_public(state,grid,.05,199L,"all")$inference))
      original <- ev(g)
      repeated <- ev(g[idx,,drop=FALSE])
      expect_identical(repeated$resolution,original$resolution)
      for (scope in names(original$bands))
        expect_equal(repeated$bands[[scope]][,,1L],original$bands[[scope]][idx,,1L],tolerance=1e-12)
    }
  }
})
