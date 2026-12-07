test_that("uniform generalized-NN pairs preserve strict support and explicit undefined draws", {
  plan <- list(sorted=c(0,1,2,4,5,7),order=1:6,grid=c(1,3),rank=3L)
  expect_equal(.np_udens_uniform_nn_value(plan,rep(1L,6L),corrected=FALSE),c(.5/6,.5*2/12))
  expect_equal(.np_udens_uniform_nn_value(plan,rep(1L,6L)),c(9/48,2*(9-15/4)/96))
  expect_error(.np_udens_uniform_nn_value(plan,c(0L,3L,1L,1L,0L,1L)),"zero or nonfinite")
  expect_error(.np_marginal_nn_workspace(100000L,2500L,9999L),"workspace exceeds")
})

test_that("uniform generalized-NN density returns finite nested percentile bands", {
  d <- data.frame(x=sin(1:75))
  b <- npudensbw(dat=d,bws=18,bwtype="generalized_nn",ckertype="uniform",bandwidth.compute=FALSE)
  arg <- list(x=b,xdat=d,output="data",errors="bootstrap",center="bias-corrected",
              bias.control=np_udens_bias_control("nearest-pairs"),interval="reference-pairs",
              bootstrap="inid",band="all",neval=7L,xtrim=.05,B=99L,random.seed=72L)
  set.seed(421L); before <- .Random.seed
  a <- suppressWarnings(do.call(plot,arg));expect_identical(.Random.seed,before)
  expect_identical(a$inference[[1L]]$components$simultaneous$interval,"reference-pairs")
  v <- lapply(c("pointwise","simultaneous","bonferroni"),
              function(s)as.data.frame(a,panel=1L,target=1L,band=s))
  expect_true(all(v[[3]]$lower <= v[[2]]$lower & v[[2]]$lower <= v[[1]]$lower &
                  v[[1]]$upper <= v[[2]]$upper & v[[2]]$upper <= v[[3]]$upper))
  arg$boot.control <- np_boot_control(nonfixed="frozen")
  expect_error(do.call(plot,arg),"exact resampled")
  expect_identical(.Random.seed,before)
})

