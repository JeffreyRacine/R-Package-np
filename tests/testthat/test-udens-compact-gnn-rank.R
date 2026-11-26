test_that("compact generalized density Gaussian bands keep the fitted pairs center and rank", {
  set.seed(734L)
  d <- data.frame(x=rgamma(128L,3))
  g <- data.frame(x=c(.83,1.74,2.69,3.76))
  for (kernel in c("epanechnikov","uniform")) {
    b <- npudensbw(dat=d,bwtype="generalized_nn",ckertype=kernel,bws=24,
                   bandwidth.compute=FALSE)
    s <- .np_udens_nn_gaussian_prepare(b,d)
    result <- function(s, grid, band) .np_with_seed(62L,
      .np_udens_nn_pairs_public(s,grid,.05,99L,band)$inference)
    all <- result(s,g,"all")
    point <- result(s,g,"pointwise")
    expect_equal(point$settings$draws,0L)
    expect_equal(all$settings$draws,99L)
    expect_equal(all$settings$rank.span,5)
    for (field in c("center","original.center","se"))
      expect_identical(point[[field]],all[[field]])
    expect_identical(point$bands$pointwise,all$bands$pointwise)
    pairs <- .np_udens_nn_pairs_prepare(b,d,"bootstrap","inid","bias-corrected","symmetric-sd")
    expect_identical(all$center,result(pairs,g,"pointwise")$center)
    reverse <- result(s,g[4:1,,drop=FALSE],"all")
    expect_equal(reverse$bands$simultaneous[4:1,,1],all$bands$simultaneous[,,1],tolerance=1e-12)
    twice <- result(s,g[c(1:4,2),,drop=FALSE],"all")
    expect_equal(twice$bands$bonferroni[1:4,,1],all$bands$bonferroni[,,1],tolerance=1e-12)
    expect_equal(twice$bands$simultaneous[5,,1],twice$bands$simultaneous[2,,1])
    expect_true(all(all$se>0))
  }
})
test_that("a rank boundary tied across donors gives a recoverable diagnostic", {
  d <- data.frame(x=c(-17:-1,1:17))
  b <- npudensbw(dat=d,bwtype="generalized_nn",ckertype="uniform",bws=7,
                 bandwidth.compute=FALSE)
  s <- .np_udens_nn_gaussian_prepare(b,d)
  expect_error(.np_with_seed(62L,.np_udens_nn_pairs_public(s,data.frame(x=0),.05,99L,"all")),
               "tied distance")
  expect_true(is.finite(.np_with_seed(62L,
    .np_udens_nn_pairs_public(s,data.frame(x=.11),.05,99L,"all")$inference$center)))
})
