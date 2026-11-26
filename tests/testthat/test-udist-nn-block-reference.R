test_that("block pairs recompute NN radii in original time order across waves", {
  n <- 56L
  x <- sin(seq_len(n)*1.7)+seq_len(n)/500
  p <- list(sorted=sort(x), order=order(x), kernel="gaussian", rank=12L, ann=FALSE,
            bounds=NULL, grid=c(-.5,.2,.6))
  B <- 75L
  for (law in c("fixed","geom")) {
    make <- function() .np_block_counts_drawer(n,B,4L,law)
    expected <- .np_with_seed(937L,{
      counts <- make()(1L,B)
      vapply(seq_len(B),function(i) .np_udist_nn_pairs_value(p,counts[,i]),numeric(3L))
    })
    result <- .np_with_seed(937L,.np_marginal_nn_pairs_draws(p,B,list(wave=32L),
                                                             block.draw=make()))
    expect_equal(result,expected,tolerance=1e-12)
  }
})
test_that("all known NN endpoints consume zero draws under both block laws", {
  d <- data.frame(x=seq(4.02,5.96,length.out=59L))
  for (type in c("generalized_nn","adaptive_nn")) {
    b <- npudistbw(dat=d,bws=12L,bwtype=type,ckertype="beta",bandwidth.compute=FALSE,
                   ckerbound="fixed",ckerlb=4,ckerub=6)
    for (law in c("fixed","geom")) {
      st <- .np_udist_plot_prepare(np_udist_bias_control("block-reference"),b,d,
        "bias-corrected","bootstrap",law,"all",4L,FALSE,"pairs-percentile")
      set.seed(615L); before <- .Random.seed
      a <- .np_udist_block_reference(st,data.frame(x=c(4,6)),.05,99L,
                                     c("pointwise","simultaneous","bonferroni"))
      expect_identical(before,.Random.seed)
      expect_identical(a$settings$draws,0L)
      expect_identical(a$center,c(0,1))
      for (v in a$intervals) expect_equal(unname(v[,,1L]),cbind(c(0,1),c(0,1)))
      expect_error(.np_udist_block_reference(st,data.frame(x=6.1),.05,99L,"pointwise"),
                   "invalid nearest-neighbour")
    }
  }
})
