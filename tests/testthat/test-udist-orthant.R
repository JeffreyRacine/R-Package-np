test_that("orthant counts preserve empty cells, declared bounds and level order", {
  x <- data.frame(o=ordered(rep(1:3,each=15)),v=seq(.011,.983,length.out=45))
  b <- npudistbw(dat=x,bws=c(.21,.3),bandwidth.compute=FALSE,
                 ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1)
  g <- expand.grid(o=ordered(1:3,levels=1:3),v=c(0,.26,.83,1),KEEP.OUT.ATTRS=FALSE)
  state <- .np_udist_orthant_prepare(b,x,"bias-corrected","bootstrap","inid","pairs-percentile")
  old <- .np_with_seed(427L,.np_udist_orthant_inference(state,g,.05,99L,c("pointwise","simultaneous","bonferroni")))
  edges <- g$v==0 | (g$v==1 & as.integer(g$o)==3L)
  expect_identical(old$center[edges],as.numeric(g$v[edges]==1))
  expect_identical(old$se[edges],rep(0,sum(edges)))
  counts <- vapply(seq_len(nrow(g)),function(j)sum(x$o<=g$o[j] & x$v<=g$v[j]),integer(1))
  cp <- t(vapply(counts,function(k)binom.test(k,nrow(x))$conf.int,numeric(2)))
  pt <- old$intervals$pointwise[,,1L]
  expect_true(all(pt[!edges,1L]<=cp[!edges,1L]+1e-14 & pt[!edges,2L]>=cp[!edges,2L]-1e-14))
  expect_equal(old$intervals$simultaneous[edges,1L,1L],old$center[edges])
  bad <- g; bad$o <- ordered(bad$o,levels=3:1)
  expect_error(.np_udist_orthant_inference(state,bad,.05,99L,"pointwise"),"invalid orthant")
  expect_error(.np_udist_orthant_prepare(b,x,"bias-corrected","bootstrap","geom","pairs-percentile"),"iid percentile")
})
