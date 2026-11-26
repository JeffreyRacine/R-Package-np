test_that("bounded Gaussian NN density deletes each original observation at the fitted rank", {
  d <- data.frame(x=3+6*((seq_len(48L)*17L)%%49L)/49)
  g <- data.frame(x=c(3,4.8,6.1,9))
  for (type in c("generalized_nn","adaptive_nn")) for (kernel in c("gaussian","epanechnikov")) {
    b <- npudensbw(dat=d,bws=9L,bandwidth.compute=FALSE,bwtype=type,ckertype=kernel,
                   ckerbound="fixed",ckerlb=3,ckerub=9)
    state <- .np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
    z <- .np_udens_nn_pairs_public(state,g,.05,29L,"pointwise")$inference
    plan <- list(sorted=sort(d$x),order=order(d$x),grid=g$x,rank=9L,kernel=kernel,
                 ann=type=="adaptive_nn",bounds=c(3,9),two.scale=TRUE)
    count <- rep.int(1L,nrow(d))
    leave <- vapply(seq_len(nrow(d)),function(i) {
      v <- count
      v[i] <- 0L
      .np_udens_nn_two_scale(plan,v)
    },numeric(nrow(g)))
    reference <- sqrt((nrow(d)-1)/nrow(d)*rowSums((leave-rowMeans(leave))^2))
    expect_equal(z$se,reference,tolerance=2e-11)
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=b,tdat=d,edat=g))),tolerance=2e-11)
    expect_equal(z$settings$draws,0)
    expect_error(.np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),"pilot-range")
  }
})
