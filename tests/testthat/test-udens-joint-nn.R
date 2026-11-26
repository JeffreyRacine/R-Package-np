test_that("joint NN density bands preserve the fitted level and physical support", {
  d <- data.frame(x=seq(.01,.99,length.out=82),z=plogis(sin(1:82)+cos((1:82)/7)))
  g <- d[c(3,25,41),]
  for (type in c("generalized_nn","adaptive_nn")) for (kernel in c("gaussian","beta")) {
    minimum <- if (kernel=="beta") 10L else 6L
    opt <- list(dat=d,bws=c(18L,20L),bwtype=type,bandwidth.compute=FALSE,ckertype=kernel)
    if (kernel=="beta") {
      opt$ckerbound <- "fixed"; opt$ckerlb <- c(0,0); opt$ckerub <- c(1,1)
    }
    fit <- do.call(npudensbw,opt)
    state <- .np_udens_joint_nn_prepare(fit,d,"bias-corrected","bootstrap","inid","pairs-percentile","all")
    z <- .np_with_seed(723L,.np_udens_joint_nn_inference(state,g,.05,79L,c("pointwise","simultaneous","bonferroni")))
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=fit,tdat=d,edat=g))),tolerance=1e-8)
    expect_true(all(z$intervals$simultaneous[,1L,1L]<=z$intervals$pointwise[,1L,1L]))
    expect_error(.np_udens_joint_nn_prepare(fit,d,"bias-corrected","bootstrap","inid","symmetric-sd","pmzsd"),"paired SD bands")
    opt$bws <- c(minimum-1L,20L)
    small <- do.call(npudensbw,opt)
    expect_error(.np_udens_joint_nn_prepare(small,d,"bias-corrected","bootstrap","inid","pairs-percentile","all"),"count above")
    opt$bws[1L] <- minimum
    edge <- .np_udens_joint_nn_prepare(do.call(npudensbw,opt),d,"bias-corrected","bootstrap","inid","pairs-percentile","all")
    degenerate <- function(first,last) matrix(c(nrow(d),rep(0L,nrow(d)-1L)),ncol=1L)
    plan <- .np_udist_joint_nn_plan(edge,d[1,,drop=FALSE])
    expect_error(.np_udist_joint_nn_check_draw(edge,plan,degenerate)(1L,1L),"zero literal")
  }
})
