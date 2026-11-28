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

test_that("uniform and sample-selected support retain physical density uncertainty", {
  x <- 3+6*((seq_len(70L)*29L)%%71L)/71
  d <- data.frame(x)
  for (type in c("generalized_nn","adaptive_nn")) for (mode in c("range","upper","lower")) {
    args <- list(dat=d,bws=14L,bandwidth.compute=FALSE,bwtype=type,
                 ckertype="uniform",ckerbound=if(mode=="range")"range" else "fixed")
    if(mode!="range") {
      args$ckerlb <- if (mode=="upper") -Inf else 3
      args$ckerub <- if (mode=="lower") Inf else 9
    }
    b <- do.call(npudensbw,args)
    g <- data.frame(x=sort(unique(c(range(x),median(x),b$ckerlb[is.finite(b$ckerlb)],
                                    b$ckerub[is.finite(b$ckerub)]))))
    state <- .np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
    z <- .np_udens_nn_pairs_public(state,g,.05,49L,"pointwise")$inference
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=b,tdat=d,edat=g))),tolerance=2e-10)
    expect_true(all(is.finite(z$se) & z$se>0))
    expect_true(all(z$bands$pointwise[,2L,1L]>z$bands$pointwise[,1L,1L]))
    expect_identical(z$settings$support.source,if(mode=="range")"fitted sample range"else"declared support")
  }
})

test_that("beta density uses the fitted physical support for full observation deletion", {
  d <- data.frame(x=3+5*plogis(sin(seq_len(57L)*.83)+seq_len(57L)/71))
  for(type in c("adaptive_nn","generalized_nn")) for(mode in c("fixed","range")) {
    args <- list(dat=d,bws=12L,bwtype=type,bandwidth.compute=FALSE,ckertype="beta",ckerbound=mode)
    if(mode=="fixed")args <- c(args,list(ckerlb=3,ckerub=8))
    b <- do.call(npudensbw,args)
    g <- data.frame(x=sort(c(b$ckerlb,min(d$x),median(d$x),max(d$x),b$ckerub)))
    state <- .np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
    z <- .np_udens_nn_pairs_public(state,g,.05,41L,"pointwise")$inference
    plan <- list(sorted=sort(d$x),order=order(d$x),grid=g$x,rank=12L,kernel="beta",
                 ann=type=="adaptive_nn",bounds=c(b$ckerlb,b$ckerub),two.scale=TRUE)
    leave <- vapply(seq_len(nrow(d)),function(i) {
      v <- rep.int(1L,nrow(d));v[i] <- 0L
      .np_udens_nn_two_scale(plan,v)
    },numeric(nrow(g)))
    expect_equal(z$se,sqrt((nrow(d)-1)/nrow(d)*rowSums((leave-rowMeans(leave))^2)),tolerance=2e-10)
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=b,tdat=d,edat=g))),tolerance=2e-10)
    expect_true(all(z$bands$pointwise[,2L,1L]>z$bands$pointwise[,1L,1L]))
    args$bws <- 5L
    expect_error(.np_udens_range_prepare(do.call(npudensbw,args),d,"bias-corrected","asymptotic",
                                         NULL,NULL,"pointwise"),"above five")
  }
})

test_that("whole-line adaptive Gaussian bands use the incumbent paired density center", {
  d <- data.frame(x=seq(-2,2,length.out=83L)^3)
  g <- data.frame(x=c(-1,.123,1.4))
  for (k in c("gaussian","epanechnikov","uniform")) {
    b <- npudensbw(dat=d,bws=14L,bwtype="adaptive_nn",bandwidth.compute=FALSE,ckertype=k)
    state <- .np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
    z <- .np_udens_nn_pairs_public(state,g,.05,99L,"pointwise")$inference
    paired <- list(sorted=sort(d$x),order=order(d$x),grid=g$x,rank=14L,kernel=k,
                   ann=TRUE,bounds=NULL,two.scale=TRUE)
    expect_identical(z$center,.np_udens_nn_two_scale(paired,rep.int(1L,nrow(d))))
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=b,tdat=d,edat=g))),tolerance=1e-11)
    expect_identical(z$settings$support.source,"whole real line")
    expect_true(all(is.finite(z$se) & z$se>0))
    ref <- npudensbw(dat=d,bws=14L,bwtype="generalized_nn",bandwidth.compute=FALSE,ckertype=k)
    if (k=="gaussian") {
      generalized <- .np_udens_range_prepare(ref,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
      expect_false(generalized$ann)
      expect_identical(generalized$plot.law,"gaussian")
      expect_error(.np_udens_range_prepare(ref,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),"pilot-range")
    }
  }
})
