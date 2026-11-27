test_that("fixed scalar CDF SD envelopes respect empirical and known support", {
  x <- data.frame(x=seq(.12,.87,length.out=72L)^1.3)
  for (mode in c("fixed","range")) {
    args <- list(dat=x,bws=.09,bandwidth.compute=FALSE,ckertype="epanechnikov",ckerorder=4L,ckerbound=mode)
    if (mode=="fixed") args <- c(args,list(ckerlb=0,ckerub=1))
    b <- do.call(npudistbw,args)
    grid <- data.frame(x=c(b$ckerlb,.3,.3,.7,b$ckerub))
    for (method in c("asymptotic","bootstrap")) {
      cal <- if (method=="bootstrap") "symmetric-sd"
      st <- .np_udist_orthant_prepare(b,x,"bias-corrected",method,"inid",cal)
      set.seed(341L)
      out <- .np_udist_orthant_inference(st,grid,.05,99L,c("pointwise","simultaneous","bonferroni"))
      j <- out$intervals$simultaneous[,,1L]
      expect_equal(rowMeans(j),out$center,tolerance=1e-13)
      expect_identical(j[2L,],j[3L,])
      expect_equal(out$settings$stochastic.family.size,if(mode=="fixed")2L else 4L)
      expect_identical(j[1L,1L]==j[1L,2L],mode=="fixed")
      each <- !seq_len(nrow(grid)) %in% out$settings$structural.endpoints
      limits <- .np_udist_dkw_limits(findInterval(grid$x,x$x),nrow(x),.05)
      expect_true(all(j[each,1L]<=limits[each,1L]+1e-14 & j[each,2L]>=limits[each,2L]-1e-14))
      if(method=="asymptotic"){
        seed <- .Random.seed
        pw <- .np_udist_orthant_inference(st,grid,.05,99L,"pointwise")
        expect_identical(seed,.Random.seed)
        expect_identical(pw$settings$draws,0L)
      }
    }
  }
})
