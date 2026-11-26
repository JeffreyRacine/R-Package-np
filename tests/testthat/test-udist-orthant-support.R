test_that("a structural CDF face uses the declared product support", {
  u <- (seq_len(90L)-.5)/90
  x <- data.frame(a=u, group=ordered(rep(1:3,30)), b=2+u^2)
  make <- function(kernel, upper, mode="fixed") {
    args <- list(dat=x,bws=c(.15,.2,.18),bandwidth.compute=FALSE,
                 ckertype=kernel,ckerbound=mode)
    if (mode=="fixed") {
      args$ckerlb <- c(0,1); args$ckerub <- upper
    }
    do.call(npudistbw,args)
  }
  g <- x[c(1,39,41,90),]
  g$a <- c(0,.5,1,1); g$b <- c(2.5,2.6,3.1,4)
  g$group[4L] <- tail(levels(x$group),1L)
  for (kernel in c("gaussian","uniform","epanechnikov")) {
    b <- make(kernel,c(1,4))
    for (law in c("gaussian","inid")) {
      p <- .np_udist_orthant_prepare(b,x,"bias-corrected",
        if(law=="gaussian") "asymptotic" else "bootstrap",law,
        if(law=="gaussian") "default" else "pairs-percentile")
      out <- .np_with_seed(601L,.np_udist_orthant_inference(p,g,.05,199L,
        c("pointwise","simultaneous","bonferroni")))
      expect_identical(out$settings$structural.endpoints,c(1L,4L))
      expect_equal(out$center[c(1L,4L)],c(0,1))
      expect_gt(diff(out$intervals$simultaneous[3L,,1L]),0)
      bad <- g; bad$a[1L] <- -.1
      expect_error(.np_udist_orthant_inference(p,bad,.05,199L,"pointwise"),"declared support")
    }
    half <- .np_udist_orthant_prepare(make(kernel,c(1,Inf)),x,"bias-corrected","bootstrap","inid","pairs-percentile")
    out <- .np_with_seed(601L,.np_udist_orthant_inference(half,g,.05,199L,"pointwise"))
    expect_identical(out$settings$structural.endpoints,1L)
    ranged <- .np_udist_orthant_prepare(make(kernel,NULL,"range"),x,"bias-corrected","bootstrap","inid","pairs-percentile")
    ep <- x[c(1,nrow(x)),]
    fit <- .np_with_seed(601L,.np_udist_orthant_inference(ranged,ep,.05,199L,"pointwise"))
    expect_length(fit$settings$structural.endpoints,0)
    expect_true(all(fit$intervals$pointwise[,2L,1L]>fit$intervals$pointwise[,1L,1L]))
  }
})

test_that("estimated beta bounds retain uncertainty at observed multivariate extrema", {
  u <- (seq_len(92) - .5)/92
  d <- data.frame(x=-3+4*u, y=20+8*u^2, o=ordered(rep(1:2,46)))
  b <- npudistbw(dat=d,bws=c(.18,.25,.1),ckertype="beta",ckerbound="range",bandwidth.compute=FALSE)
  state <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid","pairs-percentile")
  g <- d[c(1L,45L,92L),]
  fit <- .np_with_seed(712L,.np_udist_orthant_inference(state,g,.05,199L,"pointwise"))
  expect_false(state$known)
  expect_length(fit$settings$structural.endpoints,0L)
  expect_equal(fit$original,as.numeric(fitted(npudist(bws=b,tdat=d,edat=g))),tolerance=5e-8)
  expect_true(all(fit$intervals$pointwise[,2L,1L] > fit$intervals$pointwise[,1L,1L]))
})
