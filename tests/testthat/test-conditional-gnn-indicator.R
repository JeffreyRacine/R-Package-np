test_that("the generalized CDF indicator uses atomic observations and permutation-invariant boundary ties", {
  x <- c(-3,-2,-1,1,2,3,5); y <- c(.1,.6,.2,.7,.4,.9,.3)
  gx <- c(0, 2); gy <- c(0,.5,1)
  plan <- list(x=x,y=y,gx=gx,gy=gy,rank=c(3L,3L),
               index=as.matrix(expand.grid(seq_along(gx),seq_along(gy))),edge.index=c(1L,2L,5L,6L))
  a <- .np_conditional_indicator_prepare(plan)
  b <- plan; ii <- c(5,4,3,6,1,2,7); b$x <- x[ii]; b$y <- y[ii]
  z <- .np_conditional_indicator_prepare(b)
  for(j in 1:2){
    expect_equal(a[[j]]$level,z[[j]]$level,tolerance=1e-13)
    expect_equal(a[[j]]$se,z[[j]]$se,tolerance=1e-13)
    expect_equal(a[[j]]$gap,z[[j]]$gap,tolerance=1e-13)
    expect_setequal(a[[j]]$ids,ii[z[[j]]$ids])
    expect_equal(a[[j]]$standardized,z[[j]]$standardized[,match(a[[j]]$ids,ii[z[[j]]$ids]),drop=FALSE],tolerance=1e-13)
  }
  # The two equally distant outer observations both contribute at X=2.
  expect_equal(sort(abs(x[a[[2]]$ids]-2)),c(0,1,1,3,3))
})
test_that("known conditional CDF boundaries consume no pairs draws and preserve both sorts of probability endpoint",{
  n <- 87L
  d <- data.frame(x=seq(-2,1,length.out=n),y=((seq_len(n)*37L) %% 89L)/89)
  b <- npcdistbw(y~x,data=d,regtype="lc",bwtype="generalized_nn",bws=c(12L,15L),
                 cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1,bandwidth.compute=FALSE)
  g <- data.frame(x=c(.2,-.4,.1),y=c(0,1,0))
  set.seed(907L);seed <- .Random.seed
  a <- .np_conditional_ann_inference(b,d$x,d$y,g,99L,.05,TRUE)
  expect_identical(.Random.seed,seed);expect_identical(a$B,0L)
  expect_equal(a$se,c(0,0,0))
  for(row in a$bands)expect_equal(unname(row),cbind(g$y,g$y))
  expect_error(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,FALSE),"requires")
  expect_error(.np_conditional_ann_admit(b,"asymptotic","inid","default",FALSE,FALSE,FALSE,TRUE),"requires")
  expect_error(.np_conditional_ann_admit(b,"bootstrap","geom","default",FALSE,FALSE,FALSE,TRUE),"requires")
  expect_error(.np_conditional_ann_admit(b,"bootstrap","inid","default",TRUE,FALSE,FALSE,TRUE),"requires")
})
