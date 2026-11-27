test_that("joint-density references distinguish known faces and fitted ranges", {
  q <- seq(.02,.98,length.out=104L)
  x <- data.frame(group=ordered(rep(1:2,52L)), value=q)
  prepare <- function(bound, lb=NULL, ub=NULL) {
    args <- list(dat=x,bws=c(.17,.14),bandwidth.compute=FALSE,
                 ckertype="epanechnikov",ckerbound=bound)
    if (!is.null(lb)) args <- c(args,list(ckerlb=lb,ckerub=ub))
    b <- do.call(npudensbw,args)
    .np_udens_profile_prepare(b,x,"bias-corrected","asymptotic",NULL,NULL,"all")
  }
  g <- x[c(1L,52L,104L),]
  half <- prepare("fixed",0,Inf)
  finite <- prepare("fixed",0,1)
  empirical <- prepare("range")
  a <- .np_udens_profile_window(half,g,.05)
  b <- .np_udens_profile_window(finite,g,.05)
  expect_identical(a[1L,1L],0)
  expect_gt(b[1L,1L],0)
  expect_equal(a[2L,],b[2L,])
  fitted <- .np_udens_profile_window(empirical,g,.05)
  empirical$empirical.bounds <- FALSE
  clipped <- .np_udens_profile_window(empirical,g,.05)
  expect_lt(fitted[1L,1L],clipped[1L,1L])
  expect_equal(fitted[,2L],clipped[,2L])
  expect_error(.np_udens_profile_window(finite,transform(g,value=2),.05),"outside the fitted support")
})
