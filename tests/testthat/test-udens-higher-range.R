test_that("higher order density donors lie within stationary-point bounds", {
  for (k in c("gaussian","epanechnikov")) for (p in c(4L,6L,8L)) {
    co <- if(k=="gaussian")switch(as.character(p),"4"=c(1.5,-.5),"6"=c(1.875,-1.25,.125),"8"=c(2.1875,-2.1875,.4375,-.02083333333)) else {
      a <- switch(as.character(p),"4"=c(1.875,-.875),"6"=c(2.734375,-3.28125,.721875),"8"=c(3.5888671875,-7.8955078125,4.1056640625,-.5865234375))
      c(a,0)-c(0,a)/5
    }
    dc <- seq_along(co[-1L])*co[-1L]
    r <- polyroot(if(k=="gaussian") c(dc,0)-co/2 else dc)
    val <- Re(r[abs(Im(r))<1e-10 & Re(r)>0])
    if(k=="epanechnikov") val <- val[val<5]
    u <- c(0,val); v <- vapply(u,function(t)sum(co*t^(seq_along(co)-1L)),numeric(1L))
    known <- range(0,v*(if(k=="gaussian") dnorm(sqrt(u)) else .75/sqrt(5)))
    b <- .np_udens_signed_range(k,p)
    expect_lte(b[1L],known[1L]); expect_gte(b[2L],known[2L])
    expect_lt(max(abs(b-known)),2e-8)
  }
})
test_that("pilot-range keeps normal-sd distinct from its symmetric Gaussian hull", {
  d <- data.frame(x=seq(-1.5,2,length.out=57L))
  bw <- npudensbw(dat=d,bws=.38,ckerorder=4L,bandwidth.compute=FALSE)
  state <- .np_udens_range_prepare(bw,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
  set.seed(116);before <- .Random.seed
  r <- .np_udens_range_inference(state,d[c(2,30,57),,drop=FALSE],.05,99L,"pointwise")
  expect_identical(r$settings$draws,0L);expect_identical(.Random.seed,before)
  v <- r$bands$pointwise[,,1L];expect_equal(unname(rowMeans(v)),r$center,tolerance=1e-13)
  expect_error(.np_udens_range_prepare(bw,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),"pilot-range")
  expect_error(.np_udens_range_prepare(bw,d,"bias-corrected","bootstrap","geom","pairs-percentile","pointwise"),"pilot-range")
})
