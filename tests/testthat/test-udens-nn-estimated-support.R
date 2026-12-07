test_that("sample-range beta density keeps support uncertainty at observed extrema", {
  x <- sort(c(-2, -.2, .1, .4, .8, 1.1, 1.7, 2.5, 3.2))
  a <- .np_udens_empirical_spacing(x, c(min(x), .4, max(x)), .05, 3L)
  expect_identical(a$point[c(1,3),1L], c(0,0))
  expect_true(all(a$point[,2L] > a$point[,1L]))
  expect_true(all(a$joint[,2L] >= a$point[,2L]))
  b <- .np_udens_empirical_spacing(10+3*x, 10+3*c(min(x),.4,max(x)), .05, 3L)
  expect_equal(a$point, 3*b$point)
  expect_error(.np_udens_empirical_spacing(x, 4, .05, 1L), "observed range")
})

test_that("sample-range beta nearest density only admits the verified pairs law", {
  d <- data.frame(x=3+4*plogis(seq(-2,2,length.out=80)))
  for (type in c("generalized_nn","adaptive_nn")) {
    b <- npudensbw(dat=d,bwtype=type,bws=16L,bandwidth.compute=FALSE,
                   ckertype="beta",ckerbound="range")
    a <- list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",
              interval="reference-pairs",bootstrap="inid",band="all",output="data",
              bias.control=np_udens_bias_control("nearest-pairs"),
              neval=8L,xtrim=0,B=79L,random.seed=31L)
    out <- suppressWarnings(do.call(plot,a))
    f <- as.data.frame(out,panel=1L,target=1L,band="pointwise")
    expect_true(all(f$lower[c(1,nrow(f))]<=0))
    expect_true(all(f$upper[c(1,nrow(f))]>f$lower[c(1,nrow(f))]))
    expect_equal(f$estimate,fitted(npudens(bws=b,tdat=d,edat=data.frame(x=f$eval_1))))
    expect_true(all(vapply(out$inference[[1L]]$components,function(z)
      identical(z$interval,"reference-pairs"),logical(1))))
    for (interval in c("symmetric-sd", "asymmetric-sd")) {
      a$interval <- interval
      sd.result <- suppressWarnings(do.call(plot,a))
      for (scope in c("pointwise","simultaneous","bonferroni")) {
        v <- as.data.frame(sd.result,panel=1L,target=1L,band=scope)
        expect_equal(v$estimate, f$estimate)
        expect_equal(v$bias_corrected, f$bias_corrected)
        expect_true(all(v$lower[c(1L,nrow(v))] <= 0))
        expect_true(all(v$lower <= v$bias_corrected & v$bias_corrected <= v$upper))
        if (interval == "symmetric-sd")
          expect_equal(v$upper-v$bias_corrected, v$bias_corrected-v$lower)
      }
    }
    low <- npudensbw(dat=d,bwtype=type,bws=5L,bandwidth.compute=FALSE,
                     ckertype="beta",ckerbound="range")
    expect_error(do.call(plot,modifyList(a,list(x=low))), "count above five")
    a$interval <- "reference-pairs"; a$xtrim <- -.1
    expect_error(do.call(plot,a),"Evaluation data violate .*ckerbound.* bounds")
  }
})
