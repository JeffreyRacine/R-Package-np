test_that("interior CDF pairs preserve each known Gaussian predictor support", {
  i <- seq_len(85L)
  d <- data.frame(x=(i-.5)/85,y=cos(i*.31)+.3*sin(i*.7))
  specs <- list(list(),list(cxkerbound="fixed",cxkerlb=0,cxkerub=1),
    list(cxkerbound="fixed",cxkerlb=0,cxkerub=Inf),
    list(cxkerbound="fixed",cxkerlb=-Inf,cxkerub=1))
  fit <- function(spec) do.call(npcdistbw,c(list(formula=y~x,data=d,
                                                  bws=c(.37,.15),bandwidth.compute=FALSE),spec))
  call <- function(b,...) suppressWarnings(plot(b,errors="bootstrap",bootstrap="inid",
    interval="reference-pairs",band="simultaneous",center="bias-corrected",
    bias.control=np_conditional_bias_control("smoothed-variance"),random.seed=552L,B=95L,
    neval=5L,xtrim=.1,ytrim=.1,output="data",...))
  first <- call(fit(specs[[1L]]))
  ref <- as.data.frame(first)
  for (spec in specs[-1L]) {
    b <- fit(spec);pd <- call(b);v <- as.data.frame(pd)
    expect_identical(v[c("bias_corrected","std_error","lower","upper")],
                     ref[c("bias_corrected","std_error","lower","upper")])
    expect_identical(pd$inference[[1L]]$calibration_details$critical_components,
                     first$inference[[1L]]$calibration_details$critical_components)
    native <- fitted(npcdist(bws=b,txdat=d["x"],tydat=d["y"],exdat=data.frame(x=v$eval_1),eydat=data.frame(y=v$eval_2)))
    expect_equal(v$estimate,native,tolerance=5e-8)
  }
  expect_error(call(fit(list(cxkerbound="range"))),"known fixed support")
  expect_error(call(fit(list(cxkertype="uniform"))),"Gaussian2")
  b <- fit(specs[[2L]])
  expect_error(.np_conditional_smooth_cdf(b,d["x"],d["y"],data.frame(x=0),data.frame(y=0),.05,95L),
               "interior")
})
