test_that("central adaptive density normal intervals use the actual requested scale", {
  i <- seq_len(80L)
  d <- data.frame(x=sin(.73*i)+.012*i)
  bw <- function(kernel,type="adaptive_nn") npudensbw(dat=d,bws=17L,bwtype=type,
                      ckertype=kernel,bandwidth.compute=FALSE)
  run <- function(b,law="inid",trim=.1,interval="normal-sd") {
    a <- list(x=b,xdat=d,center="bias-corrected",neval=5L,xtrim=trim,output="data",
              interval=interval,band="pointwise",random.seed=337L)
    if(law=="inid") a <- c(a,list(errors="bootstrap",bootstrap="inid",B=199L,
                                   bias.control=np_udens_bias_control("nearest-pairs")))
    else a <- c(a,list(errors="asymptotic",bias.control=np_udens_bias_control("pilot-range")))
    do.call(plot,a)
  }
  for(kernel in c("uniform","gaussian")) for(law in if(kernel=="uniform")c("inid","gaussian")else "inid"){
    b <- bw(kernel)
    z <- run(b,law)
    v <- as.data.frame(z,target=1L,panel=1L)
    other <- as.data.frame(suppressWarnings(run(b,law,interval="symmetric-sd")),target=1L,panel=1L)
    expect_equal(v$std_error,other$std_error,tolerance=1e-12)
    expect_equal(v$bias_corrected,other$bias_corrected,tolerance=1e-12)
    expect_equal(v$lower,v$bias_corrected-qnorm(.975)*v$std_error,tolerance=1e-12)
    expect_equal(v$upper,v$bias_corrected+qnorm(.975)*v$std_error,tolerance=1e-12)
    expect_identical(z$inference[[1L]]$components$pointwise$interval,"normal-sd")
    expect_error(run(b,law,.05),"sample deciles")
  }
  expect_error(run(bw("epanechnikov")),"nearest-pairs density requires")
  expect_error(run(bw("gaussian","generalized_nn")),"nearest-pairs density requires")
  expect_error(run(bw("gaussian"),"gaussian"),"pilot-range requires")
})

test_that("adaptive uniform density uses the complete deletion SD on declared support", {
  x <- data.frame(t = (seq_len(80L) + sin(seq_len(80L)) / 2) / 82)
  bw <- function(lo, hi, type = "adaptive_nn", mode = "fixed", kernel = "uniform", k = 17L) {
    args <- list(dat = x, bws = k, bwtype = type, ckertype = kernel,
                 ckerbound = mode, bandwidth.compute = FALSE)
    if (mode == "fixed") {
      args$ckerlb <- lo
      args$ckerub <- hi
    }
    do.call(npudensbw, args)
  }
  draw <- function(b, interval = "normal-sd", xtrim = .1) {
    # The core fit reports its finite-bound ANN SE separately from the plot's deletion SD.
    withCallingHandlers(
      as.data.frame(plot(b, xdat = x, errors = "asymptotic", center = "bias-corrected",
                         bias.control = np_udens_bias_control("pilot-range"),
                         band = "pointwise", interval = interval, random.seed = 602L,
                         neval = 7L, xtrim = xtrim, output = "data")),
      warning = function(w) {
        if (grepl("ANN uncertainty with finite kernel bounds is not yet implemented",
                  conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
      }
    )
  }
  for (bounds in list(c(0, 1), c(0, Inf), c(-Inf, 1))) {
    b <- bw(bounds[1L], bounds[2L])
    normal <- draw(b)
    calibrated <- draw(b, "symmetric-sd")
    expect_identical(normal$bias_corrected, calibrated$bias_corrected)
    expect_identical(normal$std_error, calibrated$std_error)
    expect_equal(normal$lower, normal$bias_corrected - qnorm(.975) * normal$std_error)
    expect_equal(normal$upper, normal$bias_corrected + qnorm(.975) * normal$std_error)
  }
  expect_error(draw(bw(0, 1), xtrim = 0), "sample deciles")
  expect_error(draw(bw(0, 1, mode = "range")), "pilot-range requires")
  expect_error(draw(bw(0, 1, type = "generalized_nn")), "pilot-range requires")
  expect_error(draw(bw(0, 1, kernel = "epanechnikov")), "pilot-range requires")
  expect_error(draw(bw(0, 1, k = 79L)), "cannot be retained after deleting")
})
