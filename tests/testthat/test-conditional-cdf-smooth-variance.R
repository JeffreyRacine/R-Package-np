test_that("interior conditional CDF normal intervals use their own standard error", {
  set.seed(439L)
  d <- data.frame(x=rnorm(120)); d$y <- sin(d$x)+rnorm(120)
  bw <- npcdistbw(y~x, data=d, bws=c(.42,.53), bandwidth.compute=FALSE)
  opt <- list(x=bw, center="bias-corrected", bias.control=np_conditional_bias_control("smoothed-variance"),
    errors="asymptotic", interval="normal-sd", band="pointwise", xtrim=.1, ytrim=.1, neval=5L, output="data")
  caller <- .Random.seed
  p <- do.call(plot,opt)
  expect_identical(.Random.seed,caller)
  a <- as.data.frame(p,panel=1L,target=1L)
  expect_equal(nrow(a),25L)
  expect_true(all(is.finite(a$std_error) & a$std_error>0))
  expect_equal(a$upper-a$bias_corrected, qnorm(.975)*a$std_error, tolerance=1e-10)
  expect_equal(a$bias_corrected-a$lower, qnorm(.975)*a$std_error, tolerance=1e-10)
  expect_identical(p$inference[[1L]]$correction, "smoothed-variance")
  expect_error(do.call(plot,modifyList(opt,list(ytrim=0))),"deciles")
  expect_error(do.call(plot,modifyList(opt,list(xtrim=0))),"deciles")
  expect_error(do.call(plot,modifyList(opt,list(interval="symmetric-sd",band="simultaneous"))),"pointwise")
  expect_error(do.call(plot,modifyList(opt,list(errors="bootstrap"))),"asymptotic")
  expect_error(do.call(plot,modifyList(opt,list(gaussian.draws=33L))),"without Gaussian draws")
})

test_that("interior conditional CDFs integrate the fitted compact response law", {
  set.seed(192L)
  d <- data.frame(x=runif(120)); d$y <- sin(4*d$x) + rnorm(120)
  for (kernel in c("uniform","epanechnikov")) {
    b <- npcdistbw(y~x, data=d, bws=c(.42,.22), bandwidth.compute=FALSE, cykertype=kernel)
    seed <- .Random.seed
    o <- plot(b,center="bias-corrected",bias.control=np_conditional_bias_control("smoothed-variance"),
              errors="asymptotic",interval="normal-sd",band="pointwise",xtrim=.1,ytrim=.1,neval=5L,output="data")
    f <- as.data.frame(o)
    expect_identical(.Random.seed,seed)
    expect_equal(f$estimate,fitted(npcdist(bws=b, txdat=d["x"], tydat=d["y"],
                 exdat=data.frame(x=f$eval_1),eydat=data.frame(y=f$eval_2))),tolerance=1e-9)
    expect_true(all(f$std_error>0 & is.finite(f$std_error)))
    expect_equal(f$upper-f$bias_corrected,qnorm(.975)*f$std_error,tolerance=1e-10)
  }
})

test_that("beta CDF pointwise scales respect fitted supports and the public estimator", {
  set.seed(123L)
  d <- data.frame(x=runif(110))
  d$y <- plogis(sin(4 * d$x) + rnorm(nrow(d)))
  for (support in c("fixed", "range")) {
    arg <- list(formula=y~x, data=d, bws=c(.1, .18), bandwidth.compute=FALSE,
                cxkerbound="fixed", cxkerlb=0, cxkerub=1,
                cykertype="beta", cykerbound=support)
    if (support=="fixed") {
      arg$cykerlb <- 0
      arg$cykerub <- 1
    }
    b <- do.call(npcdistbw, arg)
    previous <- .Random.seed
    v <- as.data.frame(plot(b, center="bias-corrected", errors="asymptotic",
      interval="normal-sd", band="pointwise", xtrim=.1, ytrim=.1, neval=5L,
      bias.control=np_conditional_bias_control("smoothed-variance"), output="data"))
    expect_identical(.Random.seed, previous)
    at <- function(bw) fitted(npcdist(bws=bw, txdat=d["x"], tydat=d["y"],
      exdat=data.frame(x=v$eval_1), eydat=data.frame(y=v$eval_2)))
    arg$bws <- sqrt(2) * arg$bws
    expect_equal(v$estimate, at(b), tolerance=1e-9)
    expect_equal(v$bias_corrected, 2 * at(b) - at(do.call(npcdistbw, arg)), tolerance=1e-9)
    expect_true(all(is.finite(v$std_error) & v$std_error > 0))
    expect_equal(v$upper-v$lower, 2*qnorm(.975)*v$std_error, tolerance=1e-10)
  }
})

test_that("Gaussian predictor truncation preserves the conditional CDF pointwise band at fixed widths", {
  set.seed(127L)
  d <- data.frame(x=runif(100))
  d$y <- d$x^2 + rnorm(nrow(d))
  args <- list(formula=y~x, data=d, bws=c(.32,.18), bandwidth.compute=FALSE,
               cykertype="epanechnikov")
  endpoints <- function(extra) {
    bw <- do.call(npcdistbw, c(args, extra))
    z <- plot(bw, center="bias-corrected", errors="asymptotic", band="pointwise",
              interval="normal-sd", bias.control=np_conditional_bias_control("smoothed-variance"),
              xtrim=.1, ytrim=.1, neval=5L, output="data")
    f <- as.data.frame(z)
    native <- fitted(npcdist(bws=bw, txdat=d["x"], tydat=d["y"],
                            exdat=data.frame(x=f$eval_1), eydat=data.frame(y=f$eval_2)))
    expect_equal(f$estimate, native, tolerance=1e-10)
    f[c("bias_corrected", "std_error", "lower", "upper")]
  }
  base <- endpoints(list(cxkerbound="none"))
  expect_identical(endpoints(list(cxkerbound="fixed", cxkerlb=0, cxkerub=Inf)), base)
  expect_identical(endpoints(list(cxkerbound="fixed", cxkerlb=-Inf, cxkerub=1)), base)
  expect_identical(endpoints(list(cxkerbound="fixed", cxkerlb=0, cxkerub=1)), base)
  expect_identical(endpoints(list(cxkerbound="range")), base)
})

test_that("bounded Gaussian conditional response uncertainty retains native fitted levels", {
  set.seed(238L)
  d <- data.frame(x=runif(120))
  d$y <- plogis(2*d$x + rnorm(120))
  for (limits in list(c(0,1), c(0,Inf), c(-Inf,1), NULL)) {
    args <- list(formula=y~x, data=d, bws=c(.09,.18), bandwidth.compute=FALSE,
                 cxkerbound="fixed", cxkerlb=0, cxkerub=1)
    if (is.null(limits)) {
      args$cykerbound <- "range"
    } else {
      args$cykerbound <- "fixed"
      args$cykerlb <- limits[1L]
      args$cykerub <- limits[2L]
    }
    bw <- do.call(npcdistbw, args)
    seed <- .Random.seed
    z <- as.data.frame(plot(bw, center="bias-corrected", errors="asymptotic",
      interval="normal-sd", band="pointwise", xtrim=.1, ytrim=.1, neval=5L,
      bias.control=np_conditional_bias_control("smoothed-variance"), output="data"))
    expect_identical(.Random.seed, seed)
    at <- function(b) fitted(npcdist(bws=b, txdat=d["x"], tydat=d["y"],
      exdat=data.frame(x=z$eval_1), eydat=data.frame(y=z$eval_2)))
    args$bws <- sqrt(2)*args$bws
    expect_equal(z$estimate, at(bw), tolerance=1e-9)
    expect_equal(z$bias_corrected, 2*at(bw)-at(do.call(npcdistbw,args)), tolerance=1e-9)
    expect_true(all(is.finite(z$std_error) & z$std_error>0))
    expect_equal(z$upper-z$lower, 2*qnorm(.975)*z$std_error, tolerance=1e-10)
  }
})
