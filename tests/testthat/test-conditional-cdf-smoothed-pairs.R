test_that("whole-pair CDF maxima use the two published pilot scales on the same draws", {
  i <- seq_len(72L)
  d <- data.frame(x=sin(.31*i), y=cos(.73*i)+.5*sin(.31*i))
  h <- c(.32,.42)
  bw <- npcdistbw(y~x,data=d,bws=h,bandwidth.compute=FALSE)
  args <- list(x=bw,errors="bootstrap",bootstrap="inid",B=95L,random.seed=981L,
    interval="reference-pairs",band="simultaneous",center="bias-corrected",
    bias.control=np_conditional_bias_control("smoothed-variance"),
    xtrim=.1,ytrim=.1,neval=3L,output="data")
  run <- function(a) suppressWarnings(do.call(plot,a))
  pd <- run(args)
  out <- as.data.frame(pd)
  meta <- pd$inference[[1L]]
  expect_identical(meta$resampling_law,"inid")
  expect_identical(meta$components$simultaneous$interval,"reference-pairs")
  keys <- meta$calibration_details$critical_components
  expect_identical(names(keys),c("fitted","broader"))
  expect_true(all(is.finite(keys) & keys>0))
  before <- args
  before[c("B","random.seed","bootstrap")] <- NULL
  before$errors <- "asymptotic"
  before$interval <- "normal-sd"
  before$band <- "pointwise"
  fitted <- as.data.frame(run(before))
  expect_identical(out$std_error,fitted$std_error)
  expect_identical(out$bias_corrected,fitted$bias_corrected)
  expect_identical(out$estimate,fitted$estimate)
  n <- nrow(d)
  count <- .np_with_seed(981L,rmultinom(95L,n,rep(1/n,n)))
  draws <- vapply(seq_len(nrow(out)),function(j) {
    value <- function(a) {
      w <- dnorm(d$x,out$eval_1[j],a*h[2])
      drop(crossprod(w*pnorm((out$eval_2[j]-d$y)/(a*h[1])),count)) / drop(crossprod(w,count))
    }
    2*value(1)-value(sqrt(2))
  },numeric(95L))
  # Integrate the broader donor distribution directly and combine the two
  # influence contributions before squaring. This does not use the tiled reducer.
  rule <- .np_conditional_local_gh(96L)
  loo <- outer(d$x,d$x,function(a,b) dnorm(a,b,sqrt(2)*h[2]))
  diag(loo) <- 0
  loo <- loo/rowSums(loo)
  sigma <- vapply(seq_len(nrow(out)),function(j) {
    t <- out$eval_2[j]
    xf <- dnorm(d$x,out$eval_1[j],h[2]); xf <- xf/sum(xf)
    xm <- dnorm(d$x,out$eval_1[j],sqrt(2)*h[2]); xm <- xm/sum(xm)
    z <- outer(t-d$y,sqrt(2)*h[1]*rule$x,"-")
    A <- pnorm(z/h[1]); C <- pnorm(z/(sqrt(2)*h[1]))
    a <- drop(loo %*% (A %*% rule$w)); cmean <- drop(loo %*% (C %*% rule$w))
    raw <- loo %*% cbind((A^2)%*%rule$w,(C^2)%*%rule$w,(A*C)%*%rule$w)
    v <- 4*xf^2*(raw[,1]-a^2)+xm^2*(raw[,2]-cmean^2)-4*xf*xm*(raw[,3]-a*cmean)
    design <- 2*xf*(a-sum(xf*a))-xm*(cmean-sum(xm*cmean))
    sqrt(sum(v)+sum(design^2))
  },0.)
  deviations <- abs(sweep(draws,2,out$bias_corrected,"-"))
  crit <- function(scale) as.numeric(quantile(apply(sweep(deviations,2,scale,"/"),1,max),.95,type=1))
  expected <- c(fitted=crit(out$std_error),broader=crit(sigma))
  width <- pmax(expected[1]*out$std_error,expected[2]*sigma)
  expect_equal(keys,expected,tolerance=1e-9)
  expect_equal(out$lower,out$bias_corrected-width,tolerance=1e-10)
  expect_equal(out$upper,out$bias_corrected+width,tolerance=1e-10)
  for (law in c("fixed","geom"))
    expect_error(run(modifyList(args,list(bootstrap=law))),"iid|pairs")
  for (scope in c("pointwise","bonferroni","all"))
    expect_error(run(modifyList(args,list(band=scope))),"simultaneous")
  expect_error(run(modifyList(args,list(xtrim=0))),"deciles")
  expect_error(run(modifyList(args,list(ytrim=0))),"deciles")
})
