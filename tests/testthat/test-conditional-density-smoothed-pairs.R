test_that("conditional density pairs refit both full ratios with common resampled rows", {
  i <- seq_len(57L)
  d <- data.frame(x=sin(.72*i), y=cos(.31*i)+.3*sin(.72*i))
  hx <- .39
  hy <- .3
  gx <- c(-.34,.17)
  gy <- c(-.29,.45)
  rows <- rbind(c(2L,1L), c(1L,2L), c(2L,1L))
  grid <- list(x=data.frame(x=gx[rows[,1L]]), y=data.frame(y=gy[rows[,2L]]))
  b <- npcdensbw(y~x,data=d,bws=c(hy,hx),bandwidth.compute=FALSE)
  orig <- .np_conditional_smooth_density(b,d["x"],d["y"],grid$x,grid$y,.05)
  weights <- function(h) {
    k <- dnorm(outer(d$x,gx,"-"),sd=h)
    sweep(k,2L,colSums(k),"/")
  }
  plan <- list(fine=weights(hx/sqrt(2)),main=weights(hx),
    fine.y=dnorm(outer(d$y,gy,"-"),sd=hy/sqrt(2)),main.y=dnorm(outer(d$y,gy,"-"),sd=hy),
    groups=list(c(1L,3L),2L),x.index=rows[,1L],center=orig$center,sd=orig$se)
  set.seed(712L)
  counts <- rmultinom(4L,length(i),rep(1,length(i)))
  actual <- .np_conditional_density_pairs_max(list(value=counts,bsz=4L),plan)
  refit <- function(index,scale) {
    dd <- d[index,,drop=FALSE]
    b <- npcdensbw(y~x,data=dd,bws=c(hy,hx)*scale,bandwidth.compute=FALSE)
    as.numeric(fitted(npcdens(bws=b,txdat=dd["x"],tydat=dd["y"],exdat=grid$x,eydat=grid$y)))
  }
  reference <- apply(counts,2L,function(count) {
    ids <- rep(i,count)
    max(abs(2*refit(ids,1/sqrt(2))-refit(ids,1)-orig$center)/orig$se)
  })
  expect_equal(as.vector(actual),reference,tolerance=2e-10)
})

test_that("the iid-pairs maximum uses the fitted scale and has an explicit scope", {
  i <- seq_len(80L)
  d <- data.frame(x=sin(.47*i),y=cos(.37*i)+.25*sin(.47*i))
  b <- npcdensbw(y~x,data=d,bws=c(.36,.31),bandwidth.compute=FALSE)
  call <- function(band="simultaneous",law="inid",...) plot(b,center="bias-corrected",errors="bootstrap",
    interval="percentile",band=band,bootstrap=law,B=99L,random.seed=132L,output="data",
    bias.control=np_conditional_bias_control("smoothed-density"),xtrim=.1,ytrim=.1,neval=3L,...)
  p <- suppressWarnings(call())
  tab <- as.data.frame(p)
  asy <- as.data.frame(plot(b,center="bias-corrected",errors="asymptotic",interval="normal-sd",band="pointwise",
    bias.control=np_conditional_bias_control("smoothed-density"),xtrim=.1,ytrim=.1,neval=3L,output="data"))
  expect_identical(tab$estimate,asy$estimate)
  expect_identical(tab$bias_corrected,asy$bias_corrected)
  expect_identical(tab$std_error,asy$std_error)
  critical <- p$inference[[1L]]$critical_value
  expect_true(is.finite(critical) && critical>0)
  expect_equal(tab$upper,tab$bias_corrected+critical*tab$std_error,tolerance=1e-12)
  expect_equal(tab$lower,tab$bias_corrected-critical*tab$std_error,tolerance=1e-12)
  expect_identical(p$inference[[1L]]$draws,99L)
  expect_identical(p$inference[[1L]]$resampling_law,"inid")
  expect_identical(p$inference[[1L]]$components$simultaneous$interval,"percentile")
  expect_identical(p$inference[[1L]]$components$simultaneous$studentization,
                   "original coordinate-specific fitted smoothed standard error")
  for (scope in c("pointwise","bonferroni","all"))
    expect_error(call(scope),"simultaneous percentile")
  for (law in c("fixed","geom"))
    expect_error(call(law=law),"iid-pairs")
  expect_error(call(gaussian.draws=55L),"draws")
})
