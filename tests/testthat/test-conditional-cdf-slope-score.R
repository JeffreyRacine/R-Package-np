test_that("conditional Gaussian-X derivative factors reproduce signed contamination derivatives", {
  x <- seq(-1,1,length.out=37L)
  y <- sin(2*x)+.1*cos(5*x)
  gx <- c(-.45,.3); gy <- c(-.5,.6); h <- c(.38,.26)
  grid <- expand.grid(ix=1:2,iy=1:2)
  v <- .np_cdf_slope_layer(x,y,gx,gy,grid$ix,grid$iy,h,"uniform",TRUE)
  slope <- function(w) vapply(seq_len(nrow(grid)),function(j) {
    dx <- x-gx[grid$ix[j]]
    a <- w*dnorm(dx/h[1]);a <- a/sum(a)
    P <- pmax(0,pmin(1,.5*(1+(gy[grid$iy[j]]-y)/h[2])))
    sum(a*(P-sum(a*P))*dx)/h[1]^2
  },numeric(1))
  expect_equal(v$slope,slope(rep(1,length(x))),tolerance=1e-12)
  for (id in c(1L,19L,35L)) {
    w <- rep(1,length(x)); w[id] <- 1+1e-5
    w0 <- rep(1,length(x)); w0[id] <- 1-1e-5
    expect_equal(v$factor[id,],(slope(w)-slope(w0))/2e-5,tolerance=1e-8)
  }
  ref <- .np_cdf_slope_reference(x,y,c(0,.7),c(-10,10),1:2,1:2,.05)
  expect_equal(ref$center,c(0,0),tolerance=1e-13)
  expect_true(all(is.finite(ref$limits)) && all(ref$limits[,1]<0) && all(ref$limits[,2]>0))
})
test_that("conditional CDF slope admission preserves level and unsupported derivative boundaries", {
  d <- data.frame(x=seq(-1,1,length.out=47L),y=sin(seq(-1,1,length.out=47L)))
  b <- npcdistbw(y~x,data=d,bws=c(.3,.4),bandwidth.compute=FALSE,cykertype="epanechnikov")
  ctl <- np_conditional_bias_control("slope-score")
  admit <- function(cdf=TRUE,method="asymptotic",grad=TRUE,order=1L,law="inid")
    .np_conditional_control(ctl,b,cdf,method,"bias-corrected","default",law,grad,FALSE,FALSE,order)
  expect_true(admit())
  expect_error(admit(cdf=FALSE),"first X derivative")
  expect_true(admit(method="bootstrap"))
  expect_error(admit(method="bootstrap",law="fixed"),"first X derivative")
  expect_error(admit(method="bootstrap",law="geom"),"first X derivative")
  expect_error(admit(grad=FALSE),"first X derivative")
  expect_error(admit(order=2L),"first X derivative")
  expect_error(np_conditional_bias_control("slope-score",pointwise="local-wilson"),"pairs-score")
  labels <- .np_plot_all_band_legend_labels("asymptotic","slope-score")
  expect_match(unname(labels["simultaneous"]),"partially studentized")
})


test_that("pairs derivatives recompute the resampled normalization at both scales", {
  x <- seq(-1,1,length.out=35L)
  y <- .7*sin(2*x) + .15*cos(5*x)
  gx <- c(-.3,.4); gy <- c(-.2,.7)
  G <- expand.grid(ix=1:2,iy=1:2); ix <- G$ix; iy <- G$iy
  h <- c(.35,.41)
  capture <- function(sc) .np_cdf_slope_layer(x,y,gx,gy,ix,iy,h*sc,"uniform",pairs=TRUE)
  a <- capture(1); b <- capture(sqrt(2))
  mu <- 2*a$slope-b$slope
  ref <- .np_cdf_slope_reference(x,y,gx,gy,ix,iy,.05)
  counts <- cbind(rep(1L,length(x)),rep(0:2,length.out=length(x)))
  r <- .np_cdf_slope_pairs_block(list(value=counts),list(ix=ix,main=a,wide=b,center=mu,local=ref$factor))
  expect_equal(unname(r[1,]),numeric(ncol(r)),tolerance=1e-12)
  donor <- rep(seq_along(x),counts[,2L])
  slope <- function(sc) .np_cdf_slope_layer(x[donor],y[donor],gx,gy,ix,iy,h*sc,"uniform")
  expect_equal(unname(r[2,1:4]+mu),2*slope(1)-slope(sqrt(2)),tolerance=1e-12)
  expect_error(.np_cdf_slope_pairs_block(list(value=0L*counts),
    list(ix=ix,main=a,wide=b,center=mu,local=ref$factor)),"conditioning mass")
})

test_that("Gaussian response slopes evaluate each side of the response distribution", {
  x <- seq(-1.5,1.5,length.out=59L)
  y <- sin(x) + .2*cos(5*x)
  gx <- c(-.7,.37); gy <- c(-1.1,.8,3.2)
  h <- c(.28,.25); grid <- expand.grid(ix=1:2,iy=1:3)
  a <- .np_cdf_slope_layer(x,y,gx,gy,grid$ix,grid$iy,h,"gaussian",TRUE)
  target <- vapply(seq_len(nrow(grid)),function(j) {
    dx <- x-gx[grid$ix[j]]
    w <- dnorm(dx/h[1]);w <- w/sum(w)
    z <- (gy[grid$iy[j]]-y)/h[2]
    r <- if(gy[grid$iy[j]]>median(y)) -pnorm(z,lower.tail=FALSE) else pnorm(z)
    sum(w*(dx-sum(w*dx))*r)/h[1]^2
  },0)
  expect_equal(a$slope,target,tolerance=1e-12)
  expect_equal(colSums(a$factor),numeric(length(target)),tolerance=1e-12)
})
