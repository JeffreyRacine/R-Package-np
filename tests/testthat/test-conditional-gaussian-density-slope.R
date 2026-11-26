test_that("density slope and its influence differentiate a normalized Gaussian density", {
  x <- seq(-1, 1, length.out=39)
  y <- sin(2*x) + .2*cos(4*x)
  h <- c(.31,.25)
  gx <- c(-.28,.46)
  gy <- c(-.63,.55)
  g <- expand.grid(ix=1:2,iy=1:2)
  got <- .np_cdf_slope_layer(x,y,gx,gy,g$ix,g$iy,h,"gaussian",TRUE,density=TRUE)
  direct <- function(weight) vapply(seq_len(nrow(g)),function(j){
    score <- (x-gx[g$ix[j]])/h[1]^2
    w <- weight*dnorm(x,gx[g$ix[j]],h[1])
    w <- w/sum(w)
    v <- dnorm(y,gy[g$iy[j]],h[2])
    sum(w*(score-sum(w*score))*(v-sum(w*v)))
  },0.)
  expect_equal(got$slope,direct(rep(1,length(x))),tolerance=1e-12)
  for (i in c(1L,14L,30L)) {
    plus <- minus <- rep(1,length(x))
    plus[i] <- 1+1e-5
    minus[i] <- 1-1e-5
    expect_equal(got$factor[i,],(direct(plus)-direct(minus))/2e-5,tolerance=1e-7)
  }
  b <- npcdensbw(y~x,data=data.frame(x,y),bws=rev(h),bandwidth.compute=FALSE)
  admit <- function(b,derivative=TRUE)
    .np_conditional_control(np_conditional_bias_control("slope-score"),b,FALSE,"bootstrap",
      "bias-corrected","default","inid",derivative,FALSE,FALSE,1L)
  expect_true(admit(b))
  expect_error(admit(b,FALSE),"first X derivative")
  b <- npcdensbw(y~x,data=data.frame(x,y),cykertype="epanechnikov",bws=rev(h),bandwidth.compute=FALSE)
  expect_true(admit(b))
  b <- npcdensbw(y~x,data=data.frame(x,y),cykertype="epanechnikov",cykerorder=4L,
                 bws=rev(h),bandwidth.compute=FALSE)
  expect_error(admit(b),"first X derivative")
})

