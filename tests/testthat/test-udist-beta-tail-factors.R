test_that("known-support beta donor factors preserve representable upper-tail variation", {
  d <- data.frame(x=seq(.1,.6,length.out=29))
  h <- .015
  b <- npudistbw(dat=d,bws=h,bandwidth.compute=FALSE,ckertype="beta",
                 ckerbound="fixed",ckerlb=0,ckerub=1)
  state <- .np_udist_bc_prepare(b,d,allow.compact=TRUE)
  grid <- data.frame(x=c(.7,.78,.84,1))
  A <- function(t,p) pbeta(t,1+d$x*p,1+(1-d$x)*p,lower.tail=FALSE)
  for (corrected in c(FALSE,TRUE)) {
    z <- .np_udist_bc_rows(state,grid,corrected)
    for(i in 1:3) {
      s <- -A(grid$x[i],1/h^2)
      if(corrected) s <- 2*s+A(grid$x[i],.5/h^2)
      f <- (s-mean(s))/nrow(d)
      peak <- max(abs(f))
      if (peak > 0) {
        expect_lt(max(abs(f-z$factor[i,]))/peak,1e-10)
        expect_equal(z$se[i]/(peak*sqrt(sum((f/peak)^2))),1,tolerance=1e-10)
      } else expect_equal(z$se[i],0)
    }
    expect_true(all(z$factor[4,]==0))
  }
})

test_that("ordered-pairs beta tail SD survives a squared underflow", {
  d <- data.frame(x=seq(.1,.6,length.out=29))
  h <- .015
  b <- npudistbw(dat=d,bws=h,bandwidth.compute=FALSE,ckertype="beta",
                 ckerbound="fixed",ckerlb=0,ckerub=1)
  g <- data.frame(x=c(.84,1))
  n <- nrow(d)
  survival <- function(h) pbeta(.84,1+d$x/h^2,1+(1-d$x)/h^2,lower.tail=FALSE)
  influence <- survival(sqrt(2)*h)-2*survival(h)
  for (law in c("fixed","geom")) {
    state <- .np_udist_plot_prepare(np_udist_bias_control("block-reference"),b,d,
      "bias-corrected","bootstrap",law,"all",blocklen=3L,calibration="pairs-percentile")
    B <- 99L
    fit <- .np_with_seed(671L,.np_udist_block_reference(state,g,.05,B,"pointwise"))
    counts <- .np_with_seed(671L,.np_bias_process_innovations(n,1L,B,B,law,3L)+1L)
    root <- drop(crossprod(influence-mean(influence),counts))/n
    peak <- max(abs(root))
    expect_gt(peak,0)
    expect_equal(fit$se[1]/(peak*sd(root/peak)),1,tolerance=1e-10)
    expect_equal(fit$se[2],0)
  }
})
