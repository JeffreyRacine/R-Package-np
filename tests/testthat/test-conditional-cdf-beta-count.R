test_that("real-line Gaussian conditioning uses two beta response donors for CDF pairs", {
  i <- seq_len(49L)
  d <- data.frame(x=sin(.37*i),y=4+3*plogis(.65*sin(.37*i)+cos(.91*i)))
  h <- c(.49,.31)
  bw <- function(dd,scale=1) npcdistbw(y~x,data=dd,bws=h*scale,bandwidth.compute=FALSE,
                                     cykertype="beta",cykerbound="fixed",cykerlb=4,cykerub=7)
  b <- bw(d)
  gx <- c(-.21,.23)
  ex <- data.frame(x=gx[c(1L,2L,1L)])
  ey <- data.frame(y=c(5.31,5.77,5.31))
  value <- function(dd,scale) fitted(npcdist(bws=bw(dd,scale),txdat=dd["x"],tydat=dd["y"],exdat=ex,eydat=ey))
  set.seed(23)
  v <- .np_conditional_smooth_cdf(b,d["x"],d["y"],ex,ey,.05,pairs.draws=39L)
  p <- .np_conditional_smooth_cdf(b,d["x"],d["y"],ex,ey,.05)
  expect_identical(v$grid.size,2L)
  expect_equal(v$center,2*value(d,1)-value(d,sqrt(2)),tolerance=1e-11)
  expect_equal(p$center,v$center,tolerance=1e-12)
  expect_equal(p$se,v$se,tolerance=1e-12)
  set.seed(23)
  counts <- rmultinom(39L,nrow(d),rep(1/nrow(d),nrow(d)))
  roots <- apply(counts,2,function(ct){
    dd <- d[rep(i,ct),,drop=FALSE]
    abs(2*value(dd,1)-value(dd,sqrt(2))-p$center)
  })
  # Integrate the broader response distribution directly for the two distinct queries.
  weight <- function(t,w) {z<-dnorm(outer(d$x,t,"-")/w);sweep(z,2,colSums(z),"/")}
  W <- weight(gx,h[2]); U <- weight(gx,sqrt(2)*h[2])
  donor <- dnorm(outer(d$x,d$x,"-")/h[2]); diag(donor)<-0
  donor <- donor/rowSums(donor)
  y <- (d$y-4)/3; rate <- (3/h[1])^2
  second <- vapply(1:2,function(j){
    t <- (ey$y[j]-4)/3
    mom <- t(vapply(y,function(at){
      mass <- function(z) dbeta(z,1+at*rate/2,1+(1-at)*rate/2)
      F <- function(z) pbeta(t,1+z*rate,1+(1-z)*rate)
      G <- function(z) pbeta(t,1+z*rate/2,1+(1-z)*rate/2)
      integ <- function(fn) integrate(function(z) mass(z)*fn(z),0,1,rel.tol=1e-9)$value
      c(integ(F),integ(G),integ(function(z)F(z)^2),integ(function(z)G(z)^2),integ(function(z)F(z)*G(z)))
    },numeric(5L)))
    M <- donor%*%mom; w <- W[,j];u <- U[,j]
    cond <- sum(4*w^2*(M[,3]-M[,1]^2)+u^2*(M[,4]-M[,2]^2)-4*w*u*(M[,5]-M[,1]*M[,2]))
    design <- 2*w*(M[,1]-sum(w*M[,1]))-u*(M[,2]-sum(u*M[,2]))
    sqrt(cond+sum(design^2))
  },numeric(1L))[c(1L,2L,1L)]
  critical <- vapply(list(p$se,second),function(s)unname(quantile(apply(roots/s,2,max),.95,type=1L)),0)
  expect_equal(unname(v$settings$critical.components),critical,tolerance=2e-9)
  expect_equal(v$studentizer.ratio.range,range(second/p$se),tolerance=2e-9)
  expect_equal(v$bands$simultaneous[1,],v$bands$simultaneous[3,],tolerance=1e-12)
  expect_error(plot(b,errors="bootstrap",bootstrap="geom",interval="reference-pairs",band="simultaneous",
      center="bias-corrected",bias.control=np_conditional_bias_control("smoothed-variance"),output="data"),"iid pairs")
})
