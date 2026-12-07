test_that("LP0 slope bands use the public derivative of a changing local-constant fit", {
  x <- seq(-1,1,length.out=110L)
  d <- data.frame(x=x,y=sin(2*x)+cos(seq_along(x)))
  for(cdf in c(FALSE,TRUE)) {
    make <- if(cdf) npcdistbw else npcdensbw
    a <- list(formula=y~x,data=d,bws=c(.37,.43),bandwidth.compute=FALSE)
    if(cdf) a$cykertype <- "epanechnikov"
    lc <- do.call(make,a)
    lp <- do.call(make,c(a,list(regtype="lp",degree=0L,bernstein.basis=TRUE)))
    high <- do.call(make,c(a,list(regtype="lp",degree=1L)))
    slope <- function(b,order=1L) suppressWarnings(plot(b,errors="bootstrap",bootstrap="inid",
      interval="reference-pairs",band="all",center="bias-corrected",output="data",
      bias.control=np_conditional_bias_control("slope-score"),gradients=TRUE,
      gradient.order=order,neval=7L,B=99L,random.seed=11L))
    l <- slope(lc)
    z <- slope(lp)
    expect_length(z$panels,2L)
    for(j in 1:2) for(s in c("simultaneous","pointwise","bonferroni")) {
      table <- function(a)as.data.frame(a,panel=j,target=1L,band=s)
      expect_identical(table(z),table(l))
    }
    expect_error(slope(high),"slope-score")
    expect_error(slope(lp,2L),"derivative|gradient")
  }
})
