test_that("explicit scalar LP0 preserves fixed Gaussian pairs level bands", {
  x <- seq(-1, 1, length.out=90)
  d <- data.frame(x=x, y=sin(4*x) + cos(seq_along(x)))
  for (cdf in c(FALSE,TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    lc <- make(y~x,data=d,bws=c(.35,.30),bandwidth.compute=FALSE)
    lp <- make(y~x,data=d,bws=c(.35,.30),regtype="lp",degree=0L,
               bernstein.basis=TRUE,bandwidth.compute=FALSE)
    higher <- make(y~x,data=d,bws=c(.35,.30),regtype="lp",degree=1L,bandwidth.compute=FALSE)
    ctrl <- np_conditional_bias_control(if (cdf) "pairs-score" else "density-spacing")
    bands <- function(b, proper=FALSE, interval="reference-pairs")
      suppressWarnings(plot(b,center="bias-corrected",errors="bootstrap",bootstrap="inid",
        interval=interval,band="all",neval=6L,B=59L,random.seed=22L,
        proper=proper,bias.control=ctrl,output="data"))
    for (proper in if (cdf) c(FALSE,TRUE) else FALSE) {
      a <- bands(lc,proper)
      b <- bands(lp,proper)
      for (s in c("pointwise","bonferroni","simultaneous")) {
        fields <- c("estimate","bias_corrected","lower","upper")
        table <- function(z) as.data.frame(z,panel=1L,target=1L,band=s)[fields]
        expect_identical(table(a),table(b))
      }
    }
    expect_error(bands(higher),if(cdf) "requires LC" else "LC conditional")
    sd.table <- function(z) as.data.frame(z,panel=1L,target=1L,band="simultaneous")
    expect_identical(sd.table(bands(lp,interval="symmetric-sd")),
                     sd.table(bands(lc,interval="symmetric-sd")))
    invalid <- lp
    invalid$degree <- 1L
    expect_error(bands(invalid), "incoherent")
  }
})

test_that("nearest-neighbour conditional levels preserve the actual LP0 fit", {
  x <- seq(.02,.98,length.out=95L)
  d <- data.frame(x=x,y=plogis(x+.3*cos(seq_along(x))))
  for (bwtype in c("adaptive_nn","generalized_nn")) {
    for (cdf in c(FALSE,TRUE)) {
      make <- if(cdf) npcdistbw else npcdensbw
      a <- list(formula=y~x,data=d,bwtype=bwtype,bws=c(16,19),bandwidth.compute=FALSE)
      lc <- do.call(make,a)
      lp <- do.call(make,c(a,list(regtype="lp",degree=0L)))
      plot.one <- function(b) suppressWarnings(plot(b,
        center="bias-corrected",errors="bootstrap",bootstrap="inid",
        interval="reference-pairs",band="simultaneous",
        bias.control=np_conditional_bias_control("nearest-pairs"),
        neval=5L,xtrim=.1,ytrim=.1,B=69L,random.seed=12L,output="data"))
      left <- as.data.frame(plot.one(lc),panel=1L,target=1L,band="simultaneous")
      right <- as.data.frame(plot.one(lp),panel=1L,target=1L,band="simultaneous")
      expect_identical(left,right)
    }
  }
})
