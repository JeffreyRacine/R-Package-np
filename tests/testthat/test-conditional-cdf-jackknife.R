test_that("conditional CDF jackknife uses the fitted kernels and admits only qualified models", {
  x <- seq(-.9,.9,length.out=105L)
  d <- data.frame(x=x,y=sin(4*x)+cos(13*x))
  g <- data.frame(x=c(-.57,.08,.53),y=c(.14,-.08,.27))
  control <- np_conditional_bias_control("jackknife")
  admits <- function(b,method="asymptotic",gradient=FALSE,proper=FALSE)
    .np_conditional_control(control,b,TRUE,method,"bias-corrected","default","inid",gradient,FALSE,proper)
  for (kx in c("gaussian","epanechnikov","uniform","beta")) {
    for (ky in c("gaussian","epanechnikov","uniform")) {
      args <- list(formula=y~x,data=d,cxkertype=kx,cykertype=ky,bandwidth.compute=FALSE)
      if (kx=="beta") {args$cxkerbound <- "fixed"; args$cxkerlb <- -1; args$cxkerub <- 1}
      at <- function(scale) do.call(npcdistbw,c(args,list(bws=c(.33,.43)*scale)))
      b <- at(1)
      expect_true(admits(b))
      expect_error(admits(b,method="bootstrap"),"CDF jackknife")
      expect_error(admits(b,gradient=TRUE),"CDF jackknife")
      expect_error(admits(b,proper=TRUE),"CDF jackknife")
      fit <- function(b) as.numeric(fitted(npcdist(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"])))
      z <- .np_conditional_bounded_response(b,d$x,d$y,g,99L,.05,"pointwise","asymptotic",cdf.jackknife=TRUE)
      expect_equal(z$original,fit(b),tolerance=2e-8)
      expect_equal(z$center,2*fit(b)-fit(at(sqrt(2))),tolerance=2e-8)
      expect_equal(rowMeans(z$bands$pointwise),z$center,tolerance=5e-14)
      expect_identical(z$B,0L)
      expect_identical(z$law,"gaussian")
      expect_identical(.np_conditional_display_construction(control,"default",b),"cdf-jackknife")
    }
  }
  labels <- .np_plot_all_band_legend_labels("asymptotic","cdf-jackknife")
  expect_match(unname(labels["pointwise"]),"Gaussian SD")
  expect_match(unname(labels["simultaneous"]),"Gaussian maxima")
})

test_that("fixed CDF jackknife respects fitted radial predictor bounds", {
  d <- data.frame(x=seq(-0.9,0.9,length.out=75L))
  d$y <- sin(4*d$x) + cos(13*d$x)
  g <- data.frame(x=c(-0.7,0.2,0.6),y=c(0.14,-0.08,0.27))
  control <- np_conditional_bias_control("jackknife")
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    for (response in c("epanechnikov","uniform")) {
      for (bound in list(c(-1,Inf),c(-Inf,1),c(-1,1),NULL)) {
        args <- list(formula=y~x,data=d,cxkertype=kernel,cykertype=response,
                     bws=c(.33,.43),bandwidth.compute=FALSE)
        if (is.null(bound)) {
          args$cxkerbound <- "range"
        } else {
          args$cxkerbound <- "fixed"
          args$cxkerlb <- bound[1L]
          args$cxkerub <- bound[2L]
        }
        b <- do.call(npcdistbw,args)
        expect_true(.np_conditional_control(control,b,TRUE,"asymptotic","bias-corrected",
                                            "default","inid",FALSE,FALSE,FALSE))
        z <- .np_conditional_bounded_response(b,d$x,d$y,g,99L,.05,"pointwise",
                                               "asymptotic",cdf.jackknife=TRUE)
        fit <- npcdist(bws=b,txdat=d["x"],tydat=d["y"],exdat=g["x"],eydat=g["y"])
        expect_equal(z$original,as.numeric(fitted(fit)),tolerance=2e-8)
      }
    }
  }
})

test_that("fixed beta predictor inference accepts fitted bounds for the qualified response laws", {
  x <- seq(-.8,.95,length.out=75)
  d <- data.frame(x=x,y=sin(x)+cos(8*x))
  for (response in c("gaussian","epanechnikov","uniform")) {
    b <- npcdistbw(y~x,data=d,cxkertype="beta",cxkerbound="range",
                   cykertype=response,bws=c(.31,.22),bandwidth.compute=FALSE)
    for (method in c("asymptotic","bootstrap")) {
      control <- np_conditional_bias_control(if (method=="asymptotic") "jackknife" else "pairs-score")
      expect_true(.np_conditional_control(control,b,TRUE,method,"bias-corrected",
                                          "default","inid",FALSE,FALSE,FALSE))
    }
    expect_error(.np_conditional_control(np_conditional_bias_control("pairs-score",pointwise="local-wilson"),
                                         b,TRUE,"bootstrap","bias-corrected","default","inid",
                                         FALSE,FALSE,FALSE),"requires")
  }
})

test_that("whole-line Gaussian response retains upper and lower tail influences",{
  x <- seq(-.9,.9,length.out=128L)
  y <- sin(3*x) + cos(7*x)
  d <- data.frame(x,y)
  hx <- .45
  hy <- .23
  b <- npcdistbw(y~x,data=d,bws=c(hy,hx),bandwidth.compute=FALSE)
  gx <- c(-.12,.2)
  gy <- c(min(y)-10*hy, max(y)+10*hy)
  g <- expand.grid(x=gx,y=gy)
  a <- .np_conditional_radial_gaussian_layer(b,x,y,gx,gy,
      match(g$x,gx),match(g$y,gy),c(hx,hy))
  expected <- vapply(seq_len(nrow(g)),function(i){
    w <- dnorm((x-g$x[i])/hx)
    w <- w/sum(w)
    tail <- if (g$y[i]<min(y)) pnorm((g$y[i]-y)/hy) else -pnorm((y-g$y[i])/hy)
    sum((w*(tail-sum(w*tail)))^2)
  },0)
  got <- colSums(a$factor^2)
  expect_true(all(got>0))
  expect_equal(got/expected,rep(1,4),tolerance=1e-10)
  b$cykerbound <- "range"
  expect_error(.np_conditional_control(np_conditional_bias_control("jackknife"),b,TRUE,
      "asymptotic","bias-corrected","default","inid",FALSE,FALSE,FALSE),"CDF jackknife")
})

test_that("fitted beta conditioning retains Gaussian tail uncertainty under every tree setting",{
  x <- seq(-1,1,length.out=137L)
  y <- sin(4*x)+cos(9*x)
  d <- data.frame(x,y)
  h <- c(.45,.25)
  b <- npcdistbw(y~x,data=d,bws=rev(h),bandwidth.compute=FALSE,
                 cxkertype="beta",cxkerbound="range",cykertype="gaussian")
  gx <- c(-.15,.18)
  gy <- c(min(y)-10*h[2],max(y)+10*h[2])
  grid <- expand.grid(x=gx,y=gy)
  lb <- b$cxkerlb
  span <- b$cxkerub-lb
  expected <- vapply(seq_len(nrow(grid)),function(i){
    u <- (grid$x[i]-lb)/span
    p <- (span/h[1])^2
    w <- dbeta((x-lb)/span,1+u*p,1+(1-u)*p)
    w <- w/sum(w)
    t <- if (grid$y[i]<min(y)) pnorm((grid$y[i]-y)/h[2]) else -pnorm((y-grid$y[i])/h[2])
    sum((w*(t-sum(w*t)))^2)
  },0)
  old <- options("np.tree")
  on.exit(options(old))
  for (tree in list(FALSE,TRUE,"auto")) {
    options(np.tree=tree)
    a <- .np_conditional_radial_gaussian_layer(b,x,y,gx,gy,match(grid$x,gx),match(grid$y,gy),h)
    expect_equal(colSums(a$factor^2)/expected,rep(1,nrow(grid)),tolerance=1e-10)
    expect_identical(getOption("np.tree"),tree)
  }
})
