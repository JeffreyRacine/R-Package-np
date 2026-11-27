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
      if (ky=="gaussian" && kx!="beta") {
        expect_error(admits(b),"CDF jackknife")
        next
      }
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
