test_that("smoothed corrected donor SD uses the fitted Gaussian pilot", {
  x <- c(-1.2, -.4, -.1, .3, .8, 1.1)
  state <- list(x=data.frame(x),h=.5)
  grid <- data.frame(x=c(-.8,.2,.7))
  integral <- function(g) {
    u <- (g-x)/state$h
    moment <- function(power) integrate(function(j)
      vapply(j, function(t) {
        z <- u-t
        mean((dnorm(z)*(1.5-z^2/2)/state$h)^power)*dnorm(t)
      }, 0.), -12, 12, rel.tol=1e-11)$value
    sqrt((moment(2L)-moment(1L)^2)/length(x))
  }
  expect_equal(.np_density_smoothed_sd(state, grid, 1L),
               vapply(grid$x, integral, 0.), tolerance=1e-9)
})

test_that("fitted marginal density forwards the smoothed SD interval", {
  dat <- data.frame(x=seq(-2, 2, length.out=57L))
  bw <- npudensbw(dat=dat,bws=.4,bandwidth.compute=FALSE)
  fit <- npudens(bws=bw,tdat=dat)
  args <- list(errors="asymptotic",center="bias-corrected",band="pointwise",
               interval="smoothed-sd",output="data",neval=5L)
  result <- do.call(plot,c(list(x=fit),args))
  expect_identical(result$inference[[1L]]$construction,"donor-smoothed-sd")
  expect_equal(result$panels[[1L]]$values$std_error,
               do.call(plot,c(list(x=bw),args))$panels[[1L]]$values$std_error)
  for (law in c("fixed", "geom", "wild")) {
    req <- modifyList(args, list(x=fit, errors="bootstrap", bootstrap=law))
    expect_error(do.call(plot, req), "smoothed-sd|bootstrap")
  }
  cdf <- npudist(bws=npudistbw(dat=dat,bws=.4,bandwidth.compute=FALSE),tdat=dat)
  expect_error(do.call(plot, c(list(x=cdf),args)), "interval")
})
