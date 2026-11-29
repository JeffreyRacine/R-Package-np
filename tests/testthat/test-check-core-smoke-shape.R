test_that("the public constrained slope is the derivative of predictions", {
  x <- seq(-1,1,length.out=23)
  y <- 2 + sin(3*x)
  fit <- npreg(npregbw(xdat=data.frame(x),ydat=y,bws=.42,regtype="ll",bandwidth.compute=FALSE))
  grid <- c(-.4,.12,.55)
  sc <- shape.constrain(fit,at="grid",grid=grid,bounds=list(list(s=1,upper=.4)))
  delta <- 1e-5
  level <- function(z) predict(sc,newdata=data.frame(x=z))
  slope <- (level(grid+delta)-level(grid-delta))/(2*delta)
  expect_true(all(slope<=.4+1e-8))
  expect_equal(predict(sc,component=TRUE,grid=grid,gradient.order=1),slope,tolerance=1e-7)
})
