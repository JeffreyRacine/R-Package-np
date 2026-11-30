test_that("Gaussian pilot influence differentiates the donor weighted local fit", {
  x <- seq(-1, 1, length.out=29)
  y <- cos(.7+3*x) + .15*sin(8*x)
  direction <- sin(seq_along(x))
  direction <- direction-mean(direction)
  for (loo in c(FALSE, TRUE)) {
    actual <- .np_plot_lsq_linear_derivative(x,y,.34,loo)
    weighted.fit <- function(step) vapply(seq_along(x), function(i) {
      distance <- (x-x[i])/.34
      w <- exp(-distance^2/2)*(1+step*direction)
      if (loo) w[i] <- w[i]-1
      design <- cbind(1,distance)
      solve(crossprod(design,w*design),crossprod(design,w*y))[1]
    },numeric(1L))
    expect_equal(actual$value,weighted.fit(0),tolerance=1e-11)
    numeric.derivative <- (weighted.fit(1e-4)-weighted.fit(-1e-4))/2e-4
    expect_equal(drop(actual$derivative%*%direction),numeric.derivative,tolerance=1e-8)
  }
})
