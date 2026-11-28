test_that("the Gaussian log-quadratic equivalent kernel keeps its covariance", {
  z <- c(-1.4,-.35,.2,1)
  h <- c(.28,.17,.61,.24)
  F <- .np_udens_gnn_kernel_factor(z,h)
  equivalent <- function(u) (3-u^2)*dnorm(u)/2
  C <- vapply(seq_along(z),function(j)vapply(seq_along(z),function(i) {
    fit <- function(t) equivalent((t-z[i])/h[i])*equivalent((t-z[j])/h[j])
    integrate(fit,-Inf,Inf,rel.tol=1e-10)$value / (sqrt(h[i]*h[j])*27/(32*sqrt(pi)))
  },0.),numeric(length(z)))
  expect_equal(tcrossprod(F),C,tolerance=1e-10)
  expect_equal(.np_udens_gnn_kernel_factor(4*z-3,4*h),F,tolerance=1e-11)
})

test_that("Gaussian GNN calibrated bands use the fitted log-quadratic center", {
  x <- data.frame(x=seq(-1.5,1.5,length.out=101)^3)
  b <- npudensbw(dat=x,bwtype="generalized_nn",ckertype="gaussian",bws=9,
                 bandwidth.compute=FALSE)
  z <- suppressWarnings(plot(b,xdat=x,center="bias-corrected",errors="asymptotic",
       bias.control=np_udens_bias_control("pilot-range"),neval=9L,
       band="pointwise",output="data",random.seed=913L))
  f <- as.data.frame(z,panel=1L,target=1L,band="pointwise")
  p <- list(sorted=sort(x$x),grid=f$eval_1,rank=9L,order=order(x$x))
  mu <- .np_udens_gaussian_nn_value(p,rep.int(1L,nrow(x)))
  expect_equal(f$bias_corrected,mu,tolerance=1e-12)
  expect_equal(f$std_error,mu*sqrt(27/(16*sqrt(pi)*9)),tolerance=1e-12)
  expect_true(all(f$lower <= mu & f$upper >= mu))
})
