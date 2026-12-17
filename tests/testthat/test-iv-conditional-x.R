test_that("direct IV holds numeric controls fixed in levels and slopes", {
  if ("npRmpi" %in% loadedNamespaces())
    skip("installed parallel controls exercise this route in a live pool")
  i <- seq_len(72L)
  x <- cos(i/3)
  z <- sin(i/5)+x/4
  w <- z+cos(i/2)/4
  y <- 1+2*z-0.5*x
  at <- c(7,3,7,10)
  ez <- z[at]+.03
  ex <- x[at]-.1
  for (method in c("landweber-fridman","tikhonov")) {
    bw <- npregivderivbw(y,z,w,x=x,nmulti=1L,method=method,
                         regularization="rule-of-thumb",starting.values=rep(2,length(i)))
    f <- npregivderiv(bw,zeval=ez,xeval=ex)
    expect_s3_class(f,"npregivderiv")
    expect_equal(f$phi.prime.eval,rep(2,length(at)),tolerance=1e-7)
    expect_equal(f$phi.eval,1+2*ez-.5*ex,tolerance=1e-7)
    op <- npregivderivhat(bw,zeval=ez,xeval=ex,output="operator")
    expect_equal(drop(op$apply(y))+op$offset(),f$phi.prime.eval,tolerance=1e-9)
    expect_equal(drop(crossprod(op$apply(y),ez)),
                 drop(crossprod(y,op$transpose(ez))),tolerance=1e-9)
    expect_true(is.na(f$conditional.support$identified))
  }
  expect_error(npregivderiv(y,z,w,x=w),"duplicating an excluded instrument")
})

test_that("separate smoothing includes the varying anchor in the level", {
  n <- 7L
  i <- seq_len(n)
  weight <- function(h) {
    K <- exp(-outer(i,i,"-")^2/h)
    K/rowSums(K)
  }
  H <- function(m) .np_iv_ad_rows(n,n,function(idx) m[idx,,drop=FALSE])
  T <- weight(3)
  A <- weight(1.2)
  S <- weight(6.2)
  o <- list(tr=list(T=H(T)),matched=FALSE,A=H(A),S=H(S))
  y <- cbind(sin(i),cos(i))
  expect_gt(max(abs((A-S)%*%T%*%y)),1e-3)
  expect_equal(.np_iv_x_rhs(o,y),A%*%y-S%*%(T%*%y),tolerance=1e-12)
  expect_equal(.np_iv_x_rhs(o,y,TRUE),crossprod(A-S%*%T,y),tolerance=1e-12)
})
