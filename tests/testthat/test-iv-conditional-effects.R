test_that("direct IV differences share an anchored conditional surface", {
  skip_on_cran()
  i <- seq_len(60L)
  d <- data.frame(y=cos(.5*i)+i%%7, z=ordered(i%%3), w=factor(i%%5),x=factor(i%%2))
  for (solver in c("landweber-fridman","tikhonov")) {
    fit <- npregivderiv(y~z|w|x, data=d, method=solver, nmulti=1L, se=TRUE)
    bw <- npregivderivbw(fit)
    for (h in split(i,d$x)) {
      at <- h[match(levels(d$z),d$z[h])]
      expect_equal(mean(fit$phi[h]),mean(d$y[h]),tolerance=1e-10)
      expect_equal(fit$phi.prime[at[-1L]],diff(fit$phi[at]),tolerance=1e-10)
      expect_equal(fit$phi.prime.se[at[1]],fit$phi.prime.se[at[2]])
    }
    j <- c(1L,6L,6L,12L)
    op <- npregivderivhat(bw,zeval=d[j,"z",drop=FALSE],xeval=d[j,"x",drop=FALSE],
                          output="operator")
    expect_null(dim(op$offset()))
    expect_equal(drop(op$apply(d$y))+op$offset(),fit$phi.prime[j],tolerance=1e-9)
    expect_equal(sum(op$apply(d$y)*j),sum(d$y*op$transpose(j)),tolerance=1e-9)
  }
})

test_that("a constant X preserves the scalar direct inverse", {
  skip_on_cran()
  w <- seq(-1,1,length.out=28L)
  z <- .7*w+.23*sin(seq_along(w))
  y <- cos(1.4*z)+.2*sin(seq_along(w))
  x <- factor(rep("A",length(y)),levels=c("A","B"))
  f <- npregivderiv(y,z,w,nmulti=1L,se=TRUE)
  g <- npregivderiv(y,z,w,x=x,nmulti=1L,se=TRUE)
  expect_equal(f$phi,g$phi,tolerance=1e-9)
  expect_equal(f$phi.prime.se,g$phi.prime.se,tolerance=1e-9)
  expect_identical(f$selection,npregivderivbw(g)$selection$strata[[1L]])
  expect_error(npregivderivhat(g,zeval=z[1L],xeval=factor('B',levels=levels(x))),"xeval|factor|structural|profile")
})
