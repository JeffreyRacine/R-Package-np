test_that("BH kernels preserve individual donors on repeated joint support", {
  v <- c(0,.25,.25+.Machine$double.eps,1)
  x <- rep(v,3L)
  z <- ordered(rep(c("1","4","4","7"),3L),levels=c("1","2","4","7"))
  i <- c(7L,12L,5L,2L,7L)
  map <- .np_bh_profiles(list(x,z),length(x))
  expect_identical(map$at,1:4)
  expect_identical(x[map$at][map$key],x)
  expect_identical(z[map$at][map$key],z)
  expect_null(.np_bh_profiles(list(x,seq_along(x)),length(x)))
  expect_null(.np_bh_profiles(list(z),length(x)))
  expect_null(.np_bh_profiles(list(x[1:7]),7L))
  expect_identical(.np_bh_profiles(list(x[1:8]),8L)$at,1:4)
  expect_identical(.np_bh_profiles(list(x[1:9]),9L)$at,1:4)
  for (order in c(2L,4L,6L)) {
    ref <- .np_bh_kernel(x[i],x,.63,order=order)
    got <- .np_bh_rows(list(x,z),i,length(x),.63,order=order)
    expect_identical(got,ref * outer(as.integer(z[i]),as.integer(z),"=="))
    expect_identical(.np_bh_rows(list(x),i[1L],length(x),.63,order=order),
                     ref[1L,,drop=FALSE])
  }
  # Leave out one observation, not its profile.
  y <- sin(seq_along(x))
  got <- .np_bh_loo(y,list(x),i,.63,2L)
  dense <- .np_bh_kernel(x[i],x,.63)
  dense[cbind(seq_along(i),i)] <- 0
  expect_equal(got$e,y[i]-drop(dense %*% y)/rowSums(dense),tolerance=1e-12)
})
