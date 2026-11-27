test_that("multivariate generalized-neighbour CDF uses the fitted ranks for every deletion", {
  x <- data.frame(a=c(-2,-1,0,1,2,4,5), b=c(-2,0,2,4,-1,1,3), c=c(1,-1,4,0,3,5,-2))
  k <- c(2L,3L,4L);g <- c(.5,-.25,1.5)
  make <- function(data,scale=1) {
    layers <- lapply(seq_along(k),function(j) {
      delta <- g[j]-data[[j]]
      h <- sort(abs(delta))[k[j]]
      pnorm(delta/(scale*h))
    })
    mean(Reduce(`*`,layers))
  }
  axes <- lapply(seq_along(k),function(j) {
    h <- sort(abs(g[j]-x[[j]]))[k[j]+0:1]
    .np_udist_dimension_gnn_axis(x[[j]],g[j],h[1L],h[2L],g[j]>median(x[[j]]))
  })
  row <- .np_udist_dimension_gnn_row(axes,nrow(x))
  literal <- vapply(seq_len(nrow(x)),function(i) {
    sample <- x[-i,,drop=FALSE]
    2*make(sample)-make(sample,sqrt(2))
  },numeric(1))
  expect_equal(row$first+row$offset,make(x),tolerance=1e-12)
  expect_equal(row$center+row$offset,2*make(x)-make(x,sqrt(2)),tolerance=1e-12)
  expect_equal(row$factor,-sqrt(6/7)*(literal-mean(literal)),tolerance=1e-12)
  expect_equal(.np_udist_dimension_gnn_row(rev(axes),nrow(x))$factor,row$factor,tolerance=1e-12)
})

test_that("joint binomial brackets preserve Bernoulli boundaries and ordering", {
  for(d in 3:5) {
    v <- .np_udist_dimension_gnn_bracket(0:100,100,d,.05)
    expect_true(all(is.finite(v)) && all(v[,1]<=v[,2]) && all(v[,1]>=0) && all(v[,2]<=1))
    expect_equal(c(v[1L,1L],v[101L,2L]),c(0,1))
    expect_true(all(diff(v[,1L])>=0) && all(diff(v[,2L])>=0))
  }
})
