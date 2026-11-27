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

test_that("literal joint CDF standard errors admit only central median slices", {
  x <- data.frame(a=1:21, b=21:1, c=c(11:21,1:10))
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    bw <- npudistbw(dat=x, bwtype="generalized_nn", ckertype=kernel, bws=c(4,5,6), bandwidth.compute=FALSE)
    literal <- .np_udist_orthant_prepare(bw,x,"bias-corrected","asymptotic",NULL,NULL,"pmzsd")
    g <- data.frame(a=c(3,11,19), b=11, c=11)
    run <- function(grid,scope="pointwise") .np_udist_dimension_gnn_inference(literal,grid,.05,99L,scope)
    valid <- run(g)
    expect_identical(valid$settings$draws,0L)
    expect_equal(literal$normal.domain[,1],c(3,11,19))
    expect_error(run(transform(g,a=a-1)), "10th and 90th")
    expect_error(run(transform(g,b=b+1)), "median slice")
    expect_error(run(g,"simultaneous"), "pointwise")
  }
})

test_that("compact joint CDF rows retain fitted radii and exact deleted integrals", {
  x <- data.frame(a=c(-2,-1,-.1,0,.7,1,2), b=c(1,-1,0,-2,1.25,.5,3),
                  c=c(1,4,-1,2.5,3,0,5))
  g <- c(.5,-.25,1.5)
  k <- c(2L,3L,4L)
  for (kernel in c("uniform","epanechnikov")) {
    cdf <- if (kernel=="uniform") function(z) punif(z,-1,1) else .np_conditional_epan_cdf
    axes <- lapply(seq_along(k),function(j) {
      v <- x[[j]]
      h <- sort(abs(g[j]-v))[k[j]+0:1]
      .np_udist_dimension_gnn_axis(v,g[j],h[1L],h[2L],g[j]>median(v),cdf)
    })
    row <- .np_udist_dimension_gnn_row(axes,nrow(x))
    direct <- function(sample,scale) {
      weights <- lapply(seq_along(k),function(j) {
        delta <- g[j]-sample[[j]]
        z <- delta/(scale*sort(abs(delta))[k[j]])
        if (kernel=="uniform") return(pmin(1,pmax(0,(z+1)/2)))
        z <- pmin(1,pmax(-1,z/sqrt(5)))
        .5+.75*z-.25*z^3
      })
      mean(Reduce(`*`,weights))
    }
    corrected <- function(sample) 2*direct(sample,1)-direct(sample,sqrt(2))
    deleted <- vapply(seq_len(nrow(x)),function(i) corrected(x[-i,,drop=FALSE]),0.)
    expect_equal(row$first+row$offset,direct(x,1),tolerance=1e-12)
    expect_equal(row$center+row$offset,corrected(x),tolerance=1e-12)
    expect_equal(row$factor,-sqrt(6/7)*(deleted-mean(deleted)),tolerance=1e-12)
  }
})
