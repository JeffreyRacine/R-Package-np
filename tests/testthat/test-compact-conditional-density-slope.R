test_that("compact response derivative uses its fitted response kernel and both local references", {
  x <- seq(-1,1,length.out=79L)
  y <- x^2+.23*sin(12*x)
  target <- data.frame(x=c(-.41,.26,.8),y=c(.22,.41,.72))
  h <- c(.32,.28)
  counts <- rep.int(1L,length(x))
  for (kernel in c("uniform","epanechnikov")) {
    ids <- seq_len(nrow(target))
    val <- .np_cdf_slope_layer(x,y,target$x,target$y,ids,ids,h,kernel,TRUE,density=TRUE)
    oracle <- function(w) vapply(ids,function(i){
      weights <- w*dnorm(x,target$x[i],h[1L])
      weights <- weights/sum(weights)
      u <- (y-target$y[i])/h[2L]
      dens <- if(kernel=="uniform") .5*(abs(y-target$y[i])<h[2L])/h[2L] else
        (.75/sqrt(5))*pmax(0,1-u^2/5)/h[2L]
      score <- (x-target$x[i])/h[1L]^2
      sum(weights*(score-sum(weights*score))*(dens-sum(weights*dens)))
    },0.)
    expect_equal(val$slope,oracle(counts),tolerance=1e-13)
    plus <- minus <- counts
    plus[34L] <- 1+1e-5; minus[34L] <- 1-1e-5
    expect_equal(val$factor[34L,],(oracle(plus)-oracle(minus))/2e-5,tolerance=1e-8)
    b <- npcdensbw(y~x,data=data.frame(x,y),regtype="lc",bws=rev(h),
                   bandwidth.compute=FALSE,cykertype=kernel)
    z <- .np_with_seed(234L,.np_cdf_slope_inference(b,x,y,target,99L,.05,
                                                    "all",pairs=TRUE,density=TRUE))
    expect_identical(names(z$critical),c("kernel","window"))
    expect_equal(z$original,val$slope,tolerance=1e-13)
    expect_true(all(z$bands$simultaneous[,1L]<=z$bands$pointwise[,1L] &
                    z$bands$simultaneous[,2L]>=z$bands$pointwise[,2L]))
  }
})
