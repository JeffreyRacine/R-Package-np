test_that("adaptive and query density radii reproduce repeated physical windows", {
  x <- c(-1.1,-.7,-.4,.03,.25,.31,.48,.91,1.7)
  g <- c(-.33,.21,.58);ct <- c(1L,2L,0L,1L,1L,0L,2L,1L,1L)
  for (kernel in c("uniform","epanechnikov","gaussian","beta")) {
    beta <- kernel=="beta";xx<-if(beta)plogis(x)*3-1 else x; gg<-if(beta)plogis(g)*3-1 else g
    for (ann in if(beta)c(TRUE,FALSE) else TRUE) {
      p <- list(order=seq_along(x), sorted=xx, grid=gg, kernel=kernel,rank=4L,ann=ann,
                bounds=if(beta)c(-1,2))
      repx <- rep(xx,ct)
      expected <- vapply(gg,function(at) {
        r <- if(ann)vapply(seq_along(repx),function(i)sort(abs(repx[-i]-repx[i]))[4],0)
             else sort(abs(repx-at))[4]
        layer <- function(h)switch(kernel,uniform=.5*(abs(repx-at)<h)/h,
          gaussian=dnorm((repx-at)/h)/h,epanechnikov=.75/sqrt(5)*pmax(0,1-((repx-at)/h)^2/5)/h,
          beta=dbeta((repx+1)/3,1+(at+1)/3*(3/h)^2,1+(2-at)/3*(3/h)^2)/3)
        mean(2*layer(r)-layer(sqrt(2)*r))
      },0)
      expect_equal(.np_udens_nn_two_scale(p,ct),expected,tolerance=1e-12)
    }
  }
  plan <- list(order=seq_along(x),sorted=x,grid=g,kernel="uniform",rank=3L,ann=TRUE)
  expect_error(.np_udens_nn_two_scale(plan,c(4L,0L,0L,0L,1L,1L,1L,1L,1L)),"zero or nonfinite")
})
