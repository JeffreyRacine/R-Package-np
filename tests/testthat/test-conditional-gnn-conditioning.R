test_that("generalized conditioning weights keep exact support faces and beta orientation", {
  x <- c(.1,.2,.55,.72,.91)
  grid <- c(.1,.45,.9); rad <- c(.17,.25,.10)
  d <- list(x=x,y=seq(.2,.8,length.out=5),counts=c(2L,1L,1L,3L,1L),rx=rad,ry=.16)
  p <- list(gx=grid,gy=.4,rank=c(3L,3L),cdf=FALSE,index=cbind(seq_along(grid),1L),
            kernel="gaussian",physical.span=1)
  for (kind in c("gaussian","epanechnikov","uniform","beta")) {
    p$conditioning.kernel <- kind
    actual <- .np_conditional_gnn_layer(p,d,1,weights=TRUE)$w
    ref <- vapply(seq_along(grid),function(j){
      delta <- x-grid[j];u <- delta/rad[j]
      den <- switch(kind,gaussian=dnorm(u),uniform=.5*(abs(delta)<rad[j]),
             epanechnikov=.75/sqrt(5)*pmax(0,1-u^2/5),
             beta=dbeta(x,1+grid[j]/rad[j]^2,1+(1-grid[j])/rad[j]^2))
      a <- d$counts*den; a/sum(a)
    },numeric(length(x)))
    expect_equal(unname(actual),unname(ref),tolerance=1e-13)
  }
  p$conditioning.kernel <- "uniform";p$gx<-c(-1,3,4)
  expect_error(.np_conditional_gnn_layer(p,d,1),"unresolved conditioning mass")
})
