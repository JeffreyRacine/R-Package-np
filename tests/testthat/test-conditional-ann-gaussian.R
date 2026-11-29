test_that("Gaussian adaptive paired rows match literal repeated Gaussian mixtures", {
  x <- c(-1.37,-.8,-.15,.16,.52,1.41)
  y <- c(.22,-.53,.19,.85,1.9,-.61)
  target <- list(gx=c(-.48,.6),gy=c(-.13,.53))
  counts <- c(1L,0L,2L,1L,1L,1L)
  repeated.x <- rep(x,counts); repeated.y <- rep(y,counts)
  radius <- function(v) vapply(v,function(t) sort(abs(v-t))[3L],numeric(1))
  for (cdf in c(FALSE,TRUE)) {
    p <- c(list(x=x,y=y,ox=order(x),oy=order(y),index=cbind(1:2,1:2),
                rank=c(2L,2L),cdf=cdf,kernel="gaussian"),target)
    absolute <- function(i,scale){
      rx <- radius(repeated.x)*scale; ry <- radius(repeated.y)*scale
      w <- dnorm((target$gx[i]-repeated.x)/rx)/rx
      u <- (target$gy[i]-repeated.y)/ry
      response <- if (cdf) pnorm(u) else dnorm(u)/ry
      sum(w*response)/sum(w)
    }
    expected <- vapply(1:2,function(i)2*absolute(i,1)-absolute(i,sqrt(2)),numeric(1))
    actual <- .np_conditional_ann_block(list(bsz=1L,value=matrix(counts,ncol=1L)),p)
    expect_equal(drop(actual),expected,tolerance=1e-13)
  }
})
