test_that("adaptive paired rows recompute donor radii using the repeated observations", {
  x <- c(-1,-.7,.1,.3,.7,.99); y <- c(.12,.4,.3,.7,.1,.8)
  plan <- list(x=x,y=y,ox=order(x),oy=order(y),gx=c(-.2,.4),gy=c(.2,.5),
               index=cbind(c(1L,2L),c(1L,2L)),rank=c(2L,2L),cdf=TRUE,kernel="uniform")
  counts <- c(1L,0L,2L,1L,1L,1L)
  d <- .np_conditional_ann_donors(plan,counts)
  xx <- rep(x,counts); yy <- rep(y,counts)
  r <- function(v,t) vapply(t,function(u)sort(abs(v-u))[3L],0)
  expect_identical(d$rx,r(xx,d$x)); expect_identical(d$ry,r(yy,d$y))
  one <- function(i,scale){
    rx<-r(xx,xx)*scale; ry<-r(yy,yy)*scale
    w<-dnorm((plan$gx[i]-xx)/rx)/rx
    F<-pmin(1,pmax(0,.5+.5*(plan$gy[i]-yy)/ry))
    sum(w*F)/sum(w)
  }
  val <- .np_conditional_ann_block(list(bsz=1L,value=matrix(counts,ncol=1L)),plan)
  expect_equal(drop(val),vapply(1:2,function(i)2*one(i,1)-one(i,sqrt(2)),0))
  expect_error(.np_conditional_ann_donors(plan,c(0L,0L,4L,1L,1L,0L)),"undefined physical")
  expect_error(.np_conditional_ann_workspace(1000000L,2500L,50L,50L,9999L,.05,2500L),"256 MiB")
})

test_that("conditional nearest-pairs plots retain explicit controls and all scopes", {
  set.seed(715L);x<-runif(80);d<-data.frame(x=x,y=rnorm(80,x,.4));entry<-.Random.seed
  b<-npcdistbw(y~x,data=d,bwtype="adaptive_nn",regtype="lc",cykertype="epanechnikov",
               bws=c(20,18),bandwidth.compute=FALSE)
  ar<-list(x=b,center="bias-corrected",errors="bootstrap",bootstrap="inid",interval="reference-pairs",
           band="all",output="data",bias.control=np_conditional_bias_control("nearest-pairs"),
           random.seed=79L,B=99L,neval=5L)
  z<-suppressWarnings(do.call(plot,ar));expect_identical(.Random.seed,entry)
  expect_identical(z$inference[[1L]]$components$pointwise$interval,"reference-pairs")
  f<-lapply(c("pointwise","simultaneous","bonferroni"),function(s)as.data.frame(z,panel=1L,target=1L,band=s))
  expect_true(all(f[[3]]$lower<=f[[2]]$lower & f[[2]]$lower<=f[[1]]$lower &
                  f[[3]]$upper>=f[[2]]$upper & f[[2]]$upper>=f[[1]]$upper))
  ar$boot.control<-np_boot_control(nonfixed="frozen")
  expect_error(do.call(plot,ar),"frozen");expect_identical(.Random.seed,entry)
})
