test_that("complete generalized-NN delete-one factors agree with literal reduced CDF fits", {
  x <- c(-2,-1.1,-.7,-.4,-.15,.1,.41,.55,.83,1.2,1.5,1.8)
  y <- c(.8,.73,.11,.5,.91,.22,.3,.43,.83,.29,.35,.67)
  g <- c(-.5,.3,1.2);t <- c(.14,.35,.72);at<-as.matrix(expand.grid(ix=1:3,iy=1:3))
  for (ker in c("epanechnikov","beta")) {
    plan <- list(x=x,y=y,ox=order(x),oy=order(y),gx=g,gy=t,index=at,rank=c(4L,5L),
                 kernel=ker,cdf=TRUE,conditioning.kernel="gaussian",physical.span=1,
                 response=list(grid=t,kernel=ker,ann=FALSE,bounds=if(ker=="beta")c(0,1)))
    n <- length(x); d <- .np_conditional_gnn_donors(plan,rep(1L,n))
    cache <- .np_conditional_gnn_delete_layers(plan,d)
    f <- .np_conditional_gnn_delete_factor(plan,cache,seq_len(nrow(at)))
    ref <- vapply(seq_len(n),function(i){
      cnt<-rep(1L,n);cnt[i]<-0L;dd<-.np_conditional_gnn_donors(plan,cnt)
      2*.np_conditional_gnn_layer(plan,dd,1)-.np_conditional_gnn_layer(plan,dd,sqrt(2))
    },numeric(nrow(at)))
    expect_equal(f,-sqrt((n-1)/n)*(ref-rowMeans(ref)),tolerance=1e-12)
  }
})
test_that("the jackknife construction has its own law and preserves known beta CDF edges", {
  x<-seq(-1,1,length.out=91);y<-plogis(sin(x)+cos(18*x))
  b<-npcdistbw(y~x,regtype="lc",bwtype="generalized_nn",cykertype="beta",
       cykerbound="fixed",cykerlb=0,cykerub=1,bws=c(14,19),bandwidth.compute=FALSE)
  g<-data.frame(x=c(0,0),y=c(0,1))
  fit<-.np_conditional_ann_inference(b,x,y,g,199L,.05,TRUE,gaussian=TRUE,band="all")
  expect_equal(fit$center,c(0,1));expect_equal(fit$se,c(0,0));expect_identical(fit$B,0L)
  expect_equal(unname(fit$bands$simultaneous),cbind(c(0,1),c(0,1)))
  args<-list(x=b,errors="bootstrap",bootstrap="inid",center="bias-corrected",
    band="all",bias.control=np_conditional_bias_control("nearest-jackknife"),output="data",neval=5,B=99)
  expect_error(suppressWarnings(do.call(plot,args)),"nearest-jackknife")
})

test_that("conditional density delete-one factors use physical beta density units", {
  x <- seq(-1,1,length.out=29L); y <- plogis(sin(x)+cos(16*x))
  gx <- c(-.7,.15,.6); gy <- c(.08,.43,.81)
  plan <- list(x=x,y=y,ox=order(x),oy=order(y),gx=gx,gy=gy,
    index=as.matrix(expand.grid(ix=1:3,iy=1:3)),rank=c(6L,7L),kernel="beta",
    cdf=FALSE,conditioning.kernel="gaussian",physical.span=4)
  n <- length(y); original <- .np_conditional_gnn_donors(plan,rep(1L,n))
  f <- .np_conditional_gnn_delete_factor(plan,.np_conditional_gnn_delete_layers(plan,original),1:9)
  ref <- vapply(seq_len(n),function(i) {
    cnt <- rep(1L,n);cnt[i] <- 0L; d <- .np_conditional_gnn_donors(plan,cnt)
    plan$physical.span <- 1
    2*.np_conditional_gnn_layer(plan,d,1) - .np_conditional_gnn_layer(plan,d,sqrt(2))
  },numeric(9))
  expect_equal(f,-sqrt((n-1)/n)*(ref-rowMeans(ref))/4,tolerance=1e-11)
})
