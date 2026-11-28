test_that("declared finite uniform density blocks use bounded recomputed radii", {
  n <- 76L
  d <- data.frame(x=((seq_len(n)^2)+.25*seq_len(n))/(n+2)^2)
  getp <- function(type,law,mode="fixed",bound=c(0,1),kernel="uniform",trim=.1){
    a <- list(dat=d,bws=13L,bwtype=type,ckertype=kernel,ckerbound=mode,bandwidth.compute=FALSE)
    if(mode=="fixed"){a$ckerlb<-bound[1L];a$ckerub<-bound[2L]}
    b <- do.call(npudensbw,a)
    as.data.frame(suppressWarnings(plot(b,xdat=d,center="bias-corrected",errors="bootstrap",
      bootstrap=law,interval="normal-sd",band="pointwise",bias.control=np_udens_bias_control("pilot-range"),
      boot.control=np_boot_control(blocklen=4L),random.seed=309L,B=63L,neval=5L,xtrim=trim,output="data")))
  }
  for(type in c("adaptive_nn","generalized_nn"))for(law in c("fixed","geom")){
    v <- getp(type,law);g<-v$eval_1;ann<-type=="adaptive_nn"
    eval.sample <- function(x){
      radius <- function(t) sort(abs(t-x),partial=13L+ann)[13L+ann]
      r <- vapply(if(ann)x else g,radius,0.)
      vapply(seq_along(g),function(j){
        base<-if(ann)r else r[j]
        origin<-if(ann)x else g[j]
        density<-function(h)mean((abs(g[j]-x)<h)/(pmin(1,origin+h)-pmax(0,origin-h)))
        2*density(base)-density(sqrt(2)*base)
      },0.)
    }
    ct <- .np_with_seed(309L,.np_bias_process_innovations(n,1L,63L,63L,law,4L)+1L)
    sd.draw <- apply(vapply(seq_len(63L),function(j)eval.sample(rep(d$x,ct[,j])),numeric(length(g))),1L,sd)
    expect_equal(v$bias_corrected,eval.sample(d$x),tolerance=1e-10)
    expect_equal(v$std_error,sd.draw,tolerance=1e-10)
    expect_equal(v$lower,v$bias_corrected-qnorm(.975)*sd.draw,tolerance=1e-10)
    expect_equal(v$upper,v$bias_corrected+qnorm(.975)*sd.draw,tolerance=1e-10)
  }
  expect_error(getp("adaptive_nn","fixed","range"),"ordered nearest-neighbour density")
  expect_error(getp("generalized_nn","geom",bound=c(0,Inf)),"ordered nearest-neighbour density")
  expect_error(getp("adaptive_nn","fixed",kernel="gaussian"),"ordered nearest-neighbour density")
  expect_error(getp("adaptive_nn","fixed",trim=0),"deciles")
})
