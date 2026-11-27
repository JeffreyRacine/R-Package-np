test_that("adaptive density block SD refits donor radii and retains physical units", {
  x <- seq_len(72L)/12+.3*sin(seq_len(72L))
  args <- function(d,h=13L,law="fixed",k="gaussian") {
    b <- npudensbw(dat=d,bws=h,bwtype="adaptive_nn",ckertype=k,bandwidth.compute=FALSE)
    list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",bootstrap=law,interval="normal-sd",band="pointwise",
      bias.control=np_udens_bias_control("pilot-range"),boot.control=np_boot_control(blocklen=5L),B=67L,
      random.seed=904L,xtrim=.1,neval=5L,output="data")
  }
  getp <- function(a) as.data.frame(suppressWarnings(do.call(plot,a)))
  for(law in c("fixed","geom")){
   d <- data.frame(x=x);z <- args(d,law=law);v <- getp(z);g <- v$eval_1
   evaluate <- function(obs) {
     radius<-vapply(obs,function(a)sort(abs(obs-a),partial=14L)[14L],0)
     vapply(g,function(t)mean(2*dnorm(t,obs,radius)-dnorm(t,obs,sqrt(2)*radius)),0)
   }
   counts <- .np_with_seed(904L,.np_bias_process_innovations(length(x),1L,67L,67L,law,5L)+1)
   draws <- vapply(seq_len(67L),function(j)evaluate(rep(x,counts[,j])),numeric(length(g)))
   expect_equal(v$bias_corrected,evaluate(x),tolerance=1e-10)
   expect_equal(v$std_error,apply(draws,1L,sd),tolerance=1e-10)
   expect_equal(v$upper,v$bias_corrected+qnorm(.975)*v$std_error,tolerance=1e-12)
   w <- getp(args(data.frame(x=4*x+3),law=law))
   expect_equal(w$lower*4,v$lower,tolerance=1e-9)
   expect_error(getp(modifyList(z,list(xtrim=0))),"deciles")
   expect_error(getp(modifyList(z,list(boot.control=np_boot_control(blocklen=5L,nonfixed="frozen")))),"exact")
   expect_error(getp(args(d,2L,law)),"count above two")
  }
})
