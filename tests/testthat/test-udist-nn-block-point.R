test_that("block SD uses the refitted neighbour radii of the resampled observations", {
  n <- 44L
  x <- sin(seq_len(n)*.29)+seq_len(n)/80
  for (kind in c("generalized_nn","adaptive_nn")) for (law in c("fixed","geom")) {
    d <- data.frame(x=x);rank <- 9L
    b <- npudistbw(dat=d,bwtype=kind,bws=rank,bandwidth.compute=FALSE)
    args <- list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",bootstrap=law,
      bias.control=np_udist_bias_control("block-reference"),boot.control=np_boot_control(blocklen=4L),
      interval="normal-sd",band="pointwise",xtrim=.1,neval=5L,B=67L,random.seed=704L,output="data")
    pd <- suppressWarnings(do.call(plot,args));v <- as.data.frame(pd);g <- v$eval_1
    cnt <- .np_with_seed(704L,.np_bias_process_innovations(n,1L,67L,67L,law,4L)+1)
    refit <- function(sample) {
      donor <- if (kind=="adaptive_nn")
        vapply(sample,function(xi) sort(abs(sample-xi),partial=rank+1L)[rank+1L],0)
      vapply(g,function(t) {
        h <- if (kind=="adaptive_nn") donor else rep(sort(abs(sample-t),partial=rank)[rank],n)
        pos <- h>0;u <- (t-sample[pos])/h[pos]
        (sum(pnorm(u)+.5*u*dnorm(u))+sum(t>sample[!pos])+.5*sum(t==sample[!pos]))/n
      },0)
    }
    Z <- vapply(seq_len(67L),function(j)refit(rep(x,cnt[,j])),numeric(length(g)))
    mu <- refit(x);se <- apply(Z,1L,sd)
    expect_equal(v$bias_corrected,mu,tolerance=1e-11)
    expect_equal(v$std_error,se,tolerance=1e-11)
    expect_equal(v$lower,mu-qnorm(.975)*se,tolerance=1e-11)
    expect_equal(v$upper,mu+qnorm(.975)*se,tolerance=1e-11)
    expect_error(suppressWarnings(do.call(plot,modifyList(args,list(xtrim=0)))),"deciles")
  }
})
