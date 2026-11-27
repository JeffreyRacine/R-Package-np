test_that("pointwise CDF normal intervals use the SD of complete block draws", {
  x <- sin(seq_len(96)*.61)+.19*cos(seq_len(96)*.27)
  for (k in c("gaussian","epanechnikov","uniform","beta")) {
    d <- data.frame(x=if(k=="beta") plogis(x) else x)
    arg <- list(dat=d,bws=.17,bandwidth.compute=FALSE,ckertype=k)
    if(k=="beta") arg <- c(arg,list(ckerbound="fixed",ckerlb=0,ckerub=1))
    b <- do.call(npudistbw,arg)
    for(law in c("fixed","geom")){
      s <- 53L; B <- 67L; L <- 4L
      opts <- list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",bootstrap=law,
            band="pointwise",interval="normal-sd",neval=6L,xtrim=.1,random.seed=s,B=B,
            boot.control=np_boot_control(blocklen=L),bias.control=np_udist_bias_control("block-reference"),output="data")
      pd <- suppressWarnings(do.call(plot,opts)); got <- as.data.frame(pd)
      expect_identical(pd$inference[[1L]]$components$pointwise$interval,"normal-sd")
      ct <- .np_with_seed(s,.np_bias_process_innovations(nrow(d),1L,B,B,law,L)+1)
      rows <- .np_udist_bc_rows(.np_udist_bc_prepare(b,d,allow.compact=TRUE),data.frame(x=got$eval_1))
      boot <- vapply(seq_len(B),function(i)
        rowMeans(rows$corrected[,rep(seq_len(nrow(d)),ct[,i]),drop=FALSE]),numeric(nrow(got)))
      expect_equal(got$std_error,apply(boot,1L,sd),tolerance=1e-11)
      expect_equal(got$lower,rowMeans(rows$corrected)-qnorm(.975)*apply(boot,1L,sd),tolerance=1e-11)
      expect_equal(got$upper,got$bias_corrected+qnorm(.975)*got$std_error,tolerance=1e-12)
      opts$xtrim <- 0
      expect_error(suppressWarnings(do.call(plot,opts)),"deciles")
    }
  }
})
