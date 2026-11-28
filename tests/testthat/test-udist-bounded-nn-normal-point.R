test_that("scalar bounded CDF normal intervals use the actual selected uncertainty law", {
  set.seed(2121)
  X <- data.frame(x=rbeta(97,2,3))
  control <- np_udist_bias_control("orthant-envelope")
  for(type in c("adaptive_nn","generalized_nn")){
    b <- npudistbw(dat=X,bws=15L,bwtype=type,ckertype="uniform",ckerbound="fixed",
      ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
    for(pairs in c(FALSE,TRUE)){
      opts <- list(x=b,xdat=X,neval=7L,output="data",center="bias-corrected",band="pointwise",
        bias.control=control,errors=if(pairs)"bootstrap" else "asymptotic",random.seed=331L,xtrim=.1)
      if(pairs){opts$B<-199L;opts$bootstrap<-"inid"}
      invoke <- function(interval,trim=.1){
        opts$interval<-interval;opts$xtrim<-trim;suppressWarnings(do.call(plot,opts))
      }
      seed <- .Random.seed
      literal <- invoke("normal-sd")
      protected <- invoke("symmetric-sd")
      l <- as.data.frame(literal);p<-as.data.frame(protected)
      expect_identical(.Random.seed,seed)
      expect_identical(l$estimate,p$estimate)
      expect_identical(l$bias_corrected,p$bias_corrected)
      expect_identical(l$std_error,p$std_error)
      expect_equal(l$lower,l$bias_corrected-qnorm(.975)*l$std_error,tolerance=1e-14)
      expect_equal(l$upper,l$bias_corrected+qnorm(.975)*l$std_error,tolerance=1e-14)
      expect_identical(literal$inference[[1L]]$draws,if(pairs)199L else 0L)
      expect_error(invoke("normal-sd",0),"10th and 90th")
    }
  }
})
