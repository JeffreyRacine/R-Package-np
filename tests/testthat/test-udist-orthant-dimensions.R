test_that("a mixed five-coordinate empirical reference has the joint threshold count",{
 n<-91L;v<-seq_len(n)/(n+1L)
 d<-data.frame(a=v,o=ordered(rep(1:4,length.out=n)),b=rev(v),u=ordered(rep(3:1,length.out=n)),c=v^2)
 b<-npudistbw(dat=d,bws=c(.13,.15,.17,.13,.11),ckertype="beta",ckerbound="fixed",
              ckerlb=rep(0,3),ckerub=rep(1,3),bandwidth.compute=FALSE)
 p<-.np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid","pairs-percentile")
 g<-d[c(2,38,75,91),];g[1,"b"]<-0;g[nrow(g),c("a","b","c")]<-1
 g$o[nrow(g)]<-tail(levels(d$o),1);g$u[nrow(g)]<-tail(levels(d$u),1)
 fit<-.np_with_seed(871L,.np_udist_orthant_inference(p,g,.05,199L,c("pointwise","simultaneous","bonferroni")))
 expect_identical(fit$settings$structural.endpoints,c(1L,4L))
 expect_equal(fit$center[c(1,4)],c(0,1))
 for(i in c(2L,3L)){
  count<-sum(Reduce("&",lapply(names(d),function(key)d[[key]]<=g[[key]][i])))
  cp<-binom.test(count,n)$conf.int;pt<-fit$intervals$pointwise[i,,1L]
  expect_true(pt[1L]<=cp[1L]+1e-12 && pt[2L]>=cp[2L]-1e-12)
 }
 valid.order<-g;valid.order$u<-factor(as.character(g$u),levels=levels(g$u))
 expect_error(.np_udist_orthant_inference(p,valid.order,.05,199L,"pointwise"),"invalid orthant")
})
