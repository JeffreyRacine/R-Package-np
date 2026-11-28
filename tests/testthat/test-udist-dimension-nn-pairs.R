test_that("multivariate CDF pairs recompute physical query radii on repeated rows", {
  d <- data.frame(a=c(-2,-1,0,.4,1.5,2,3,5),b=c(-1,3,-2,2,4,0,1,6),
                  c=c(4,2,-3,.2,1,-1,5,6))
  g <- data.frame(a=c(-.24,.6,2.4),b=c(.4,3.6,.7),c=c(1.2,4.5,.3))
  k<-c(3L,4L,5L); counts<-c(2L,1L,0L,0L,2L,1L,1L,1L)
  for(kernel in c("gaussian","epanechnikov","uniform")) {
    bw<-npudistbw(dat=d,bwtype="generalized_nn",ckertype=kernel,bws=k,bandwidth.compute=FALSE)
    st<-.np_udist_orthant_prepare(bw,d,"bias-corrected","bootstrap","inid","pairs-percentile","all")
    plan<-.np_udist_joint_nn_plan(st,g)
    val<-.np_udist_joint_nn_value(plan,counts) + as.numeric(rowSums(plan$upper)==3L)
    row<-rep(seq_len(nrow(d)),counts)
    cdf<-switch(kernel,gaussian=pnorm,epanechnikov=.np_conditional_epan_cdf,uniform=function(u)punif(u,-1,1))
    want<-vapply(seq_len(nrow(g)),function(i) {
      layers<-lapply(seq_along(d),function(j){
        delta<-g[[j]][i]-d[[j]][row]
        delta/sort(abs(delta))[k[j]]
      })
      smooth<-function(sc)mean(Reduce(`*`,lapply(layers,function(z)cdf(z/sc))))
      2*smooth(1)-smooth(sqrt(2))
    },0.)
    expect_equal(val,want,tolerance=1e-11)
    perm<-c(3L,1L,2L)
    bp<-npudistbw(dat=d[perm],bwtype="generalized_nn",ckertype=kernel,bws=k[perm],bandwidth.compute=FALSE)
    pp<-.np_udist_orthant_prepare(bp,d[perm],"bias-corrected","bootstrap","inid","pairs-percentile","all")
    plan2<-.np_udist_joint_nn_plan(pp,g[perm])
    expect_equal(.np_udist_joint_nn_value(plan2,counts),val-as.numeric(rowSums(plan$upper)==3L),tolerance=1e-11)
    bad<-.np_udist_joint_nn_plan(st,d[1L,,drop=FALSE])
    draw<-function(start,end) matrix(c(3L,1L,0L,0L,1L,1L,1L,1L),8L,1L)
    expect_error(.np_udist_joint_nn_check_draw(st,bad,draw)(1L,1L),"zero literal")
  }
})
