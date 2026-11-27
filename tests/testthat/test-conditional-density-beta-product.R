test_that("beta response product moments integrate on the physical support", {
 bounds<-c(4,7);y<-c(4.4,5.2,6.6);g<-5.1;h<-.58;w<-diff(bounds)
 p<-.np_conditional_beta_density_plan(y,g,h,bounds)
 jump<-.np_conditional_beta_density_moments(p,1L)
 vals<-vapply(y,function(d){
  fun<-function(z,k,at) dbeta((z-4)/w,1+(at-4)/w*(w/k)^2,1+(7-at)/w*(w/k)^2)/w
  integ<-function(f)integrate(function(z)f(z)*fun(z,h,d),4,7,rel.tol=1e-10)$value
  f<-function(z)fun(z,h/sqrt(2),g);m<-function(z)fun(z,h,g);a<-integ(f);b<-integ(m)
  c(a,b,integ(function(z)(f(z)-a)^2),integ(function(z)(m(z)-b)^2),integ(function(z)(f(z)-a)*(m(z)-b)))
 },numeric(5L))
 expect_equal(t(do.call(cbind,unname(jump))),vals,tolerance=2e-10,ignore_attr=TRUE)
 p<-.np_conditional_beta_density_plan(y,g,1e-6,bounds)
 expect_error(.np_conditional_beta_density_moments(p,1L),"moment precision")
})
test_that("beta conditional density joint draws retain the actual paired rows", {
 i<-seq_len(71L);d<-data.frame(x=.5+.44*sin(.42*i),y=4+3*plogis(cos(.7*i)+sin(.42*i)))
 h<-c(.59,.18);bw<-function(dd,k)npcdensbw(y~x,data=dd,bws=h*k,cxkerbound="fixed",cxkerlb=0,cxkerub=1,
  cykertype="beta",cykerbound="fixed",cykerlb=4,cykerub=7,bandwidth.compute=FALSE)
 b<-bw(d,1);ex<-data.frame(x=c(.34,.57,.34));ey<-data.frame(y=c(5.3,5.8,5.3))
 calc<-function(band,paired=FALSE).np_conditional_smooth_density(b,d["x"],d["y"],ex,ey,.05,band,39L,paired)
 p<-calc("pmzsd");bon<-calc("bonferroni");expect_identical(bon$grid.size,2L)
 expect_equal(bon$bands$bonferroni[,2L],p$center+qnorm(1-.05/4)*p$se,tolerance=1e-12)
 set.seed(141L);v<-calc("simultaneous",TRUE);set.seed(141L);C<-rmultinom(39L,nrow(d),rep(1/nrow(d),nrow(d)))
 fn<-function(dd,k)as.numeric(fitted(npcdens(bws=bw(dd,k),txdat=dd["x"],tydat=dd["y"],exdat=ex,eydat=ey)))
 expect_equal(p$original,fn(d,1),tolerance=5e-10)
 expect_equal(p$center,2*fn(d,1/sqrt(2))-fn(d,1),tolerance=5e-10)
 maxima<-apply(C,2,function(cc){dd<-d[rep(i,cc),,drop=FALSE];max(abs(2*fn(dd,1/sqrt(2))-fn(dd,1)-p$center)/p$se)})
 expect_equal(v$critical,unname(quantile(maxima,.95,type=1)),tolerance=2e-9)
 expect_equal(v$bands$simultaneous[,2L],p$center+v$critical*p$se,tolerance=1e-12)
 expect_error(calc("all"),"beta responses require")
 expect_error(calc("simultaneous"),"beta responses require")
})
