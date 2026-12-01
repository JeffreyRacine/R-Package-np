test_that("joint bounded hats and refits retain their support", {
 set.seed(271136);n<-42L;d<-data.frame(x=rnorm(n),u=factor(rep(0:1,n/2)),z=runif(n),y=rnorm(n))
 for(bound in c("range","fixed"))for(bt in c("fixed","generalized_nn","adaptive_nn"))for(type in c("lc","ll","lp")){
  args<-list(xdat=d["x"],ydat=d$y,zdat=d[c("z","u")],regtype=type,bwtype=bt,ckerbound=bound,bws=c(if(bt=="fixed").31 else 15,.2),plmethod="joint.cv",bandwidth.compute=FALSE)
  if(bound=="fixed"){args$ckerlb<-0;args$ckerub<-1}
  if(type=="lp")args$degree<-2L
  b<-do.call(npplregbw,args);f<-npplreg(b)
  H<-npplreghat(b,output="matrix")
  expect_equal(drop(H %*% d$y), fitted(f), tolerance = 1e-9)
  d2<-d;d2$z<-.1+.8*d$z;f2<-npplreg(b,txdat=d2["x"],tydat=d2$y,tzdat=d2[c("z","u")])
  a2<-args;a2$zdat<-d2[c("z","u")]
  ref<-npplreg(do.call(npplregbw,a2))
  stopifnot(identical(coef(f2),coef(ref)),identical(f2$bws$smoother$ckerlb,ref$bws$smoother$ckerlb))
  out<-tryCatch(predict(f,exdat=d["x"][1,,drop=FALSE],ezdat=transform(d[1,c("z","u")],z=1.1)),error=identity)
  stopifnot(inherits(out,"error"),grepl("bounds",conditionMessage(out)))
 }
})
