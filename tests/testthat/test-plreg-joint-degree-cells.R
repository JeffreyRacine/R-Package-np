test_that("joint degree cells reproduce a manual bandwidth search at each degree", {
 set.seed(78194);n<-48L
 d<-data.frame(x=rnorm(n),z=runif(n),v=factor(rep(0:1,n/2)));d$y<-.8*d$x+sin(5*d$z)+rnorm(n,sd=.3)
 a<-list(formula=y~x|z+v,data=d,regtype="lp",bernstein.basis=TRUE,plmethod="joint.cv",nmulti=1L,nomad.opts=list(MAX_BB_EVAL=8L))
 manual<-lapply(0:2,function(g)do.call(npplregbw,c(a,list(degree=g))))
 vals<-vapply(manual,function(b)b$search$objective,0.)
 for(m in c("exhaustive","coordinate")){
  b<-do.call(npplregbw,c(a,list(degree.select=m,search.engine="cell",degree.min=0,degree.max=2,degree.verify=TRUE)))
  info<-b$search$degree.search
  stopifnot(info$certified,info$n.unique==3,abs(b$search$objective-min(vals))<1e-12,
    identical(b$smoother$degree,manual[[which.min(vals)]]$smoother$degree),
    b$search$evaluations==sum(vapply(manual,function(c)c$search$evaluations,0.)),abs(npplreg(b)$fval-min(vals))<1e-12)
  expect_equal(b$search$objective, min(vals), tolerance = 1e-12)
 }
})
