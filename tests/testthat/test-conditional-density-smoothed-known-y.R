test_that("bounded density moments use distinct query and donor normalizations", {
  for(bounds in list(c(0,1),c(0,Inf),c(-Inf,1))){
    y <- c(.06,.55,.9); t <- .15; h <- .27
    mass <- function(a,s) pnorm((bounds[2L]-a)/s)-pnorm((bounds[1L]-a)/s)
    m <- .np_conditional_trunc_density_moments(t,y,h,bounds,mass(y,h))
    ref <- vapply(y,function(v){
      # Integrate on donor-standardized coordinates at fixed finite cutoffs.
      w <- function(u) dnorm(u)/mass(v,h)
      f <- function(u) dnorm(t,v+h*u,h/sqrt(2))/mass(t,h/sqrt(2))
      g <- function(u) dnorm(t,v+h*u,h)/mass(t,h)
      integ <- function(fun) integrate(function(u)fun(u)*w(u),
        max(-12,(bounds[1L]-v)/h),min(12,(bounds[2L]-v)/h),rel.tol=1e-11)$value
      a <- integ(f); b <- integ(g)
      c(a,b,integ(function(u)(f(u)-a)^2),integ(function(u)(g(u)-b)^2),integ(function(u)(f(u)-a)*(g(u)-b)))
    },numeric(5L))
    expect_equal(t(do.call(cbind,unname(m))),ref,tolerance=5e-11,ignore_attr=TRUE)
  }
})
test_that("known-response pointwise conditional densities retain the fitted units and scope", {
 i <- seq_len(83L);d <- data.frame(x=.5+.45*sin(.37*i),y=.51+.48*cos(.23*i))
 b <- function(dd,scale=1,side=c(0,1)) npcdensbw(y~x,data=dd,bws=c(scale*.17,.12),
   cxkerbound="fixed",cxkerlb=0,cxkerub=1,cykerbound="fixed",cykerlb=side[1L],cykerub=side[2L],bandwidth.compute=FALSE)
 run <- function(model,band="pointwise",interval="normal-sd") plot(model,errors="asymptotic",center="bias-corrected",
   band=band,interval=interval,bias.control=np_conditional_bias_control("smoothed-density"),
   neval=4L,xtrim=.1,ytrim=.1,output="data")
 for(side in list(c(0,1),c(-Inf,1),c(0,Inf))){
   bw<-b(d,side=side);p<-run(bw);v<-as.data.frame(p)
   native<-fitted(npcdens(bws=bw,txdat=d["x"],tydat=d["y"],exdat=data.frame(x=v$eval_1),eydat=data.frame(y=v$eval_2)))
   expect_equal(v$estimate,native,tolerance=5e-10)
   expect_equal(v$lower,v$bias_corrected-qnorm(.975)*v$std_error,tolerance=2e-12)
   expect_equal(v$upper,v$bias_corrected+qnorm(.975)*v$std_error,tolerance=2e-12)
   dd<-transform(d,y=3*y+4);w<-as.data.frame(run(b(dd,3,3*side+4)))
   expect_equal(3*w$bias_corrected,v$bias_corrected,tolerance=1e-11)
   expect_equal(3*w$std_error,v$std_error,tolerance=1e-11)
   together <- run(bw,"all","symmetric-sd")
   for (key in c("pointwise","bonferroni","simultaneous")) {
     single <- run(bw,key,"symmetric-sd")
     subset <- function(obj) {
       z <- obj$panels[[1L]]$intervals
       z[z$band==key,c("lower","upper"),drop=FALSE]
     }
     expect_equal(unname(as.matrix(subset(together))),unname(as.matrix(subset(single))),tolerance=0)
     expect_identical(together$inference[[1L]]$components[[key]],single$inference[[1L]]$components[[key]])
   }
   bon <- run(bw,"bonferroni","symmetric-sd")
   bv <- as.data.frame(bon)
   expect_identical(bon$inference[[1L]]$draws,0L)
   expect_identical(bv$bias_corrected,v$bias_corrected)
   expect_identical(bv$std_error,v$std_error)
   ex <- d["x"][c(4,7,4),,drop=FALSE];ey <- d["y"][c(4,7,4),,drop=FALSE]
   ex$x <- c(.45,.52,.45);ey$y <- c(.43,.51,.43)
   expect_warning(z <- .np_conditional_smooth_density(bw,d["x"],d["y"],ex,ey,.05,"simultaneous",399L),
                  "below the recommended Monte Carlo precision count")
   local <- .np_conditional_density_spacing(d$x,d$y,unique(ex$x),unique(ey$y),
                 c(1L,2L,1L),c(1L,2L,1L),side,.05,2L,FALSE,include.ties=TRUE)$point
   radius <- pmax(z$critical*z$se,z$center-local[,1L],local[,2L]-z$center)
   expect_equal(z$bands$simultaneous[,2L],z$center+radius,tolerance=1e-12)
   expect_equal(z$bands$simultaneous[,1L],z$center-radius,tolerance=1e-12)
   expect_identical(z$grid.size,2L)
   before <- .Random.seed
   bon <- .np_conditional_smooth_density(bw,d["x"],d["y"],ex,ey,.05,"bonferroni")
   expect_identical(.Random.seed,before)
   expect_identical(bon$grid.size,2L)
   expect_identical(bon$critical,qnorm(.05/4,lower.tail=FALSE))
   brad <- pmax(bon$critical*bon$se,bon$center-local[,1L],local[,2L]-bon$center)
   expect_equal(bon$bands$bonferroni[,1L],bon$center-brad,tolerance=1e-12)
   expect_equal(bon$bands$bonferroni[,2L],bon$center+brad,tolerance=1e-12)
   expect_true(all(brad>=radius-1e-12))
   expect_match(z$endpoint.construction,"spacing")
 }
})

test_that("finite Gaussian response pairs use both fitted query normalizers", {
 i <- seq_len(65L)
 d <- data.frame(x=plogis(sin(.4*i)),y=plogis(.4*sin(i)+cos(.29*i)))
 h <- c(.22,.19)
 bw <- function(dd,k,bounds=c(0,1))
   npcdensbw(y~x,data=dd,bws=h*k,bandwidth.compute=FALSE,
             cxkerbound="fixed",cxkerlb=0,cxkerub=1,
             cykerbound="fixed",cykerlb=bounds[1],cykerub=bounds[2])
 ex <- data.frame(x=c(.38,.51,.38))
 ey <- data.frame(y=c(.36,.53,.36))
 calc <- function(b,block=NULL) .np_conditional_smooth_density(b,d["x"],d["y"],ex,ey,
                 .05,"simultaneous",39L,TRUE,block)
 set.seed(632L);v <- calc(bw(d,1))
 expect_identical(v$grid.size,2L)
 set.seed(632L);ct <- rmultinom(39L,nrow(d),rep(1/nrow(d),nrow(d)))
 native <- function(dd,k) fitted(npcdens(bws=bw(dd,k),txdat=dd["x"],tydat=dd["y"],exdat=ex,eydat=ey))
 mu <- function(dd) as.numeric(2*native(dd,1/sqrt(2))-native(dd,1))
 expect_equal(v$center,mu(d),tolerance=1e-10)
 roots <- apply(ct,2L,function(z) max(abs(mu(d[rep(i,z),,drop=FALSE])-v$center)/v$se))
 expect_equal(v$critical,unname(quantile(roots,.95,type=1)),tolerance=1e-9)
 expect_equal(v$bands$simultaneous[,2L],v$center+v$se*v$critical,tolerance=1e-12)
 expect_error(calc(bw(d,1,c(0,Inf))),"asymptotic pointwise")
 expect_error(calc(bw(d,1),list(law="fixed",length=3L)),"asymptotic pointwise")
})
