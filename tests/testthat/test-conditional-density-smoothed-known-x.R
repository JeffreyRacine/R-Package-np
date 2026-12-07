test_that("known Gaussian predictor limits cancel in each smoothed density ratio",{
  i <- seq_len(89L); d <- data.frame(x=(i-.5)/89,y=cos(i*.31)+.42*sin(i*.7))
  fit <- function(spec) do.call(npcdensbw,c(list(formula=y~x,data=d,bws=c(.34,.16),bandwidth.compute=FALSE),spec))
  ref <- fit(list())
  draw <- function(b,key){
    a <- list(x=b,neval=5L,xtrim=.1,ytrim=.1,random.seed=52L,bias.control=np_conditional_bias_control("smoothed-density"),center="bias-corrected",output="data")
    if(key=="gaussian"){a$errors<-"asymptotic";a$interval<-"symmetric-sd";a$band<-"all";a$gaussian.draws<-99L}
    else if(key=="normal"){a$errors<-"asymptotic";a$interval<-"normal-sd";a$band<-"pointwise"}
    else {a$errors<-"bootstrap";a$bootstrap<-key;a$B<-99L;a$interval<-"reference-pairs";a$band<-"simultaneous"}
    suppressWarnings(do.call(plot,a))
  }
  laws <- c("normal","gaussian","inid","fixed","geom")
  gold <- lapply(laws,function(law)draw(ref,law))
  for (limits in list(c(0,Inf),c(-Inf,1),c(0,1))){
    b <- fit(list(cxkerbound="fixed",cxkerlb=limits[1L],cxkerub=limits[2L]))
    for(i in seq_along(laws)){
      pd <- draw(b,laws[i]);scopes <- if(laws[i]=="gaussian")c("pointwise","simultaneous","bonferroni")else if(laws[i]=="normal")"pointwise"else"simultaneous"
      for(scope in scopes){
        v <- as.data.frame(pd,band=scope);s <- as.data.frame(gold[[i]],band=scope)
        expect_identical(v[c("bias_corrected","std_error","lower","upper")],s[c("bias_corrected","std_error","lower","upper")])
      }
    }
    native <- fitted(npcdens(bws=b,txdat=d["x"],tydat=d["y"],exdat=data.frame(x=v$eval_1),eydat=data.frame(y=v$eval_2)))
    expect_equal(v$estimate,native,tolerance=5e-8)
  }
  expect_error(draw(fit(list(cxkerbound="range")),"normal"),"known fixed support")
  expect_error(draw(fit(list(cykertype="uniform")),"inid"),"Gaussian")
  expect_error(.np_conditional_smooth_density(b,d["x"],d["y"],data.frame(x=0),data.frame(y=0),.05),"interior")
})
