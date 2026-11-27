test_that("bounded conditional paired SD preserves known and empirical CDF endpoint semantics", {
  x <- seq(.03,.97,length.out=79L)
  y <- plogis(sin(13*x)+x/3)
  d <- data.frame(x,y)
  for (type in c("generalized_nn","adaptive_nn")) for (support in c("fixed","range")) {
    args <- list(formula=y~x,data=d,bwtype=type,bws=c(18L,16L),bandwidth.compute=FALSE,
                 cxkertype="epanechnikov",cykertype="gaussian",cykerbound=support)
    if(support=="fixed") args <- c(args,list(cykerlb=0,cykerub=1))
    b <- do.call(npcdistbw,args)
    g <- data.frame(x=rep(.4,3),y=c(b$cykerlb,median(y),b$cykerub))
    for(mode in c("symmetric-sd","asymmetric-sd")) {
      ctrl <- np_conditional_bias_control("nearest-pairs")
      expect_true(.np_conditional_control(ctrl,b,TRUE,"bootstrap","bias-corrected",mode,"inid",FALSE,FALSE,FALSE))
      label <- .np_conditional_display_construction(ctrl,mode,b)
      descriptor <- .np_plot_variability_descriptor("bootstrap","all",.05,"bias-corrected",construction=label)
      expect_true(all(grepl("confidence",descriptor$candidates)))
      expect_match(descriptor$candidates[1L],mode,fixed=TRUE)
      expect_match(.np_plot_all_band_legend_labels("bootstrap",label)["simultaneous"],"standardized pairs maximum")
      z <- .np_with_seed(218L,.np_conditional_ann_inference(b,x,y,g,79L,.05,TRUE,
                          paired.sd=mode=="symmetric-sd",asymmetric=mode=="asymmetric-sd"))
      expect_identical(z$calibration,mode)
      expect_equal(z$se[c(1,3)],c(0,0))
      p <- z$bands$pointwise; joint <- z$bands$simultaneous
      expect_true(all(joint[,1L]<=p[,1L] & joint[,2L]>=p[,2L]))
      if(mode=="symmetric-sd") expect_equal(rowMeans(joint),z$center)
      if(support=="fixed") {
        expect_equal(unname(joint[c(1,3),]),cbind(c(0,1),c(0,1)))
        expect_identical(z$structural.endpoints,c(1L,3L))
      } else {
        expect_true(p[1L,2L]>0 && p[3L,1L]<1)
        expect_length(z$structural.endpoints,0L)
      }
    }
  }
})

test_that("paired CDF maxima remain stable when some upper tails are nearly saturated", {
  d <- .np_with_seed(711L,{
    u <- rnorm(107L)
    data.frame(x=2+4*plogis(u),y=plogis(.6*sin(u)+rnorm(107L)))
  })
  b <- npcdistbw(y~x,data=d,bws=c(18L,24L),bandwidth.compute=FALSE,regtype="lc",
                 bwtype="adaptive_nn",cxkertype="epanechnikov",cykertype="uniform",
                 cxkerbound="fixed",cxkerlb=2,cxkerub=Inf,
                 cykerbound="fixed",cykerlb=0,cykerub=Inf)
  z <- suppressWarnings(plot(b,center="bias-corrected",errors="bootstrap",bootstrap="inid",
           interval="asymmetric-sd",bias.control=np_conditional_bias_control("nearest-pairs"),
           band="all",neval=6L,xtrim=0,ytrim=0,B=99L,random.seed=117L,output="data"))
  panel <- as.data.frame(z,panel=1L,target=1L,band="simultaneous")
  i <- which(abs(panel$eval_1-2.8019831539726177)<1e-10 &
             abs(panel$eval_2-.4037170817894506)<1e-10)
  expect_length(i,1L)
  # Reference from literal repeated-observation counts and direct survival integrals.
  expect_equal(c(panel$lower[i],panel$upper[i]),c(-.1877547845987694,.8367208325969443),
               tolerance=2e-9)
})
