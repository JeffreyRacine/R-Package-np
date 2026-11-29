test_that("paired joint CDFs keep donor identity, scope and structural boundaries", {
  n <- 95L
  d <- data.frame(x=seq(.03,.97,length.out=n),z=.025+.95*((seq_len(n)*17L)%%n)/n)
  for (type in c("adaptive_nn","generalized_nn")) {
    bw <- npudistbw(dat=d,bws=c(12,15),bandwidth.compute=FALSE,bwtype=type,
                    ckertype="beta",ckerbound="fixed",ckerlb=c(0,0),ckerub=c(1,1))
    grid <- data.frame(x=c(0,.42,.42,.82,1),z=c(.5,.64,.64,.71,1))
    for (method in c("pairs-percentile","symmetric-sd","asymmetric-sd")) {
      state <- .np_udist_joint_nn_prepare(bw,d,method)
      ans <- .np_with_seed(185L,.np_udist_joint_nn_inference(state,grid,.05,79L,c("pointwise","simultaneous","bonferroni")))
      expect_identical(ans$settings$stochastic.family.size,2L)
      expect_equal(ans$original.center,as.numeric(fitted(npudist(bws=bw,tdat=d,edat=grid))),tolerance=5e-8)
      expect_identical(ans$se[c(1,5)],c(0,0))
      point <- ans$intervals$pointwise[,,1]
      joint <- ans$intervals$simultaneous[,,1]
      bonf <- ans$intervals$bonferroni[,,1]
      expect_equal(unname(joint[2,]),unname(joint[3,]),tolerance=0)
      expect_true(all(joint[,1]<=point[,1] & joint[,2]>=point[,2] & bonf[,1]<=joint[,1] & bonf[,2]>=joint[,2]))
    }
    corners <- grid[c(1,5),]
    ans <- .np_udist_joint_nn_inference(state,corners,.05,79L,"pointwise")
    expect_identical(ans$settings$draws,0L)
    expect_equal(as.numeric(ans$intervals$pointwise),c(0,1,0,1))
  }
})

test_that("joint CDF NN resampling refuses a zero bandwidth without replacing the draw", {
  d <- data.frame(x=seq(.02,.98,length.out=97L),z=(seq_len(97L)*19L)%%97L/97)
  bw <- npudistbw(dat=d,bws=c(1L,12L),bandwidth.compute=FALSE,bwtype="adaptive_nn")
  st <- .np_udist_joint_nn_prepare(bw,d,"pairs-percentile")
  expect_error(.np_with_seed(121L,.np_udist_joint_nn_inference(st,d[10:11,],.05,79L,"pointwise")),"zero literal")
})

test_that("joint NN block CDFs retain known faces and reject a zero resampled radius", {
  d <- data.frame(x=seq(.02,.98,length.out=97L),z=(seq_len(97L)*19L)%%97L/98+.005)
  setup <- function(k) {
    bw <- npudistbw(dat=d,bws=c(k,12L),bandwidth.compute=FALSE,bwtype="adaptive_nn",
                   ckerbound="fixed",ckerlb=c(0,0),ckerub=c(1,1))
    .np_udist_plot_prepare(np_udist_bias_control("block-reference"),bw,d,"bias-corrected",
                          "bootstrap","fixed","pointwise",blocklen=3L,calibration="pairs-percentile")
  }
  state <- setup(14L)
  expect_true(state$block.reference && state$joint.nn.cdf)
  ends <- .np_udist_block_reference(state,data.frame(x=0:1,z=0:1),.05,79L,"pointwise")
  expect_identical(ends$settings$draws,0L)
  expect_equal(as.numeric(ends$intervals$pointwise),c(0,1,0,1))
  expect_error(.np_with_seed(121L,.np_udist_block_reference(setup(1L),d[10:11,],.05,79L,"pointwise")),"zero literal")
})

test_that("mixed nearest-neighbour CDFs retain lattice, support and resampling law", {
  d <- data.frame(o=ordered(rep(1:4,each=16)), x=seq(.02,.98,length.out=64))
  b <- npudistbw(dat=d,bws=c(.13,12),bwtype="adaptive_nn",ckertype="beta",
                 ckerbound="fixed",ckerlb=0,ckerub=1,bandwidth.compute=FALSE)
  st <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid","pairs-percentile")
  g <- data.frame(o=ordered(c(2,4),levels=1:4),x=c(0,1))
  ep <- .np_udist_joint_nn_inference(st,g,.05,99L,"simultaneous")
  expect_identical(ep$settings$draws,0L)
  expect_equal(unname(ep$center),c(0,1))
  expect_equal(unname(ep$original.center),
               as.numeric(fitted(npudist(bws=b,tdat=d,edat=g))),tolerance=1e-10)
  expect_true(ep$original.center[2L]<1)
  expect_equal(as.numeric(ep$se),c(0,0))
  for (selection in c("symmetric-sd", "asymmetric-sd")) {
    sd.state <- .np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid",selection)
    expect_identical(sd.state$plot.calibration, selection)
    edge <- .np_udist_joint_nn_inference(sd.state,g,.05,99L,"simultaneous")
    expect_identical(edge$center, ep$center)
    expect_identical(edge$original.center, ep$original.center)
    expect_identical(edge$settings$draws, 0L)
  }
  expect_error(.np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","fixed","symmetric-sd"))
  expect_error(.np_udist_orthant_prepare(b,d,"bias-corrected","bootstrap","inid","symmetric-sd","pmzsd"))
  normal <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL)
  expect_identical(normal$plot.law,"gaussian")
  faces <- .np_udist_joint_nn_inference(normal,g,.05,99L,"simultaneous")
  expect_identical(faces$center,ep$center)
  expect_identical(faces$settings$draws,0L)
  interior <- data.frame(o=ordered(c(2,3),levels=1:4),x=c(.27,.73))
  point <- .np_udist_joint_nn_inference(normal,interior,.05,99L,"pointwise")
  expect_identical(point$settings$draws,0L)
  expect_true(all(point$se>0))
  literal <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd")
  expect_equal(literal$normal.domain,quantile(d$x,c(.05,.95),names=FALSE))
  expect_error(.np_udist_joint_nn_inference(literal,g,.05,99L,"pointwise"),"5th and 95th")
  expect_error(.np_udist_joint_nn_inference(literal,interior,.05,99L,"simultaneous"),"pointwise")
  core <- .np_udist_joint_nn_inference(literal,interior,.05,99L,"pointwise")
  expect_identical(core$center,point$center)
  expect_identical(core$se,point$se)
  expect_identical(core$settings$draws,0L)
  other <- d; other$o <- factor(other$o,ordered=FALSE)
  expect_error(.np_udist_mixed_nn_prepare(b,other),"ordered")
  irregular <- d; levels(irregular$o)<-c("1","2","4","5")
  ib <- npudistbw(dat=irregular,bws=c(.13,12),bwtype="adaptive_nn",bandwidth.compute=FALSE)
  expect_error(.np_udist_mixed_nn_prepare(ib,irregular),"unit-spaced")
  known <- .np_udist_mixed_nn_ordered(1:4,1:4,0,c(FALSE,FALSE,TRUE,TRUE))
  expect_equal(known+as.numeric(1:4>2),outer(1:4,1:4,">=")*1)
})

test_that("joint NN Gaussian CDFs retain both radius changes and skip pointwise draws", {
  n <- 37L
  d <- data.frame(x=((seq_len(n)*7L)%%n)/n,y=log(seq_len(n)+1))
  g <- d[c(3L,13L,27L),]
  for (type in c("adaptive_nn","generalized_nn")) {
    b <- npudistbw(dat=d,bws=c(8L,9L),bwtype=type,bandwidth.compute=FALSE)
    state <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL)
    expect_true(state$gaussian.joint.nn)
    p <- .np_udist_joint_nn_plan(state,g)
    f <- .np_udist_joint_nn_jackknife(p)
    deletions <- vapply(seq_len(n),function(j) {
      count <- rep.int(1L,n);count[j] <- 0L
      .np_udist_joint_nn_value(p,count)
    },numeric(nrow(g)))
    expect_equal(f,-sqrt((n-1)/n)*(deletions-rowMeans(deletions)),tolerance=1e-12)
    z <- .np_udist_joint_nn_inference(state,g,.05,99L,"pointwise")
    expect_identical(z$settings$draws,0L)
    expect_equal(z$se,sqrt(rowSums(f^2)),tolerance=1e-12)
    expect_false(grepl("extrema-conditional",z$settings$endpoint.construction))
  }
})

test_that("pointwise joint CDFs contain zero at opposite marginal extremes", {
  d <- data.frame(x=seq(.01, .99, length.out=60L))
  d$y <- 1-d$x
  grid <- data.frame(x=c(max(d$x), .5), y=c(min(d$y), .5))
  for (type in c("adaptive_nn", "generalized_nn")) {
    b <- npudistbw(dat=d, bws=c(10L, 10L), bwtype=type, bandwidth.compute=FALSE)
    state <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL)
    for (extrema in c(FALSE, TRUE)) {
      state$extrema.surface <- extrema
      z <- .np_udist_joint_nn_inference(state, grid, .05, 99L, "pointwise")
      expect_lte(z$intervals$pointwise[1L,1L,1L], 0)
      expect_gte(z$intervals$pointwise[1L,2L,1L], 0)
      expect_identical(z$settings$draws, 0L)
    }
  }
})

test_that("iid pairs CDF bands include marginal order-statistic limits at selected extrema", {
  d <- data.frame(x=seq(.01,.99,length.out=75L))
  d$y <- 1-d$x
  g <- data.frame(x=c(max(d$x),max(d$x)), y=range(d$y))
  u <- -expm1(log(.05/4)/nrow(d))
  for (type in c("adaptive_nn","generalized_nn")) {
    bw <- npudistbw(dat=d,bws=c(15L,15L),bwtype=type,bandwidth.compute=FALSE)
    for (cal in c("pairs-percentile","symmetric-sd","asymmetric-sd")) {
      st <- .np_udist_joint_nn_prepare(bw,d,cal)
      z <- .np_with_seed(218L,.np_udist_joint_nn_inference(st,g,.05,99L,"pointwise"))
      ends <- z$intervals$pointwise[,,1L]
      expect_true(all(ends[,1L] <= c(0,1-2*u) + 1e-15))
      expect_true(all(ends[,2L] >= c(u,1) - 1e-15))
    }
  }
})

test_that("Gaussian extrema CDFs retain marginal precision on a lower face", {
  d <- data.frame(x=seq(.01,.99,length.out=81L), y=rev(seq(.01,.99,length.out=81L)))
  g <- data.frame(x=max(d$x),y=min(d$y))
  b <- npudistbw(dat=d,bws=c(15L,15L),bwtype="generalized_nn",bandwidth.compute=FALSE)
  st <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL)
  # The only selected node lies on a lower face. Its marginal order bound
  # is the same whether the rest of the plotting grid is trimmed or untrimmed.
  plain <- .np_udist_joint_nn_inference(st,g,.05,99L,"pointwise")
  st$extrema.surface <- TRUE
  full <- .np_udist_joint_nn_inference(st,g,.05,99L,"pointwise")
  expect_identical(full$intervals$pointwise, plain$intervals$pointwise)
  expect_lte(full$intervals$pointwise[1,1,1], 0)
})

test_that("mixed three-coordinate NN CDFs preserve the actual fitted radii and ordered tail", {
  n <- 72L
  x <- data.frame(g=ordered(rep(1:3,24L)), b=((seq_len(n)*37L) %% 79L)/11,
                  a=seq(-2,2,length.out=n))
  make <- function(k,t) npudistbw(dat=x,bws=c(.19,17,15),ckertype=k,bwtype=t,
                                    bandwidth.compute=FALSE)
  prep <- function(b,law="inid",cal="pairs-percentile",band="all")
    .np_udist_orthant_prepare(b,x,"bias-corrected","bootstrap",law,cal,band)
  for (type in c("adaptive_nn","generalized_nn")) {
    for (kernel in c("gaussian","epanechnikov","uniform")) {
      b <- make(kernel,type)
      if (type=="generalized_nn" && kernel!="uniform") {
        expect_error(prep(b))
        next
      }
      st <- prep(b)
      g <- x[c(6L,57L,57L,71L),]
      g$g <- ordered(c(3,2,2,1),levels=levels(x$g))
      ct <- rep.int(1L,n)
      ct[2:3] <- c(0L,2L)
      plan <- .np_udist_mixed_nn_plan(st,g)
      offset <- as.numeric(rowSums(plan$upper)==3L)
      val <- .np_udist_joint_nn_value(plan,ct,corrected=FALSE)+offset
      expect_equal(val,as.numeric(fitted(npudist(bws=b,tdat=x[rep(seq_len(n),ct),],edat=g))),tolerance=2e-8)
      z <- .np_with_seed(891L,.np_udist_joint_nn_inference(st,g,.05,59L,c("pointwise","simultaneous","bonferroni")))
      expect_identical(z$settings$stochastic.family.size,3L)
      expect_equal(z$intervals$simultaneous[2L,,],z$intervals$simultaneous[3L,,],tolerance=0)
      expect_true(all(z$intervals$simultaneous[,1,]<=z$intervals$pointwise[,1,] &
                      z$intervals$bonferroni[,2,]>=z$intervals$simultaneous[,2,]))
      for (cal in c("symmetric-sd","asymmetric-sd")) {
        s <- prep(b,cal=cal)
        result <- .np_with_seed(891L,.np_udist_joint_nn_inference(s,g,.05,59L,c("pointwise","simultaneous","bonferroni")))
        expect_identical(result$settings$calibration,cal)
        expect_equal(result$se,z$se,tolerance=1e-12)
        expect_true(all(result$intervals$simultaneous[,1L,]<=result$intervals$pointwise[,1L,] &
                        result$intervals$simultaneous[,2L,]>=result$intervals$pointwise[,2L,]))
      }
      expect_error(prep(b,law="fixed"))
      expect_error(prep(b,band="pmzsd"))
    }
  }
})

test_that("Gaussian mixed CDF uses both deletion radii and preserves the fitted beta support", {
  n <- 49L
  dat <- data.frame(x=seq(-1,1,length.out=n), g=ordered(rep(1:3,length.out=n)),
                    y=sin(seq_len(n)*1.17))
  for (type in c("generalized_nn","adaptive_nn")) for (kernel in c("gaussian","epanechnikov","uniform","beta")) {
    args <- list(dat=dat,bws=c(8,.26,11),ckertype=kernel,bwtype=type,bandwidth.compute=FALSE)
    if (kernel=="beta") args <- c(args,list(ckerbound="fixed",ckerlb=c(-2,-3),ckerub=c(3,2)))
    b <- do.call(npudistbw,args)
    st <- .np_udist_orthant_prepare(b,dat,"bias-corrected","asymptotic","gaussian","default","all")
    g <- dat[c(2L,17L,48L,39L),]
    g$g <- ordered(c(3,2,3,1),levels=levels(dat$g))
    plan <- .np_udist_mixed_nn_plan(st,g)
    factor <- .np_udist_joint_nn_jackknife(plan)
    loo <- vapply(seq_len(n),function(i){
      counts <- rep.int(1L,n)
      counts[i] <- 0L
      .np_udist_joint_nn_value(plan,counts)
    },numeric(nrow(g)))
    expected <- -sqrt((n-1)/n)*(loo-rowMeans(loo))
    expect_equal(unname(factor),unname(expected),tolerance=1e-10)
    z <- .np_with_seed(129L,.np_udist_joint_nn_inference(st,g,.05,49L,c("pointwise","simultaneous","bonferroni")))
    expect_equal(z$se,sqrt(rowSums(expected^2)),tolerance=1e-10,ignore_attr=TRUE)
    expect_identical(z$settings$law,"gaussian")
    expect_true(all(z$intervals$simultaneous[,1L,]<=z$intervals$pointwise[,1L,] &
                    z$intervals$bonferroni[,2L,]>=z$intervals$simultaneous[,2L,]))
    if (kernel=="uniform" && type=="adaptive_nn") {
      literal <- .np_udist_orthant_prepare(b,dat,"bias-corrected","asymptotic","gaussian","default","pmzsd")
      expect_equal(literal$normal.domain$ordered, uocquantile(dat$g,.5))
    } else {
      expect_error(.np_udist_orthant_prepare(b,dat,"bias-corrected","asymptotic","gaussian","default","pmzsd"))
    }
  }
})

test_that("mixed uniform adaptive normal intervals require a central median slice", {
  d <- data.frame(g = ordered(rep(c("a","c"), each=30)), u = seq_len(60), v = rev(seq_len(60)))
  prep <- function(d, method, law, calibration = NULL) {
    b <- npudistbw(dat=d, bws=c(.17,16,13), ckertype="uniform", bwtype="adaptive_nn",
                   bandwidth.compute=FALSE)
    .np_udist_orthant_prepare(b,d,"bias-corrected",method,law,calibration,"pmzsd")
  }
  g <- d[1:3,]
  g$g <- ordered(rep("a",3),levels=levels(d$g))
  g$v <- median(d$v)
  g$u <- as.numeric(quantile(d$u,c(.1,.5,.9)))
  for (law in c("gaussian","inid")) {
    state <- prep(d,if(law=="inid") "bootstrap" else "asymptotic",law)
    calc <- function(grid, scope="pointwise")
      .np_with_seed(134L,.np_udist_joint_nn_inference(state,grid,.05,59L,scope))
    z <- calc(g)
    expect_identical(z$settings$law,law)
    mapped <- .np_plot_bias_normal(z,.05)
    expect_equal(as.numeric(mapped$bands$pmzsd[,1L,1L]), z$center-qnorm(.975)*z$se)
    expect_equal(as.numeric(mapped$bands$pmzsd[,2L,1L]), z$center+qnorm(.975)*z$se)
    expect_error(calc(transform(g,v=median(d$v)+1)), "median slice")
    expect_error(calc(transform(g,u=min(d$u))), "median slice")
    expect_error(calc(transform(g,g=ordered(rep("c",3),levels=levels(d$g)))), "median slice")
    expect_error(calc(g,"simultaneous"), "median slice")
  }
  d$g <- ordered(rep(1:4,length.out=nrow(d)))
  expect_error(prep(d,"asymptotic","gaussian"), "two or three")
})

test_that("mixed beta CDF Gaussian intervals retain uncertainty at fitted bounds", {
  d <- data.frame(x=seq(.12,.81,length.out=54), group=ordered(rep(1:3,18)),
                  y=sin(seq_len(54)*1.57))
  for (type in c("adaptive_nn", "generalized_nn")) {
    bw <- npudistbw(dat=d, bws=c(14L,.19,16L), bwtype=type, ckertype="beta",
                    ckerbound="range", bandwidth.compute=FALSE)
    state <- .np_udist_orthant_prepare(bw,d,"bias-corrected","asymptotic","gaussian","default","all")
    expect_false(state$known)
    expect_identical(state$lower,bw[["ckerlb"]][c(1L,3L)])
    expect_identical(state$upper,bw[["ckerub"]][c(1L,3L)])
    targets <- d[c(1L,2L,2L),]
    targets$x <- c(state$lower[1L],state$upper[1L],state$upper[1L])
    targets$y <- c(median(d$y),state$upper[2L],state$upper[2L])
    targets$group <- ordered(rep(3L,3L),levels=1:3)
    endpoints <- .np_with_seed(82L,.np_udist_joint_nn_inference(
      state,targets,.05,59L,c("pointwise","simultaneous","bonferroni")))
    expect_equal(endpoints$original.center, as.numeric(fitted(npudist(bws=bw,tdat=d,edat=targets))),tolerance=1e-12)
    for (limits in endpoints$intervals) {
      expect_true(all(limits[,2L,1L]>limits[,1L,1L]))
      expect_identical(unname(limits[2L,,1L]),unname(limits[3L,,1L]))
    }
    targets$x[1L] <- state$lower[1L]-.1
    expect_error(.np_udist_joint_nn_inference(state,targets,.05,59L,"pointwise"),"inside the fitted support")
    expect_error(.np_udist_orthant_prepare(bw,d,"bias-corrected","bootstrap","inid","pairs-percentile","all"),"nearest-neighbour CDF percentiles require one untied numeric predictor")
  }
})

test_that("one mixed beta coordinate distinguishes fitted and population support", {
  d <- data.frame(g=ordered(rep(1:3,24)), x=seq(3,8,length.out=72))
  for (type in c("adaptive_nn","generalized_nn")) {
    b <- npudistbw(dat=d,bws=c(.21,18),bwtype=type,ckertype="beta",
                   ckerbound="range",bandwidth.compute=FALSE)
    state <- .np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL)
    expect_false(state$known)
    expect_identical(state$lower, b[["ckerlb"]][2L])
    expect_identical(state$upper, b[["ckerub"]][2L])
    expect_error(.np_udist_orthant_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd"),
                 "require declared support bounds")
    known <- npudistbw(dat=d,bws=c(.21,18),bwtype=type,ckertype="beta",ckerbound="fixed",
                       ckerlb=2,ckerub=9,bandwidth.compute=FALSE)
    expect_true(.np_udist_orthant_prepare(known,d,"bias-corrected","asymptotic",NULL,NULL,"pmzsd")$known)
    grid <- data.frame(g=ordered(c(1,3),levels=1:3),x=c(state$lower,state$upper))
    result <- .np_udist_joint_nn_inference(state,grid,.05,19L,"pointwise")
    expect_true(all(result$intervals$pointwise[,2,1] > result$intervals$pointwise[,1,1]))
    expect_equal(result$original.center,as.numeric(fitted(npudist(bws=b,tdat=d,edat=grid))),
                 tolerance=2e-10)
    for (ord in c(FALSE,TRUE)) {
      x <- data.frame(x=d$x,g=factor(d$g,ordered=ord))
      den <- npudensbw(dat=x,bws=c(18,.21),bwtype=type,ckertype="beta",
                      ckerbound="range",bandwidth.compute=FALSE)
      st <- .np_udens_joint_nn_state(den,x,"inid","pairs-percentile",mixed=TRUE)
      expect_true(st$empirical.bounds)
      expect_false(st$known)
      expect_identical(st$lower,den[["ckerlb"]][1L])
      expect_identical(st$upper,den[["ckerub"]][1L])
      expect_error(.np_udens_joint_nn_prepare(den,x,"bias-corrected","bootstrap","geom",
                                             "pairs-percentile","all"),"require independent pairs")
    }
  }
})
