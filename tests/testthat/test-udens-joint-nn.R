test_that("joint NN density bands preserve the fitted level and physical support", {
  d <- data.frame(x=seq(.01,.99,length.out=82),z=plogis(sin(1:82)+cos((1:82)/7)))
  g <- d[c(3,25,41),]
  for (type in c("generalized_nn","adaptive_nn")) for (kernel in c("gaussian","beta")) {
    minimum <- if (kernel=="beta") 10L else 6L
    opt <- list(dat=d,bws=c(18L,20L),bwtype=type,bandwidth.compute=FALSE,ckertype=kernel)
    if (kernel=="beta") {
      opt$ckerbound <- "fixed"; opt$ckerlb <- c(0,0); opt$ckerub <- c(1,1)
    }
    fit <- do.call(npudensbw,opt)
    state <- .np_udens_joint_nn_prepare(fit,d,"bias-corrected","bootstrap","inid","pairs-percentile","all")
    z <- .np_with_seed(723L,.np_udens_joint_nn_inference(state,g,.05,79L,c("pointwise","simultaneous","bonferroni")))
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=fit,tdat=d,edat=g))),tolerance=1e-8)
    expect_true(all(z$intervals$simultaneous[,1L,1L]<=z$intervals$pointwise[,1L,1L]))
    expect_error(.np_udens_joint_nn_prepare(fit,d,"bias-corrected","bootstrap","inid","symmetric-sd","pmzsd"),"paired SD bands")
    opt$bws <- c(minimum-1L,20L)
    small <- do.call(npudensbw,opt)
    expect_error(.np_udens_joint_nn_prepare(small,d,"bias-corrected","bootstrap","inid","pairs-percentile","all"),"count above")
    opt$bws[1L] <- minimum
    edge <- .np_udens_joint_nn_prepare(do.call(npudensbw,opt),d,"bias-corrected","bootstrap","inid","pairs-percentile","all")
    degenerate <- function(first,last) matrix(c(nrow(d),rep(0L,nrow(d)-1L)),ncol=1L)
    plan <- .np_udist_joint_nn_plan(edge,d[1,,drop=FALSE])
    expect_error(.np_udist_joint_nn_check_draw(edge,plan,degenerate)(1L,1L),"zero literal")
  }
})

test_that("mixed NN density uses a common index for continuous and categorical donors",{
  d <- data.frame(x=seq(-1,1,length.out=91),
                  g=factor(rep(1:4,length.out=91),levels=1:4))
  for (type in c("adaptive_nn","generalized_nn")) for (ord in c(FALSE,TRUE)) {
    dat <- d
    dat$g <- factor(dat$g,levels=levels(d$g),ordered=ord)
    if (ord) dat <- dat[2:1]
    b <- npudensbw(dat=dat,bws=if(ord)c(.23,14)else c(14,.23),bwtype=type,bandwidth.compute=FALSE)
    get.state <- function(law,cal) .np_udens_joint_nn_prepare(b,dat,"bias-corrected","bootstrap",law,cal,"all")
    st <- get.state("inid","pairs-percentile")
    expect_true(st$mixed.nn.density)
    expect_error(get.state("fixed","pairs-percentile"),"independent pairs")
    for (cal in c("symmetric-sd", "asymmetric-sd")) {
      expect_identical(get.state("inid",cal)$plot.calibration,cal)
      expect_error(get.state("geom",cal),"independent pairs")
    }
    grid <- dat[c(1,32,76),,drop=FALSE]
    z <- .np_with_seed(410L,.np_udens_joint_nn_inference(st,grid,.05,59L,c("pointwise","simultaneous","bonferroni")))
    expect_equal(z$original.center,as.numeric(fitted(npudens(bws=b,tdat=dat,edat=grid))),tolerance=2e-8)
    pt <- z$bands$pointwise[,,1]
    si <- z$bands$simultaneous[,,1]
    bo <- z$bands$bonferroni[,,1]
    expect_true(all(bo[,1]<=si[,1] & si[,1]<=pt[,1] & pt[,2]<=si[,2] & si[,2]<=bo[,2]))
    plan <- .np_udist_mixed_nn_plan(st,grid)
    no.radius <- function(first,last) matrix(c(nrow(dat),rep(0L,nrow(dat)-1L)),ncol=1L)
    expect_error(.np_udist_joint_nn_check_draw(st,plan,no.radius)(1L,1L),"zero literal")
  }
})

test_that("mixed NN Gaussian density uses observation-aligned full deletions", {
  d <- data.frame(x=seq_len(61L)/62, g=factor(rep(1:3,length.out=61)))
  grid <- d[c(5L,23L,51L),,drop=FALSE]
  for (type in c("adaptive_nn","generalized_nn")) {
    bw <- npudensbw(dat=d,bws=c(12L,.18),bwtype=type,bandwidth.compute=FALSE)
    state <- .np_udens_range_prepare(bw,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
    plan <- .np_udist_mixed_nn_plan(state,grid)
    leave <- vapply(seq_len(nrow(d)),function(i) {
      counts <- rep.int(1L,nrow(d))
      counts[i] <- 0L
      .np_udist_mixed_nn_value(plan,counts)
    },numeric(nrow(grid)))
    expected <- -sqrt((nrow(d)-1)/nrow(d))*(leave-rowMeans(leave))
    expect_equal(.np_udist_mixed_nn_jackknife(plan),expected,tolerance=1e-12)
    z <- .np_udens_joint_nn_inference(state,grid,.05,99L,"pointwise")
    expect_identical(z$settings$draws,0L)
    expect_identical(z$settings$law,"gaussian")
    expect_equal(z$se,sqrt(rowSums(expected^2)),tolerance=1e-12)
    expect_error(.np_udens_joint_nn_prepare(bw,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise"),"nearest-pairs")
    expect_error(.np_udens_joint_nn_inference(state,grid,.05,9000000L,"simultaneous"),"256 MiB")
  }
})

test_that("two continuous Gaussian density bands use both delete-one radii", {
  d <- data.frame(x=seq(.02,.97,length.out=48L),y=(seq_len(48)*17 %% 53)/54)
  g <- d[c(2L,17L,40L),]
  for (type in c("generalized_nn","adaptive_nn")) {
    bw <- npudensbw(dat=d,bws=c(11L,15L),bwtype=type,bandwidth.compute=FALSE)
    state <- .np_udens_range_prepare(bw,d,"bias-corrected","asymptotic",NULL,NULL,"pointwise")
    plan <- .np_udist_joint_nn_plan(state,g)
    leave <- vapply(seq_len(nrow(d)),function(i) {
      counts <- rep.int(1L,nrow(d)); counts[i] <- 0L
      .np_udist_joint_nn_value(plan,counts)
    },numeric(nrow(g)))
    expected <- -sqrt((nrow(d)-1L)/nrow(d))*(leave-rowMeans(leave))
    expect_equal(.np_udist_joint_nn_jackknife(plan),expected,tolerance=1e-12)
    z <- .np_udens_joint_nn_inference(state,g,.05,99L,"pointwise")
    expect_identical(z$settings$draws,0L)
    expect_identical(z$settings$law,"gaussian")
    expect_equal(z$se,sqrt(rowSums(expected^2)),tolerance=1e-12)
    expect_equal(z$center,.np_udist_joint_nn_value(plan,rep.int(1L,nrow(d))))
    expect_error(.np_udens_joint_nn_inference(state,g,.05,9000000L,"simultaneous"),"256 MiB")
  }
})

test_that("mixed radial density percentile resampling shares both ranks and one category", {
  N <- 88L
  u <- sin(seq_len(N)) + seq_len(N)/100
  v <- cos(seq_len(N)*1.2) + seq_len(N)/400
  group <- factor(rep(1:3,length.out=N))
  for (type in c("adaptive_nn","generalized_nn")) {
    d <- if (type=="adaptive_nn") data.frame(v=v,group=ordered(group),u=u)
         else data.frame(group=group,u=u,v=v)
    numeric.axis <- vapply(d,is.numeric,logical(1))
    widths <- numeric(3L)
    widths[numeric.axis] <- c(17L,21L)
    widths[!numeric.axis] <- .2
    for (kernel in c("epanechnikov","gaussian","uniform")) {
      b <- npudensbw(dat=d,bws=widths,ckertype=kernel,bwtype=type,bandwidth.compute=FALSE)
      setup <- function(cal,law) .np_udens_plot_prepare(np_udens_bias_control("nearest-pairs"),
          b,d,"bias-corrected","bootstrap",law,"all",cal)
      st <- setup("pairs-percentile","inid")
      expect_identical(unname(st$numeric.col),unname(numeric.axis))
      expect_identical(unname(st$rank),c(17L,21L)+as.integer(type=="adaptive_nn"))
      for (cal in c("symmetric-sd","asymmetric-sd")) {
        ss <- setup(cal,"inid")
        expect_identical(ss$plot.calibration,cal)
        zsd <- .np_with_seed(217L,.np_udens_joint_nn_inference(ss,d[c(2,20,37),,drop=FALSE],.05,49L,"pointwise"))
        expect_identical(zsd$settings$calibration,cal)
        expect_true(all(is.finite(zsd$bands$pointwise)))
        if (cal=="symmetric-sd") expect_equal(zsd$center-zsd$bands$pointwise[,1,1],zsd$bands$pointwise[,2,1]-zsd$center,tolerance=1e-12)
      }
      expect_error(.np_udens_joint_nn_state(b,d,"gaussian","asymmetric-sd",mixed=TRUE),"symmetric Gaussian")
      gst <- .np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"all")
      gg <- d[c(2L,20L,37L),,drop=FALSE]
      gp <- .np_udist_mixed_nn_plan(gst,gg)
      leaves <- vapply(seq_len(N),function(i) {
        counts <- rep.int(1L,N)
        counts[i] <- 0L
        .np_udist_joint_nn_value(gp,counts)
      },numeric(nrow(gg)))
      expected <- -sqrt((N-1L)/N)*(leaves-rowMeans(leaves))
      expect_equal(.np_udist_joint_nn_jackknife(gp),expected,tolerance=2e-10)
      gaussian <- .np_udens_joint_nn_inference(gst,gg,.05,59L,"pointwise")
      expect_identical(gaussian$settings$draws,0L)
      expect_equal(gaussian$se,sqrt(rowSums(expected^2)),tolerance=2e-10)
      expect_error(setup("pairs-percentile","geom"))
      grid <- d[c(2,20,37,68),,drop=FALSE]
      plan <- .np_udist_mixed_nn_plan(st,grid)
      expect_length(plan$axis,2L)
      counts <- rep.int(1L,N)
      counts[c(1L,2L)] <- c(0L,2L)
      expected <- fitted(npudens(bws=b,tdat=d[rep(seq_len(N),counts),,drop=FALSE],edat=grid))
      expect_equal(.np_udist_joint_nn_value(plan,counts,corrected=FALSE),as.numeric(expected),tolerance=2e-8)
      state <- .np_with_seed(217L,.np_udens_joint_nn_inference(st,grid,.05,49L,"pointwise"))
      expect_equal(state$original.center,as.numeric(fitted(npudens(bws=b,tdat=d,edat=grid))),tolerance=2e-8)
      expect_true(all(is.finite(state$bands$pointwise)))
      tied <- d
      tied[[which(numeric.axis)[2L]]][2L] <- tied[[which(numeric.axis)[2L]]][1L]
      expect_error(.np_udens_joint_nn_prepare(b,tied,"bias-corrected","bootstrap","inid","pairs-percentile","all"),"untied")
    }
  }
})

test_that("mixed beta NN density uses each known support and its fitted count", {
  n <- 96L
  d <- data.frame(group=factor(rep(1:3,32L)), a=3+seq_len(n)/40,
                  b=-11+((seq_len(n)*37L) %% 101L)/11)
  make <- function(type, ranks=c(15L,20L)) {
    npudensbw(dat=d, bws=c(.16,ranks), bwtype=type, ckertype="beta",
              ckerbound="fixed", ckerlb=c(3,-11), ckerub=c(6,-1), bandwidth.compute=FALSE)
  }
  for (type in c("generalized_nn","adaptive_nn")) {
    b <- make(type)
    prepare <- function(b, data=d) .np_udens_joint_nn_prepare(
      b,data,"bias-corrected","bootstrap","inid","pairs-percentile","all")
    st <- prepare(b)
    expect_equal(unname(st$lower),c(3,-11))
    expect_equal(unname(st$upper),c(6,-1))
    for (method in c("symmetric-sd", "asymmetric-sd")) {
      s <- .np_udens_joint_nn_prepare(b,d,"bias-corrected","bootstrap","inid",method,"all")
      g <- d[c(3L,19L,43L),,drop=FALSE]
      z <- .np_with_seed(664L,.np_udens_joint_nn_inference(s,g,.05,59L,c("pointwise","simultaneous","bonferroni")))
      jj <- z$intervals$simultaneous[,,1L]
      expect_true(all(z$se > 0) && all(jj[,1L] < z$center & jj[,2L] > z$center))
      if (method == "symmetric-sd") expect_equal(jj[,1L]+jj[,2L],2*z$center,tolerance=1e-12,ignore_attr=TRUE)
    }
    expect_false(.np_udens_nn_factor_profile(b,d))
    state <- .np_udens_range_prepare(b,d,"bias-corrected","asymptotic",NULL,NULL,"all")
    g <- d[c(3L,19L,43L),,drop=FALSE]
    plan <- .np_udist_mixed_nn_plan(state,g)
    j <- .np_udist_joint_nn_jackknife(plan)
    ones <- rep.int(1L,n)
    leave <- vapply(seq_len(n),function(i) {
      counts <- ones
      counts[i] <- 0L
      .np_udist_joint_nn_value(plan,counts)
    },numeric(nrow(g)))
    expect_equal(unname(j),unname(-sqrt((n-1)/n)*(leave-rowMeans(leave))),tolerance=2e-8)
    expect_identical(state$plot.law,"gaussian")
    expect_error(prepare(make(type,c(15,9))),"above 9")
    bad <- d
    bad$b[1] <- -11
    expect_error(prepare(b,bad),"support")
    grid <- d[c(3L,19L,43L),,drop=FALSE]
    grid$a[c(1L,3L)] <- c(3,6)
    grid$b[c(1L,3L)] <- c(-11,-1)
    plan <- .np_udist_mixed_nn_plan(st,grid)
    ct <- rep.int(1L,n)
    ct[c(1L,2L)] <- c(0L,2L)
    sel <- rep(seq_len(n),ct)
    expect_equal(.np_udist_joint_nn_value(plan,ct,corrected=FALSE),
                 as.numeric(fitted(npudens(bws=b,tdat=d[sel,,drop=FALSE],edat=grid))),
                 tolerance=2e-8)
    z <- .np_with_seed(667L,.np_udens_joint_nn_inference(st,grid,.05,59L,c("pointwise","simultaneous","bonferroni")))
    expect_identical(z$settings$calibration,"pairs-percentile")
    expect_identical(names(z$bands),c("pointwise","simultaneous","bonferroni"))
    expect_true(all(is.finite(unlist(z$bands))))
  }
})

test_that("two beta density axes retain their fitted bounds in the spacing calculation", {
  d <- data.frame(x=seq(.12,.85,length.out=72), g=factor(rep(1:3,24)),
                  v=cos(seq_len(72)*.71))
  for (ordered.factor in c(FALSE,TRUE)) for (type in c("adaptive_nn","generalized_nn")) {
    d$g <- factor(d$g,levels=1:3,ordered=ordered.factor)
    b <- npudensbw(dat=d,bws=c(24,.2,17),ckertype="beta",ckerbound="range",
                   bwtype=type,bandwidth.compute=FALSE)
    for (law in c("gaussian","inid")) {
      s <- .np_udens_joint_nn_state(b,d,law,"symmetric-sd",mixed=TRUE)
      expect_true(s$empirical.bounds)
      expect_identical(s$lower,b[["ckerlb"]][c(1L,3L)])
      expect_identical(s$upper,b[["ckerub"]][c(1L,3L)])
      targets <- d[c(1L,2L),]
      targets$x <- c(s$lower[1L],median(d$x))
      targets$v <- median(d$v)
      fitted.ref <- .np_udens_profile_window(s,targets,.05)
      known <- s
      known$empirical.bounds <- FALSE
      known.ref <- .np_udens_profile_window(known,targets,.05)
      expect_lt(fitted.ref[1L,1L],known.ref[1L,1L])
      expect_identical(fitted.ref[,2L],known.ref[,2L])
      expect_equal(.np_udist_joint_nn_value(.np_udist_mixed_nn_plan(s,targets),rep(1L,nrow(d)),corrected=FALSE),
                   as.numeric(fitted(npudens(bws=b,tdat=d,edat=targets))),tolerance=2e-10)
    }
  }
})
