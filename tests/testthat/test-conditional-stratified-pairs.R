test_that("stratified CDF respects the group-specific empirical reference and fixed support", {
  x <- data.frame(g=factor(rep(letters[1:4], c(19,24,37,44)), ordered=TRUE))
  y <- data.frame(y=(seq_len(nrow(x))-.5)/nrow(x))
  b <- npcdistbw(xdat=x, ydat=y, bws=c(.14,.2), bandwidth.compute=FALSE,
                 cykertype="beta", cykerbound="fixed", cykerlb=0, cykerub=1)
  ex <- x[rep(c(1L,44L,100L), each=5L), ,drop=FALSE]
  ey <- data.frame(y=rep(c(0,.25,.5,.75,1),3L))
  run <- function(x,y,ex,ey) .np_with_seed(852L,
    .np_conditional_strata_inference(b,x,y,ex,ey,199L,.05,TRUE))
  a <- run(x,y,ex,ey)
  edges <- ey$y %in% c(0,1)
  for (sc in c("pointwise","simultaneous","bonferroni")) {
    expect_equal(unname(a$bands[[sc]][edges,1L]),ey$y[edges])
    expect_equal(unname(a$bands[[sc]][edges,2L]),ey$y[edges])
  }
  expect_equal(unname(a$sample.size.by.group), c(19L,37L,44L))
  ag <- -expm1(log(.95)/3)
  for (level in unique(as.character(ex$g))) {
    at <- ex$g==level & !edges
    obs <- y$y[x$g==level]
    fn <- ecdf(obs)(ey$y[at])
    eps <- sqrt(log(2/ag)/(2*length(obs)))
    expect_true(all(a$bands$simultaneous[at,1L] <= pmax(0,fn-eps)))
    expect_true(all(a$bands$simultaneous[at,2L] >= pmin(1,fn+eps)))
  }
  set.seed(832)
  before <- .Random.seed
  z <- .np_conditional_strata_inference(b,x,y,ex[edges,,drop=FALSE],ey[edges,,drop=FALSE],199L,.05,TRUE)
  expect_identical(before,.Random.seed)
  expect_identical(z$draws,0L)
  expect_equal(z$critical,0)
  bad <- ex
  bad$g <- factor(bad$g)
  expect_error(run(x,y,bad,ey),"categorical target")
  task <- list(bsz=1L,value=matrix(c(0L,0L,3L),ncol=1L))
  plan <- list(ix=1L,iy=1L,groups=list(1:2),signed=matrix(1,1L,3L))
  expect_error(.np_conditional_strata_block(task,plan),"empty displayed group")
})

test_that("stratified CDFs recognize only declared radial support endpoints", {
  x <- data.frame(g=factor(rep(c("a","b"), each=32L)))
  y <- data.frame(y=seq(.08,.92,length.out=64L))
  g <- x[c(1L,33L,33L),,drop=FALSE]
  control <- np_conditional_bias_control("stratified-pairs")
  check <- function(b,cdf) .np_conditional_control(control,b,cdf,"bootstrap",
    "bias-corrected","default","inid",FALSE,FALSE,FALSE)
  for (k in c("gaussian","epanechnikov","uniform")) {
    for (bounds in list(c(0,1),c(0,Inf),c(-Inf,1))) {
      a <- list(formula=y~g,data=cbind(x,y),cykertype=k,cykerbound="fixed",
                cykerlb=bounds[1L],cykerub=bounds[2L],bws=c(.2,.08),bandwidth.compute=FALSE)
      b <- do.call(npcdistbw,a)
      expect_true(check(b,TRUE))
      density <- do.call(npcdensbw,a)
      expect_true(check(density,FALSE))
      faces <- bounds[is.finite(bounds)]
      ey <- data.frame(y=rep_len(faces,3L))
      z <- .np_conditional_strata_inference(b,x,y,g,ey,99L,.05,TRUE)
      density.band <- .np_with_seed(891L,.np_conditional_strata_inference(density,x,y,g,ey,99L,.05,FALSE))
      expect_true(all(density.band$bands$simultaneous[,2L] > density.band$bands$simultaneous[,1L]))
      expect_identical(z$draws,0L)
      for (sc in names(z$bands)) {
        expect_equal(unname(z$bands[[sc]][,1L]),ey$y)
        expect_equal(unname(z$bands[[sc]][,2L]),ey$y)
      }
      outside <- ey
      outside$y[1L] <- if (is.finite(bounds[1L])) bounds[1L]-.01 else bounds[2L]+.01
      expect_error(.np_conditional_strata_inference(b,x,y,g,outside,99L,.05,TRUE),
                   "declared response support")
    }
  }
  ranged <- npcdistbw(y~g,data=cbind(x,y),cykertype="uniform",cykerbound="range",
                      bws=c(.2,.08),bandwidth.compute=FALSE)
  expect_true(check(ranged,TRUE))
  density <- npcdensbw(y~g,data=cbind(x,y),cykertype="uniform",cykerbound="range",
                       bws=c(.2,.08),bandwidth.compute=FALSE)
  expect_true(check(density,FALSE))
  targets <- data.frame(y=c(ranged$cykerlb,.5,ranged$cykerub))
  z <- .np_with_seed(891L,.np_conditional_strata_inference(ranged,x,y,g,targets,99L,.05,TRUE))
  expect_identical(z$structural.endpoints,integer())
  expect_identical(z$draws,99L)
  for (band in z$bands)
    expect_true(all(band[,2L] > band[,1L]))
  targets$y[2L] <- ranged$cykerub + .1
  expect_error(.np_conditional_strata_inference(ranged,x,y,g,targets,99L,.05,TRUE),
               "fitted response range")
})

test_that("categorical fitted-range Gaussian CDF keeps empirical endpoints uncertain", {
  nx <- 192L
  x <- data.frame(g = factor(rep(c("first", "second", "third"), length.out = nx)))
  y <- data.frame(v = sin(seq_len(nx) * .46) + as.integer(x$g)/3)
  bw <- npcdistbw(xdat=x, ydat=y, bws=c(.25,.18), bandwidth.compute=FALSE,
                  cykertype="epanechnikov", cykerbound="range")
  ex <- x[rep(1:3, each=4L), , drop=FALSE]
  ey <- data.frame(v=rep(c(bw$cykerlb,-.1,.6,bw$cykerub),3L))
  request <- function(b, cdf=TRUE, method="asymptotic")
    .np_conditional_control(np_conditional_bias_control("jackknife"),b,cdf,method,
                            "bias-corrected","default","inid",FALSE,FALSE,FALSE)
  expect_true(request(bw))
  expect_error(request(bw,TRUE,"bootstrap"), "asymptotic")
  fixed <- npcdistbw(xdat=x, ydat=y, bws=c(.25,.18), bandwidth.compute=FALSE,
                     cykertype="epanechnikov",cykerbound="fixed",cykerlb=-2,cykerub=3)
  expect_true(request(fixed))
  whole <- npcdistbw(xdat=x, ydat=y, bws=c(.25,.18), bandwidth.compute=FALSE,
                     cykertype="epanechnikov",cykerbound="none")
  beta <- npcdistbw(xdat=x, ydat=y, bws=c(.25,.18), bandwidth.compute=FALSE,
                    cykertype="beta",cykerbound="fixed",cykerlb=-2,cykerub=3)
  expect_true(request(whole))
  expect_true(request(beta))
  expect_error(request(beta,method="bootstrap"),"asymptotic")

  edge.x <- x[1:3,,drop=FALSE]
  edge.y <- data.frame(v=c(-2,3,-2))
  edge <- .np_conditional_strata_inference(fixed,x,y,edge.x,edge.y,199L,.05,TRUE,TRUE)
  expect_identical(edge$draws,0L)
  expect_identical(edge$se,c(0,0,0))
  for (limits in edge$bands) {
    expect_identical(unname(limits[,1L]),c(0,1,0))
    expect_identical(unname(limits[,2L]),c(0,1,0))
  }
  tiny <- npcdistbw(xdat=x, ydat=y, bws=c(.0001,.18), bandwidth.compute=FALSE,
                    cykertype="gaussian",cykerbound="fixed",cykerlb=-2,cykerub=3)
  far <- data.frame(v=rep(2.98,nrow(edge.x)))
  expect_error(.np_conditional_strata_inference(tiny,x,y,edge.x,far,199L,.05,TRUE,TRUE),
               "variation is numerically unresolved|scale is unrepresentable")
  run <- function(band) .np_conditional_strata_inference(bw,x,y,ex,ey,199L,.05,TRUE,TRUE,band)
  set.seed(581L)
  entry <- .Random.seed
  point <- run("pointwise")
  expect_identical(.Random.seed,entry)
  expect_identical(point$draws,0L)
  expect_named(point$bands,"pointwise")
  joint <- .np_with_seed(824L,run("all"))
  expect_identical(.Random.seed,entry)
  expect_identical(joint$draws,199L)
  expect_identical(joint$law,"gaussian")
  expect_identical(joint$bands$pointwise,point$bands$pointwise)
  edges <- ey$v %in% c(bw$cykerlb,bw$cykerub)
  expect_identical(joint$structural.endpoints,integer())
  expect_true(all(joint$se[edges]==0))
  for (b in joint$bands) {
    expect_equal(unname(rowMeans(b)),joint$center,tolerance=2e-13)
    expect_true(all(b[edges,2L] > b[edges,1L]))
  }
  # Replaying two target tiles reproduces the full panel's Gaussian process.
  w <- rbind(seq(.1,.8,length.out=12L),seq(.85,.04,length.out=12L),rep(0,12L))
  groups <- list(1:6,7:12)
  ix <- c(1L,2L,1L,2L)
  iy <- c(1L,2L,3L,1L)
  mu <- vapply(seq_along(ix), function(i)mean(w[iy[i],groups[[ix[i]]]]),0)
  draw <- function(tile) .np_with_seed(421L,.np_conditional_strata_gaussian(w,mu,groups,ix,iy,99L,TRUE,tile))
  expect_equal(draw(1L),draw(4L),tolerance=1e-12)
})

test_that("conditional pairs group by both ordered and unordered factor codes", {
  x <- expand.grid(a=factor(c("A","A.B","D")),b=ordered(c("B.C","C")))
  x <- x[rep(seq_len(nrow(x)), each=16L),,drop=FALSE]
  y <- data.frame(y=sin(seq_len(nrow(x))*.51)+as.integer(x$a))
  ex <- unique(x[c(1,81,17,33,49,65),,drop=FALSE])
  ey <- data.frame(y=seq(.2,1.8,length.out=nrow(ex)))
  for (cdf in c(TRUE,FALSE)) {
    bw <- if(cdf) npcdistbw else npcdensbw
    b <- bw(xdat=x,ydat=y,bws=c(.18,.21,.42),bandwidth.compute=FALSE)
    admit <- function(b) .np_conditional_strata_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf)
    expect_true(admit(b))
    gaussian <- function(b) .np_conditional_strata_admit(b,"asymptotic",NULL,"default",
      FALSE,FALSE,FALSE,cdf,gaussian=TRUE)
    expect_true(gaussian(b))
    uniform <- b
    uniform$cykertype <- "uniform"
    expect_true(admit(uniform))
    expect_true(gaussian(uniform))
    invalid <- b
    invalid$xnord <- 0L
    expect_error(gaussian(invalid), if (cdf) "local-constant levels" else "density jackknife requires")
    a <- .np_with_seed(191L,.np_conditional_strata_inference(b,x,y,ex,ey,99L,.05,cdf))
    expect_equal(a$category.profiles,ex)
    expect_identical(unname(a$sample.size.by.group),rep(16L,6))
    expect_identical(a$grid,cbind(ex,ey))
    keep <- x$a!=ex$a[2] | x$b!=ex$b[2]
    expect_error(.np_conditional_strata_inference(b,x[keep,],y[keep,,drop=FALSE],ex,ey,99L,.05,cdf),"two observations")
    wrong <- ex
    wrong$b <- factor(wrong$b, ordered=FALSE)
    expect_error(.np_conditional_strata_inference(b,x,y,wrong,ey,99L,.05,cdf),"categorical target")
    for (key in c("cykerbound","cykertype","cykerorder","type","xnord")) {
      bad <- b
      bad[[key]] <- switch(key,cykerbound="range",cykertype="beta",cykerorder=4L,
                           type="adaptive_nn",xnord=0L)
      expect_error(admit(bad),"stratified-pairs")
    }
  }
})

test_that("categorical density treats fitted boundaries as uncertain", {
  x <- data.frame(group=factor(rep(letters[1:2],each=40L)))
  y <- data.frame(y=seq(.14,.9,length.out=80L))
  d <- cbind(x,y)
  b <- npcdensbw(y~group,data=d,cykertype="uniform",cykerbound="range",
                 bws=c(.14,.18),bandwidth.compute=FALSE)
  supplied <- b
  supplied$cykerbound <- "fixed"
  ex <- x[c(1L,41L),,drop=FALSE]
  ey <- data.frame(y=c(b$cykerlb,b$cykerub))
  calc <- function(bw) .np_with_seed(234L,.np_conditional_strata_inference(
    bw,x,y,ex,ey,99L,.05,FALSE))
  obs <- calc(b)
  ext <- calc(supplied)
  expect_equal(obs$original,ext$original)
  expect_equal(obs$center,ext$center)
  expect_equal(obs$se,ext$se)
  for (sc in names(obs$bands)) {
    expect_true(all(obs$bands[[sc]][,1L]<=ext$bands[[sc]][,1L]+1e-14))
    expect_true(all(obs$bands[[sc]][,2L]>=ext$bands[[sc]][,2L]-1e-14))
  }
  expect_gt(max(ext$bands$simultaneous[,1L]-obs$bands$simultaneous[,1L]),1e-4)
  bad <- b
  bad$cykertype <- "beta"
  expect_error(.np_conditional_control(np_conditional_bias_control("stratified-pairs"),
    bad,FALSE,"bootstrap","bias-corrected","default","inid",FALSE,FALSE,FALSE),"stratified-pairs")
})

test_that("categorical asymptotic density uses its fixed whole-line donor", {
  x <- data.frame(group=factor(rep(letters[1:3],each=25L)))
  y <- data.frame(y=cos(seq_len(nrow(x))*.18))
  for (k in c("gaussian","epanechnikov","uniform")) {
    b <- npcdensbw(xdat=x,ydat=y,bws=c(.18,.32),bandwidth.compute=FALSE,cykertype=k)
    ctrl <- np_conditional_bias_control("jackknife")
    accept <- function(b) .np_conditional_control(ctrl,b,FALSE,"asymptotic",
      "bias-corrected","default",NULL,FALSE,FALSE,FALSE)
    expect_true(accept(b))
    expect_identical(.np_conditional_display_construction(ctrl,"default",b),"stratified-density-jackknife")
    higher <- b
    higher$cykerorder <- 4L
    expect_error(accept(higher),"second-order")
    unsupported <- b
    unsupported$type <- "adaptive_nn"
    expect_error(accept(unsupported),"fixed")
  }
})

test_that("stratified CDFs accept both known finite bounds for the two-factor profile", {
  x <- data.frame(a=factor(rep(1:3,each=24)),b=ordered(rep(1:2,36)))
  y <- data.frame(y=seq(.01,.99,length.out=nrow(x)))
  for (kernel in c("gaussian","epanechnikov","uniform","beta")) {
    bw <- npcdistbw(xdat=x,ydat=y,bws=c(.14,.11,.16),bandwidth.compute=FALSE,
                    cykertype=kernel,cykerbound="fixed",cykerlb=0,cykerub=1)
    admit <- function(b,cdf,gaussian)
      .np_conditional_strata_admit(b,if (gaussian) "asymptotic" else "bootstrap",
        "inid","default",FALSE,FALSE,FALSE,cdf,gaussian)
    for (gaussian in c(FALSE,TRUE)) {
      expect_true(admit(bw,TRUE,gaussian))
      if (kernel == "beta")
        expect_error(admit(bw,FALSE,gaussian),"stratified-pairs|density jackknife")
      else expect_true(admit(bw,FALSE,gaussian))
      range <- bw; range$cykerbound <- "range"
      expect_true(admit(range,TRUE,gaussian))
      half <- bw; half$cykerub <- Inf
      expect_error(admit(half,TRUE,gaussian),"stratified-pairs|local-constant levels")
      ex <- x[c(1L,2L,3L),,drop=FALSE]; ey <- data.frame(y=c(0,.5,1))
      actual <- .np_with_seed(351L,.np_conditional_strata_inference(bw,x,y,ex,ey,99L,.05,TRUE,gaussian))
      expect_equal(actual$center[c(1L,3L)],c(0,1))
      expect_equal(actual$se[c(1L,3L)],c(0,0))
      for (v in actual$bands) expect_equal(unname(v[c(1L,3L),]),cbind(c(0,1),c(0,1)))
    }
  }
})

test_that("two categorical CDF predictors respect the qualified predictor kernels", {
  y <- data.frame(y=seq(.02,.98,length.out=72))
  for (ordered in c(FALSE, TRUE)) {
    x <- data.frame(a=factor(rep(1:3,each=24),ordered=ordered),
                    b=factor(rep(1:2,36),ordered=ordered))
    for (known in c(FALSE, TRUE)) {
      args <- list(xdat=x,ydat=y,bws=c(.14,.12,.2),bandwidth.compute=FALSE)
      if (known) args <- c(args,list(cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1))
      bw <- do.call(npcdistbw,args)
      for (gaus in c(FALSE, TRUE)) {
        admit <- function(b,cdf) .np_conditional_strata_admit(b,
          if(gaus) "asymptotic" else "bootstrap","inid","default",FALSE,FALSE,FALSE,cdf,gaus)
        expect_true(admit(bw,TRUE))
        expect_error(admit(bw,FALSE),"stratified-pairs|density jackknife")
        other <- bw
        if(ordered) other$oxkertype <- "wangvanryzin" else other$uxkertype <- "liracine"
        expect_error(admit(other,TRUE),"stratified-pairs|local-constant levels")
      }
    }
  }
})

test_that("two-factor density pairs accept two known radial finite bounds", {
  x <- data.frame(a=ordered(rep(1:2,36)),b=factor(rep(1:3,each=24)))
  y <- data.frame(y=seq(.01,.99,length.out=nrow(x)))
  for (kernel in c("gaussian","epanechnikov","uniform")) {
    b <- npcdensbw(xdat=x,ydat=y,bws=c(.14,.12,.18),bandwidth.compute=FALSE,
                   cykertype=kernel,cykerbound="fixed",cykerlb=0,cykerub=1)
    admit <- function(b,law="inid") .np_conditional_strata_admit(
      b,"bootstrap",law,"default",FALSE,FALSE,FALSE,FALSE,FALSE)
    expect_true(admit(b))
    expect_error(admit(b,"geom"),"stratified-pairs")
    partial <- b; partial$cykerub <- Inf
    expect_true(admit(partial))
    sample <- b; sample$cykerbound <- "range"
    expect_error(admit(sample),"stratified-pairs")
    ex <- x[c(1,2,3),,drop=FALSE]
    z <- .np_with_seed(391L,.np_conditional_strata_inference(b,x,y,ex,data.frame(y=c(0,.5,1)),99L,.05,FALSE,FALSE))
    expect_true(all(is.finite(z$bands$simultaneous)))
    expect_true(all(z$bands$simultaneous[,2] > z$bands$simultaneous[,1]))
  }
})

test_that("two-factor Gaussian bounded density uses the protected pointwise scale", {
  x <- data.frame(a=ordered(rep(1:2,36)),b=factor(rep(1:3,each=24)))
  y <- data.frame(y=seq(.01,.99,length.out=nrow(x)))
  b <- npcdensbw(xdat=x,ydat=y,bws=c(.14,.12,.18),bandwidth.compute=FALSE,
                 cykerbound="fixed",cykerlb=0,cykerub=1)
  ex <- x[c(1,2,3),,drop=FALSE];ey <- data.frame(y=c(0,.5,1))
  calc <- function(sc) .np_with_seed(231L,.np_conditional_strata_inference(
    b,x,y,ex,ey,99L,.05,FALSE,TRUE,band=sc))
  point <- calc("pointwise");joint <- calc("all")
  expect_equal(point$bands$pointwise,joint$bands$pointwise)
  expect_identical(point$draws,0L)
  expect_identical(joint$draws,99L)
  expect_match(joint$endpoint.construction,"protected pointwise scale")
  expect_true(all(joint$bands$simultaneous[,1] <= joint$bands$pointwise[,1]))
  expect_true(all(joint$bands$simultaneous[,2] >= joint$bands$pointwise[,2]))
  half <- b;half$cykerub <- Inf
  expect_false(.np_conditional_strata_density_profile(half))
})

test_that("half-line density uses unique endpoint groups and the stated bin ties", {
  d <- c(0,.1,.2,.3,.4,.6,1)
  gr <- list(1:7)
  original <- setNames(rep(list(array(0,c(3L,2L,1L))),3L),
                       c("pointwise","simultaneous","bonferroni"))
  evaluate <- function(y, lower) .np_conditional_strata_half_line_limits(
    original,c(1L,3L),c(1L,1L,1L),gr,y,0,lower,.4,2L,.05)
  res <- evaluate(d,TRUE)
  expect_identical(res,evaluate(-d,FALSE))
  for (sc in names(res)) {
    families <- if (sc=="bonferroni") 2L else 1L
    tail <- .05/(4*families)
    # Closed on the near side of both bin boundaries.
    p1 <- binom.test(3L,7L,conf.level=1-2*tail)$conf.int
    p2 <- binom.test(2L,7L,conf.level=1-2*tail)$conf.int
    expect_equal(res[[sc]][1L,2L,1L],(3*p1[2L]-p2[1L])/.4)
    expect_identical(res[[sc]][1L,,1L],res[[sc]][3L,,1L])
    expect_identical(res[[sc]][2L,,1L],original[[sc]][2L,,1L])
  }
})

test_that("mixed factor CDFs retain uncertainty at both empirical extrema", {
  x <- data.frame(a=ordered(rep(1:2,36)),b=factor(rep(1:3,each=24)))
  y <- data.frame(y=seq(.02,.98,length.out=nrow(x)))
  b <- npcdistbw(xdat=x,ydat=y,bws=c(.13,.12,.18),bandwidth.compute=FALSE,
                 cykerbound="range")
  at <- x[c(1L,2L,1L,2L),,drop=FALSE]
  grid <- data.frame(y=rep(c(b$cykerlb,b$cykerub),each=2L))
  for (ga in c(FALSE,TRUE)) {
    expect_true(.np_conditional_strata_admit(b,if(ga)"asymptotic"else"bootstrap",
                if(ga)NULL else"inid","default",FALSE,FALSE,FALSE,TRUE,ga))
    z <- .np_with_seed(531L,.np_conditional_strata_inference(b,x,y,at,grid,99L,.05,TRUE,ga))
    expect_length(z$structural.endpoints,0L)
    for (sc in names(z$bands))
      expect_true(all(z$bands[[sc]][,2] > z$bands[[sc]][,1]))
  }
})
