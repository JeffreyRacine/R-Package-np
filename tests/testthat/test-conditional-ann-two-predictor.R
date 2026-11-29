test_that("Gaussian adaptive conditional pairs bands retain both predictor coordinates", {
  n <- 105L
  t <- seq_len(n)
  d <- data.frame(x = (t + sin(t)/3)/n, z = ((t*19L) %% 107L)/107)
  d$y <- sin(3*d$x) + d$z + cos(t)
  g <- data.frame(x = c(.4,.4,.61,.4), y = c(.3,.3,.2,.3), x2 = c(.33,.67,.42,.33))
  for (cdf in c(TRUE, FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    b <- make(y ~ x + z, data = d, bwtype = "adaptive_nn", regtype = "lc",
              bws = c(24,20,29), bandwidth.compute = FALSE)
    expect_true(.np_conditional_ann_admit(b, "bootstrap", "inid", "default", FALSE, FALSE, FALSE, cdf = cdf))
    run <- function(grid)
      .np_with_seed(431L, .np_conditional_ann_inference(b, d$x, d$y, grid, 49L, .05, cdf, other.x = d$z))
    a <- run(g)
    v <- run(g[1:3, ])
    expect_equal(a$physical.bandwidth, c(.npcdhat_physical_bandwidth(b, "x"), .npcdhat_physical_bandwidth(b, "y")))
    expect_equal(a$center[c(1L,4L)], rep(a$center[1L], 2L))
    expect_gt(abs(a$center[1L]-a$center[2L]), 1e-4)
    for (scope in names(a$bands)) expect_equal(a$bands[[scope]][1:3,,drop=FALSE], v$bands[[scope]])
    native <- if (cdf) npcdist else npcdens
    raw <- fitted(native(bws=b, txdat=d[c("x","z")], tydat=d["y"],
                         exdat=data.frame(x=g$x,z=g$x2), eydat=g["y"]))
    expect_equal(as.numeric(raw), a$original, tolerance=1e-10)
    out <- g
    out$x2[1L] <- max(d$z)
    expect_true(all(is.finite(run(out)$bands$simultaneous)))
    out$x2[1L] <- max(d$z) + 1
    expect_error(run(out), "both observed predictor ranges")
    for (calibration in c("symmetric-sd", "asymmetric-sd")) {
      expect_true(.np_conditional_ann_admit(b, "bootstrap", "inid", calibration, FALSE, FALSE, FALSE, cdf=cdf))
      sd.run <- function(at) .np_with_seed(862L, .np_conditional_ann_inference(
        b, d$x, d$y, at, 99L, .05, cdf, paired.sd=TRUE,
        asymmetric=identical(calibration, "asymmetric-sd"), other.x=d$z))
      sd.fit <- sd.run(g)
      expect_identical(sd.fit$calibration, calibration)
      expect_equal(sd.fit$original, a$original, tolerance=1e-12)
      expect_equal(sd.fit$center, a$center, tolerance=1e-12)
      expect_true(all(is.finite(sd.fit$se) & sd.fit$se > 0))
      if (cdf && calibration == "symmetric-sd") {
        outer <- g
        outer$x2[c(1L,4L)] <- max(d$z)
        qualified <- sd.run(outer)
        expect_match(qualified$endpoint.construction,"local HC3 maximum at outer predictor targets")
        expect_equal(qualified$bands$simultaneous[1L,],qualified$bands$simultaneous[4L,])
        expect_equal(rowMeans(qualified$bands$simultaneous),qualified$center,tolerance=1e-12)
      }
      unique.fit <- sd.run(g[1:3, ])
      for (scope in names(sd.fit$bands))
        expect_equal(sd.fit$bands[[scope]][1:3,,drop=FALSE], unique.fit$bands[[scope]])
    }
    expect_true(.np_conditional_ann_admit(b, "asymptotic", NULL, "default", FALSE, FALSE, FALSE, gaussian=TRUE, cdf=cdf))
    expect_error(.np_conditional_ann_admit(b, "asymptotic", NULL, "default", TRUE, FALSE, FALSE, gaussian=TRUE, cdf=cdf), "two-predictor")
    expect_error(.np_conditional_ann_admit(b, "bootstrap", "fixed", "default", FALSE, FALSE, FALSE), "two-predictor")
    expect_error(.np_conditional_ann_admit(b, "bootstrap", "inid", "default", TRUE, FALSE, FALSE), "two-predictor")
  }
})

test_that("Gaussian generalized pairs profiles use both query radii and refuse a singular local design", {
  t <- seq_len(120L)
  d <- data.frame(x = sin(.2*t)+.001*t, z = cos(.13*t)+.002*t, y = cos(.3*t)+sin(t))
  g <- data.frame(x = c(-.24,.30,.30,-.24), x2 = c(.32,.11,-.31,.32), y = c(.1,.2,.2,.1))
  for (cdf in c(TRUE, FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    native <- if (cdf) npcdist else npcdens
    b <- make(y ~ x + z, data = d, regtype = "lc", bwtype = "generalized_nn",
              bws = c(22,25,29), bandwidth.compute = FALSE)
    expect_true(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=cdf))
    draw <- function(grid, other = d$z)
      .np_with_seed(163L, .np_conditional_ann_inference(b,d$x,d$y,grid,49L,.05,cdf,other.x=other))
    v <- draw(g)
    expect_match(v$endpoint.construction,"local-linear")
    raw <- fitted(native(bws=b,txdat=d[c("x","z")],tydat=d["y"],exdat=data.frame(x=g$x,z=g$x2),eydat=g["y"]))
    expect_equal(v$original,as.numeric(raw),tolerance=1e-9)
    reduced <- draw(g[1:3,])
    for (scope in names(v$bands)) expect_equal(v$bands[[scope]][1:3,,drop=FALSE],reduced$bands[[scope]])
    bad <- g
    bad$x2 <- bad$x
    expect_error(draw(bad,d$x),"singular local conditional-indicator design")
  }
})

test_that("two-predictor generalized pairs SD uses the requested calibration and budgets the second predictor", {
  i <- seq_len(120L)
  d <- data.frame(x = sin(.2*i)+.001*i, z = cos(.13*i)+.002*i, y = cos(.3*i)+sin(i))
  g <- data.frame(x = c(-.2,.3), x2 = c(.32,.11), y = c(.1,.2))
  for (cdf in c(TRUE,FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    bw <- make(y~x+z, data=d, regtype="lc", bwtype="generalized_nn",
               bws=c(22,25,29), bandwidth.compute=FALSE)
    for (asymmetric in c(FALSE,TRUE)) {
      calibration <- if (asymmetric) "asymmetric-sd" else "symmetric-sd"
      expect_true(.np_conditional_ann_admit(bw, "bootstrap", "inid", calibration, FALSE, FALSE, FALSE, cdf=cdf))
      v <- .np_with_seed(163L, .np_conditional_ann_inference(bw,d$x,d$y,g,99L,.05,cdf,
                         paired.sd=TRUE,asymmetric=asymmetric,other.x=d$z))
      expect_identical(v$calibration,calibration)
      expect_equal(v$B,99L)
      expect_true(all(is.finite(v$se) & v$se>0))
      for (band in v$bands) expect_true(all(band[,1L]<=v$center & v$center<=band[,2L]))
    }
  }
  # Structural boundary targets permit a resource check without allocating draws.
  plan <- list(x=numeric(1000),gx=numeric(1800),gy=0,indicator=list(),edge.index=1L)
  budget <- function(p) .np_conditional_pairs_sd_draws(p,0,49L,.05,1L)$bytes
  expect_lt(budget(plan),256*1024^2)
  plan$x2 <- plan$x
  expect_error(budget(plan),"256 MiB")
})

test_that("two-predictor generalized jackknife reproduces literal deletion", {
  i <- seq_len(57L)
  x <- i
  z <- 100 * (i * 11L %% 59L)
  y <- (i * 13L %% 61L)/9
  p <- list(x=x, x2=z, y=y, ox=order(x), ox2=order(z), oy=order(y),
            gx=c(21,36), gx2=c(1300,2600), gy=c(1.5,2.5),
            index=cbind(1:2,1:2), rank=c(11L,9L), rank2=13L,
            conditioning.kernel="gaussian", kernel="gaussian", physical.span=1)
  for (cdf in c(FALSE,TRUE)) {
    p$cdf <- cdf
    p$response <- list(grid=p$gy, kernel="gaussian", ann=FALSE)
    d <- .np_conditional_gnn_donors(p, rep(1L,length(i)))
    factor <- .np_conditional_gnn_delete_factor(p,.np_conditional_gnn_delete_layers(p,d),1:2)
    leave <- vapply(i,function(drop) vapply(1:2,function(j) {
      dx <- x[-drop] - p$gx[j]
      dz <- z[-drop] - p$gx2[j]
      dy <- p$gy[j] - y[-drop]
      h <- c(sort(abs(dx))[11],sort(abs(dz))[13],sort(abs(dy))[9])
      level <- function(scale) {
        w <- dnorm(dx/(scale*h[1L])) * dnorm(dz/(scale*h[2L]))
        r <- scale*h[3L]
        sum(w*(if(cdf) pnorm(dy/r) else dnorm(dy/r)/r))/sum(w)
      }
      2*level(1)-level(sqrt(2))
    },0),numeric(2L))
    expect_equal(factor,-sqrt((length(i)-1)/length(i))*(leave-rowMeans(leave)),tolerance=1e-11)
  }
})

test_that("two-predictor Gaussian deletion states are charged to the workspace", {
  plan <- list(x=numeric(1000L), gx=numeric(750L), gy=1, cdf=TRUE,
               indicator=list(), edge.index=1L, gnn=TRUE)
  budget <- function(p) .np_conditional_gnn_gaussian(p, NULL, data.frame(x=0,y=1),
    c(4,5), 1, 1, 1, matrix(1,1L,2L), 99L, .05, "pointwise")
  expect_lt(budget(plan)$estimated.numerical.bytes,256*1024^2)
  plan$x2 <- plan$x
  expect_error(budget(plan),"exceeds the 256 MiB")
})

test_that("two-predictor adaptive Gaussian factors use each surviving donor's radii", {
  i <- seq_len(39L)
  x <- i; z <- (7L*i %% 41L)*100; y <- (13L*i %% 41L)/9
  p <- list(x=x, x2=z, y=y, ox=order(x), ox2=order(z), oy=order(y),
            gx=c(13,25), gx2=c(2200,1500), gy=c(1.5,2.5), index=cbind(1:2,1:2),
            rank=c(9L,8L), rank2=12L, conditioning.kernel="gaussian", kernel="gaussian", physical.span=1)
  radius <- function(x,k) vapply(x,function(t)sort(abs(x-t))[k+1L],0)
  for (cdf in c(FALSE,TRUE)) {
    p$cdf <- cdf
    donors <- .np_conditional_ann_donors(p,rep(1L,length(i)))
    cache <- .np_conditional_ann_delete_layers(p,donors)
    factor <- .np_conditional_ann_delete_factor(p,cache,1:2)
    leave <- vapply(i,function(drop) {
      u <- x[-drop]; v <- z[-drop]; t <- y[-drop]
      rx <- radius(u,9L); rz <- radius(v,12L); ry <- radius(t,8L)
      vapply(1:2,function(j) {
        fit <- function(s) {
          w <- (dnorm((u-p$gx[j])/(s*rx))/rx) * (dnorm((v-p$gx2[j])/(s*rz))/rz)
          dy <- (p$gy[j]-t)/(s*ry)
          weighted.mean(if(cdf) pnorm(dy) else dnorm(dy)/(s*ry),w)
        }
        2*fit(1)-fit(sqrt(2))
      },0)
    },numeric(2L))
    expect_equal(factor,-sqrt((length(i)-1)/length(i))*(leave-rowMeans(leave)),tolerance=1e-11)
    hi <- p
    hi$rank2 <- length(i)-1L
    expect_error(.np_conditional_ann_delete_layers(hi,donors),"exceeds the remaining neighbour count")
  }
})

test_that("compact responses use qualified independent intervals on two Gaussian predictors", {
  i <- seq_len(64L)
  d <- data.frame(x=sin(i/7), z=cos(i/3), y=sin(i/11))
  for (bw in c("generalized_nn", "adaptive_nn")) {
    for (kernel in c("epanechnikov", "uniform")) {
      b <- npcdensbw(y~x+z, data=d, regtype="lc", bwtype=bw, cykertype=kernel,
                     bandwidth.compute=FALSE, bws=c(16,14,15))
      admit <- function(obj=b, law="inid", calibration="default", gaussian=FALSE) {
        .np_conditional_ann_admit(obj, if (gaussian) "asymptotic" else "bootstrap",
                                  law, calibration, FALSE, FALSE, FALSE, gaussian=gaussian)
      }
      expect_true(admit())
      expect_error(admit(law="fixed"), "two-predictor")
      expect_error(admit(law="geom"), "two-predictor")
      expect_true(admit(calibration="symmetric-sd"))
      expect_true(admit(calibration="asymmetric-sd"))
      expect_true(admit(law=NULL,gaussian=TRUE))
      alternative <- b
      alternative$cykerorder <- 4L
      expect_error(admit(alternative), "two-predictor")
      alternative <- b
      alternative$cykerub <- 1
      expect_error(admit(alternative), "two-predictor")
      alternative <- b
      alternative$cxkertype <- "uniform"
      expect_true(admit(alternative))
    }
  }
})

test_that("two-predictor compact conditioning respects kernel faces and tested CDF scope", {
  delta <- matrix(c(-1, 0, 1, 2), nrow=2)
  expect_identical(.np_conditional_compact_predictor_values(delta,c(1,2),"uniform",FALSE),
                   .5 * (abs(delta) < c(1,2)))
  expect_identical(.np_conditional_compact_predictor_values(delta,c(1,2),"uniform",TRUE),
                   .5 * sweep(abs(delta),2L,c(1,2),"<"))
  for (query in c(FALSE,TRUE)) {
    u <- if (query) sweep(delta,2L,c(1,2),"/") else delta / c(1,2)
    expect_identical(.np_conditional_compact_predictor_values(delta,c(1,2),"epanechnikov",query),
                     (.75/sqrt(5))*pmax(1-u^2/5,0))
  }
  expect_error(.np_conditional_compact_predictor_values(delta,c(1,2),"beta",FALSE),
               "unsupported compact")
  d <- data.frame(x=sin(seq_len(64)/7),z=cos(seq_len(64)/3),y=sin(seq_len(64)/11))
  for (bw in c("adaptive_nn","generalized_nn")) for (k in c("epanechnikov","uniform")) {
    b <- npcdistbw(y~x+z,data=d,regtype="lc",bwtype=bw,cxkertype=k,
                  bandwidth.compute=FALSE,bws=c(16,14,15))
    admit <- function(cdf, law="inid", calibration="default", obj=b)
      .np_conditional_ann_admit(obj,"bootstrap",law,calibration,FALSE,FALSE,FALSE,cdf=cdf)
    expect_true(admit(FALSE))
    if (bw=="generalized_nn" && k=="uniform") expect_error(admit(TRUE),"two-predictor")
    else expect_true(admit(TRUE))
    expect_error(admit(FALSE,"fixed"),"two-predictor")
    expect_true(admit(FALSE,calibration="symmetric-sd"))
    expect_true(admit(FALSE,calibration="asymmetric-sd"))
    if (bw == "generalized_nn" && k == "uniform") {
      deletion <- function(obj)
        .np_conditional_ann_admit(obj,"asymptotic",NULL,"default",FALSE,FALSE,FALSE,
                                  gaussian=TRUE,cdf=TRUE)
      expect_true(deletion(b))
      alternative <- b
      alternative$cykertype <- "uniform"
      expect_true(deletion(alternative))
      x <- d$x
      other <- d$z
      grid <- data.frame(x=median(x),x2=median(other),y=median(d$y))
      reject <- function(a) .np_conditional_ann_inference(alternative,x,d$y,a,99L,.05,
                                                TRUE,gaussian=TRUE,other.x=other)
      outside <- grid
      outside$x <- unname(quantile(x,.15))
      expect_error(reject(outside),"central 60 percent")
      outside <- grid
      outside$x2 <- unname(quantile(other,.85))
      expect_error(reject(outside),"central 60 percent")
      expect_error(admit(TRUE,calibration="symmetric-sd"),"two-predictor")
    }
    if (bw == "adaptive_nn" && k == "uniform") {
      epanechnikov <- b
      epanechnikov$cykertype <- "epanechnikov"
      expect_true(admit(TRUE, calibration="asymmetric-sd", obj=epanechnikov))
    }
    alternative <- b
    alternative$cxkerlb <- 0
    expect_error(admit(FALSE,obj=alternative),"two-predictor")
  }
})

test_that("directional conditional CDF roots retain the upper-tail precision", {
  # Fixed CV ranks from a 400-observation fit. The endpoint oracle integrates
  # the Epanechnikov survivor directly on physically repeated observations.
  n <- 400L
  d <- .np_with_seed(81573222L, {
    x <- rnorm(n)
    z <- .35*x + sqrt(1-.35^2)*rnorm(n)
    center <- .6*sin(1.4*x) + .22*x + .38*sin(1.3*z) + .29*tanh(x)*z
    data.frame(x=x, z=z, y=center + (.60+.09*plogis(z))*rnorm(n))
  })
  b <- npcdistbw(y ~ x + z, data=d, bwtype="adaptive_nn", regtype="lc",
                 cxkertype="uniform", cykertype="epanechnikov",
                 bws=c(53, 89, 178), bandwidth.compute=FALSE)
  grid <- data.frame(x=median(d$x), x2=median(d$z),
                     y=seq(min(d$y), max(d$y), length.out=13L))
  ans <- .np_with_seed(7186L, {
    # The public call allocates an independent set of draws to each profile.
    # Advance past the two conditioning profiles to reproduce the response plot.
    prob <- rep(1/n, n)
    for (i in 1:2) rmultinom(199L, n, prob)
    .np_conditional_ann_inference(b, d$x, d$y, grid, 199L, .05, TRUE,
                                  paired.sd=TRUE, asymmetric=TRUE,
                                  band="all", other.x=d$z)
  })
  expect_equal(unname(ans$critical), 3.19098750617321, tolerance=1e-8)
})

test_that("extended uniform conditioning ranks use the fitted size for paired data and n-1 for deletion", {
  i <- seq_len(72L)
  d <- data.frame(x=sin(i*.49)+i/300, z=cos(i*.31)+i/390, y=sin(i*.41)+i/200)
  g <- data.frame(x=rep(median(d$x),3L), x2=median(d$z), y=as.numeric(quantile(d$y,c(.1,.4,.8))))
  for (bw in c("adaptive_nn","generalized_nn")) {
    b <- npcdensbw(y~x+z, data=d, regtype="lc", bwtype=bw, cxkertype="uniform",
                   cykertype="uniform", bandwidth.compute=FALSE, bws=c(19,26,105))
    out <- .np_with_seed(171L, .np_conditional_ann_inference(b,d$x,d$y,g,49L,.05,FALSE,
                         gaussian=TRUE, band="pointwise", other.x=d$z))
    ex <- data.frame(x=g$x,z=g$x2)
    native <- fitted(npcdens(bws=b,txdat=d[c("x","z")],tydat=d["y"],exdat=ex,eydat=g["y"]))
    expect_equal(out$original, as.numeric(native), tolerance=1e-10)
    # The independent saved repeated-row deletion calculation supplies these SDs.
    wanted <- if (bw=="adaptive_nn") c(0.65665041920446743,0.56026501511943894,0.44488871176915468) else c(0.34291736499583458,0.28938495151774002,0.64353788435968617)
    expect_equal(unname(out$se), wanted, tolerance=1e-8)
  }
})

test_that("two Gaussian predictors preserve the physical scale of a bounded beta response", {
  i <- seq_len(95L)
  d <- data.frame(x = sin(.27*i) + .003*i, z = cos(.21*i) - .001*i)
  u <- plogis(.25*d$x + .5*d$z + cos(.63*i))
  for (cdf in c(FALSE, TRUE)) for (type in c("adaptive_nn", "generalized_nn")) {
    make <- if (cdf) npcdistbw else npcdensbw
    draw <- function(lo, span) {
      y <- lo + span*u
      g <- data.frame(x = .1, x2 = -.1, y = lo + span*c(0, .45, 1))
      bw <- make(xdat=d, ydat=data.frame(y=y), bwtype=type, regtype="lc",
                 cykertype="beta", cykerbound="fixed", cykerlb=lo, cykerub=lo+span,
                 bws=c(20,24,28), bandwidth.compute=FALSE)
      admissible <- function(model) .np_conditional_ann_admit(model, "bootstrap", "inid",
          "default", FALSE, FALSE, FALSE, cdf=cdf)
      expect_true(admissible(bw))
      wrong <- bw
      wrong$cykerbound <- "range"
      expect_error(admissible(wrong), "two-predictor")
      wrong <- bw
      wrong$cykerub <- Inf
      expect_error(admissible(wrong), "two-predictor")
      .np_with_seed(159L, .np_conditional_ann_inference(bw, d$x, y, g, 99L, .05, cdf, other.x=d$z))
    }
    unit <- draw(0,1)
    physical <- draw(2,3)
    factor <- if (cdf) 1 else 3
    for (field in c("original", "center", "se"))
      expect_equal(unit[[field]], factor*physical[[field]], tolerance=1e-9)
    for (scope in names(unit$bands))
      expect_equal(unit$bands[[scope]], factor*physical$bands[[scope]], tolerance=1e-9)
    if (cdf) {
      expect_equal(physical$center[c(1L,3L)], c(0,1), tolerance=0)
      expect_equal(physical$se[c(1L,3L)], c(0,0), tolerance=0)
    }
  }
})

test_that("known beta predictor supports follow their own axes and fitted counts", {
  i <- seq_len(95L)
  x <- plogis(sin(.39*i)+.003*i)
  z <- plogis(cos(.27*i)-.002*i)
  y <- sin(.21*i)+cos(.17*i)
  for (cdf in c(FALSE, TRUE)) for (type in c("adaptive_nn","generalized_nn")) {
    make <- if (cdf) npcdistbw else npcdensbw
    draw <- function(lo, width, swap=FALSE) {
      x1 <- lo[1]+width[1]*x
      x2 <- lo[2]+width[2]*z
      g <- data.frame(x=lo[1]+width[1]*c(.45,.55,.45),
                      x2=lo[2]+width[2]*c(.55,.45,.55),y=c(.2,.3,.2))
      h <- c(20,24,28)
      if (swap) {
        v <- x1; x1 <- x2; x2 <- v
        g <- setNames(g[c("x2","x","y")],c("x","x2","y"))
        lo <- rev(lo); width <- rev(width); h <- h[c(1,3,2)]
      }
      training <- data.frame(x=x1,z=x2)
      b <- make(xdat=training,ydat=data.frame(y=y),bwtype=type,regtype="lc",
                cxkertype="beta",cxkerbound="fixed",cxkerlb=lo,cxkerub=lo+width,
                bws=h,bandwidth.compute=FALSE)
      admit <- function(bw) .np_conditional_ann_admit(bw,"bootstrap","inid","default",
                    FALSE,FALSE,FALSE,cdf=cdf)
      expect_true(admit(b))
      wrong <- b; wrong$cxkerbound <- "range"
      expect_error(admit(wrong),"two-predictor")
      wrong <- b; wrong$cxkerub[2] <- Inf
      expect_error(admit(wrong),"two-predictor")
      z <- .np_with_seed(238L,.np_conditional_ann_inference(b,x1,y,g,99L,.05,cdf,other.x=x2))
      native <- if (cdf) npcdist else npcdens
      original <- fitted(native(bws=b,txdat=training,tydat=data.frame(y=y),
                       exdat=setNames(g[1:2],names(training)),eydat=g["y"]))
      expect_equal(as.numeric(original),z$original,tolerance=5e-8)
      z
    }
    unit <- draw(c(0,0),c(1,1))
    physical <- draw(c(-2,10),c(5,4))
    swapped <- draw(c(-2,10),c(5,4),TRUE)
    for (ref in list(physical,swapped)) {
      for (field in c("original","center","se"))
        expect_equal(unit[[field]],ref[[field]],tolerance=1e-9)
      for (scope in names(unit$bands))
        expect_equal(unit$bands[[scope]],ref$bands[[scope]],tolerance=1e-9)
    }
  }
})


test_that("two bounded beta predictors and a beta response keep independent support scales", {
  i <- seq_len(90L)
  x <- data.frame(x = -2 + 5 * plogis(sin(.31*i) + .003*i),
                  z = 10 + 4 * plogis(cos(.27*i) - .004*i))
  uy <- plogis(sin(.23*i) + cos(.43*i))
  for (cdf in c(FALSE, TRUE)) for (type in c("adaptive_nn", "generalized_nn")) {
    make <- if (cdf) npcdistbw else npcdensbw
    evaluate <- function(lo, span) {
      y <- lo + span * uy
      b <- make(xdat=x, ydat=data.frame(y=y), regtype="lc", bwtype=type,
                cxkertype="beta", cxkerbound="fixed", cxkerlb=c(-2,10), cxkerub=c(3,14),
                cykertype="beta", cykerbound="fixed", cykerlb=lo, cykerub=lo+span,
                bws=c(24,26,27), bandwidth.compute=FALSE)
      admit <- function(bw) .np_conditional_ann_admit(bw,"asymptotic",NULL,"default",
                                  FALSE,FALSE,FALSE,gaussian=TRUE,cdf=cdf)
      expect_true(admit(b))
      candidate <- b
      candidate$cxkerub[2L] <- Inf
      expect_error(admit(candidate),"two-predictor")
      candidate <- b
      candidate$cykerbound <- "range"
      expect_error(admit(candidate),"two-predictor")
      grid <- data.frame(x=.5,x2=12,y=lo+span*c(0,.35,.7,1))
      a <- .np_with_seed(711L,.np_conditional_ann_inference(b,x$x,y,grid,99L,.05,cdf,gaussian=TRUE,other.x=x$z))
      native <- if (cdf) npcdist else npcdens
      fitted.values <- fitted(native(bws=b,txdat=x,tydat=data.frame(y=y),exdat=data.frame(x=grid$x,z=grid$x2),eydat=grid["y"]))
      expect_equal(as.numeric(fitted.values),a$original,tolerance=5e-8)
      a
    }
    unit <- evaluate(0,1)
    physical <- evaluate(2,3)
    scale <- if(cdf) 1 else 3
    for (key in c("original","center","se"))
      expect_equal(unit[[key]],scale*physical[[key]],tolerance=1e-9)
    for (key in names(unit$bands))
      expect_equal(unit$bands[[key]],scale*physical$bands[[key]],tolerance=1e-9)
  }
})

test_that("generalized-neighbour conditional bands respect each fitted radial predictor domain", {
  i <- seq_len(100L)
  x <- data.frame(x = -2 + 5 * plogis(sin(.27*i) + .002*i),
                  z = 10 + 4 * plogis(cos(.19*i) + .004*i))
  y <- data.frame(y = cos(.16*i) + .003*i)
  grid <- data.frame(x = as.numeric(quantile(x$x,c(.3,.5,.7))),
                     x2 = as.numeric(quantile(x$z,c(.5,.7,.3))), y = c(-.2,0,.3))
  for (cdf in c(FALSE,TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    b <- make(xdat=x, ydat=y, bwtype="generalized_nn", regtype="lc",
              cxkerbound="fixed", cxkerlb=c(-2,-Inf), cxkerub=c(Inf,14),
              bws=c(22,28,31), bandwidth.compute=FALSE)
    unbounded <- make(xdat=x, ydat=y, bwtype="generalized_nn", regtype="lc",
                      bws=c(22,28,31), bandwidth.compute=FALSE)
    admit <- function(object) .np_conditional_ann_admit(object,"asymptotic",NULL,"default",
                                    FALSE,FALSE,FALSE,gaussian=TRUE,cdf=cdf)
    expect_true(admit(b))
    for (type in c("generalized_nn", "adaptive_nn")) {
      mixed <- b
      mixed$type <- type
      for (lower in c(-Inf, 10)) {
        mixed$cxkerlb <- c(-2, lower)
        mixed$cxkerub <- c(3, Inf)
        expect_true(admit(mixed))
        expect_true(.np_conditional_ann_admit(mixed, "bootstrap", "inid", "default",
                                              FALSE, FALSE, FALSE, cdf = cdf))
        expect_false(.np_conditional_ordered_bounded_gaussian(mixed, cdf))
        reversed <- mixed
        reversed$cxkerlb <- -rev(mixed$cxkerub)
        reversed$cxkerub <- -rev(mixed$cxkerlb)
        expect_true(admit(reversed))
        compact <- mixed
        compact$cxkertype <- "epanechnikov"
        expect_error(admit(compact), "two-predictor")
      }
    }
    bad <- b
    bad$cxkerub[2L] <- Inf
    expect_error(admit(bad), "two-predictor")
    bad <- b
    bad$cxkerub[2L] <- NA_real_
    expect_error(admit(bad))
    bad <- b
    bad$cxkerub <- 3
    expect_error(admit(bad))
    draw <- function(object, dat=x)
      .np_with_seed(571L, .np_conditional_ann_inference(object,dat$x,y$y,grid,99L,.05,cdf,
                                                        gaussian=TRUE,other.x=dat$z))
    ref <- draw(unbounded)
    a <- draw(b)
    for (field in c("original","center","se","bands")) expect_identical(a[[field]],ref[[field]])
    bad.data <- x
    bad.data$z[1L] <- 15
    expect_error(draw(b,bad.data),"fitted support")
  }
})

test_that("adaptive conditional levels use donor masses on each bounded predictor", {
  i <- seq_len(108L)
  x <- data.frame(x=-2 + 5*plogis(sin(.19*i)+.003*i), z=10 + 4*plogis(cos(.23*i)-.002*i))
  y <- data.frame(y=cos(.17*i)+sin(.42*i))
  g <- data.frame(x=as.numeric(quantile(x$x,c(.25,.45,.7))),
                  x2=as.numeric(quantile(x$z,c(.75,.55,.3))),y=c(-.1,.1,.3))
  for (cdf in c(FALSE,TRUE)) {
    make <- if(cdf) npcdistbw else npcdensbw
    native <- if(cdf) npcdist else npcdens
    run <- function(swap) {
      X <- if(swap)setNames(x[2:1],names(x)) else x
      grid <- if(swap)setNames(g[c(2,1,3)],names(g)) else g
      lb <- if(swap)c(-Inf,-2) else c(-2,-Inf)
      ub <- if(swap)c(14,Inf) else c(Inf,14)
      ranks <- if(swap)c(26,37,28) else c(26,28,37)
      fit <- function(upper,lower) make(xdat=X,ydat=y,regtype="lc",bwtype="adaptive_nn",cxkerbound="fixed",
                            cxkerlb=lower,cxkerub=upper,bws=ranks,bandwidth.compute=FALSE)
      b <- fit(ub,lb)
      expect_true(.np_conditional_ann_admit(b,"bootstrap","inid","default",FALSE,FALSE,FALSE,cdf=cdf))
      pred <- function(obj) as.numeric(fitted(native(bws=obj,txdat=X,tydat=y,
                                exdat=setNames(grid[1:2],names(X)),eydat=grid["y"])))
      val <- .np_with_seed(817L,.np_conditional_ann_inference(b,X$x,y$y,grid,99L,.05,cdf,other.x=X$z))
      expect_equal(val$original,pred(b),tolerance=5e-8)
      ub[2L]<-Inf;lb[2L]<- -Inf
      expect_gt(max(abs(val$original-pred(fit(ub,lb)))),1e-8)
      val
    }
    v<-run(FALSE);s<-run(TRUE)
    for (field in c("original","center","se","bands"))expect_equal(s[[field]],v[[field]],tolerance=5e-9)
  }
  stub <- list(x2=numeric(108),gx=seq_len(3))
  old <- .np_conditional_second_predictor_bytes(stub)
  stub$second.mass.bytes <- 8*108*(3+8)
  expect_identical(.np_conditional_second_predictor_bytes(stub),old+stub$second.mass.bytes)
})

test_that("nearest-jackknife validates the requested conditional family", {
  i <- seq_len(120L)
  x <- data.frame(x=sin(.19*i)+.001*i,z=cos(.11*i)+.002*i)
  y <- data.frame(y=cos(.17*i)+cos(i))
  control <- np_conditional_bias_control("nearest-jackknife")
  for (bw in c("generalized_nn", "adaptive_nn")) {
    args <- list(xdat=x,ydat=y,bws=c(47,95,98),bandwidth.compute=FALSE,regtype="lc",
                 bwtype=bw,cxkertype="uniform",cxkerbound="fixed",cxkerlb=c(-2,-2),cxkerub=c(2,2))
    fit <- do.call(npcdistbw,args)
    validate <- function(b,cdf) .np_conditional_control(
      control,b,cdf,"asymptotic","bias-corrected","default",NULL,FALSE,FALSE,FALSE)
    expect_error(validate(fit,TRUE),"two-predictor conditional neighbour inference")
    expect_true(validate(do.call(npcdensbw,args),FALSE))
    args$cxkertype <- "gaussian"
    expect_true(validate(do.call(npcdistbw,args),TRUE))
  }
})

test_that("two-predictor bounded response pairs use each coordinate and fitted rank", {
  i <- seq_len(105L)
  x <- data.frame(x=sin(.19*i)+.001*i,z=cos(.11*i)+.002*i)
  y <- data.frame(y=2+3*plogis(cos(.17*i)+cos(i)))
  g <- data.frame(x=as.numeric(quantile(x$x,c(.25,.25,.66,.66))),
                  x2=as.numeric(quantile(x$z,c(.62,.32,.62,.32))),
                  y=c(2,3.1,4.2,5))
  for (bw in c("generalized_nn", "adaptive_nn")) {
    make <- function(f,k,h=c(41,135,160)) f(xdat=x,ydat=y,bws=h,regtype="lc",
      bandwidth.compute=FALSE,bwtype=bw,cxkertype="gaussian",cykertype=k,
      cykerbound="fixed",cykerlb=2,cykerub=5)
    admit <- function(b,cdf,cal="default") .np_conditional_ann_admit(
      b,"bootstrap","inid",cal,FALSE,FALSE,FALSE,cdf=cdf)
    b <- make(npcdistbw,"gaussian",c(110,135,160))
    expect_true(admit(b,TRUE))
    expect_true(admit(b,TRUE,"symmetric-sd"))
    expect_true(.np_conditional_ann_admit(b,"asymptotic",NULL,"default",
      FALSE,FALSE,FALSE,gaussian=TRUE,cdf=TRUE))
    z <- .np_with_seed(817L,.np_conditional_ann_inference(b,x$x,y$y,g,99L,.05,TRUE,other.x=x$z))
    fit <- npcdist(bws=b,txdat=x,tydat=y,exdat=setNames(g[1:2],names(x)),eydat=g["y"])
    expect_equal(z$original,as.numeric(fitted(fit)),tolerance=5e-8)
    expect_identical(z$center[c(1,4)],c(0,1))
    expect_identical(z$se[c(1,4)],c(0,0))
    expect_true(z$estimated.numerical.bytes < 256*1024^2)
    for(k in c("gaussian","epanechnikov","uniform")) {
      dens <- make(npcdensbw,k)
      expect_true(.np_conditional_ann_admit(dens,"asymptotic",NULL,"default",
        FALSE,FALSE,FALSE,gaussian=TRUE,cdf=FALSE))
      if (bw=="generalized_nn" || k=="uniform") expect_true(admit(dens,FALSE))
      else expect_error(admit(dens,FALSE),"two-predictor")
    }
  }
})

test_that("two bounded Gaussian predictor axes use a common supported geometry", {
  eligible <- .np_conditional_nn_bounded_radial_y2
  spec <- list(type="adaptive_nn", cxkertype="gaussian", cykertype="gaussian",
               cxkerbound="fixed", cykerbound="fixed", cxkerlb=c(-2, 10), cxkerub=c(3, 14),
               cykerlb=2, cykerub=5)
  for (type in c("adaptive_nn", "generalized_nn")) {
    spec$type <- type
    for (k in c("gaussian", "epanechnikov", "uniform")) {
      spec$cykertype <- k
      for (setting in c("fixed", "range")) {
        spec$cxkerbound <- setting
        expect_identical(eligible(spec, FALSE, FALSE),
          type=="generalized_nn" || !(FALSE))
        expect_true(eligible(spec, TRUE, TRUE))
      }
    }
  }
  spec$cxkerbound <- "fixed"
  spec$cykerub <- Inf
  spec$cxkerlb <- c(-2, -Inf)
  spec$cxkerub <- c(Inf, 14)
  expect_true(eligible(spec, TRUE, TRUE))
  spec$cxkerbound <- "range"
  expect_false(eligible(spec, TRUE, TRUE))
  spec$cxkerbound <- "fixed"
  spec$cxkerlb[2] <- 10
  expect_false(eligible(spec, TRUE, TRUE))
  spec$cxkerub[1] <- 3
  spec$cykerbound <- "range"
  expect_false(eligible(spec, TRUE, TRUE))
  spec$cykerub <- 5
  spec$cxkerlb[1] <- NA_real_
  expect_false(eligible(spec, TRUE, TRUE))
  spec$cxkerlb <- -2
  expect_false(eligible(spec, TRUE, TRUE))
})

test_that("the fitted beta response uses a Gaussian delete-one reference on two unbounded predictors", {
  spec <- list(cykertype="beta", cykerbound="range", cykerlb=2, cykerub=5,
               cxkertype="gaussian", cxkerlb=c(-Inf,-Inf), cxkerub=c(Inf,Inf))
  eligible <- .np_conditional_fitted_beta_gaussian_y2
  expect_true(eligible(spec, TRUE))
  expect_false(eligible(spec, FALSE))
  for (value in c("epanechnikov", "uniform", "beta"))
    expect_false(eligible(modifyList(spec, list(cxkertype=value)), TRUE))
  expect_false(eligible(modifyList(spec, list(cxkerlb=c(-Inf,0))), TRUE))
  expect_false(eligible(modifyList(spec, list(cykerbound="fixed")), TRUE))
  expect_false(eligible(modifyList(spec, list(cykerub=Inf)), TRUE))
  expect_false(eligible(modifyList(spec, list(cykerub=2)), TRUE))
})

test_that("Gaussian deletion guards separate the observed range from extrapolation", {
  i <- seq_len(100L)
  d <- data.frame(x=sin(.2*i)+.001*i, z=cos(.13*i)+.002*i, y=cos(.3*i)+sin(i))
  b <- npcdistbw(y~x+z, data=d, regtype="lc", bwtype="generalized_nn",
                 bws=c(22,25,29), bandwidth.compute=FALSE)
  g <- data.frame(x=min(d$x), x2=median(d$z), y=median(d$y))
  compute <- function(grid, scope)
    .np_with_seed(163L, .np_conditional_ann_inference(b,d$x,d$y,grid,49L,.05,TRUE,
                   gaussian=TRUE,band=scope,other.x=d$z))
  expect_error(compute(g,"bonferroni"), "require central predictor profiles")
  expect_error(compute(g,"all"), "require central predictor profiles")
  expect_equal(compute(g,"pointwise")$B, 0L)
  expect_error(compute(transform(g,x2=max(d$z)+1),"pointwise"), "both observed predictor ranges")
})

test_that("joint percentile rectangles count complete draws and inclusive ties", {
  for (B in c(9L, 20L, 49L, 199L)) {
    i <- seq_len(B)
    draws <- rbind(sin(i), cos(.35*i), (i %% 4L)/4, rep(1,B), sin(i))
    for (alpha in c(.05, .2)) {
      keep <- 1L+ceiling(B*alpha/2)
      low <- t(apply(draws,1L,function(x) head(order(x),keep)))
      high <- t(apply(draws,1L,function(x) head(order(-x),keep)))
      rows <- seq_len(nrow(draws))
      vals <- function(ids) t(vapply(rows,function(j) draws[j,ids[j,]],numeric(keep)))
      answer <- .np_conditional_pairs_rectangle(vals(low), vals(high), low, high, B, alpha, ceiling(B*alpha/2))
      ordered <- t(apply(draws,1L,sort))
      for (k in seq(ceiling(B*alpha/2),1L)) {
        covered <- colSums(draws<ordered[,k] | draws>ordered[,B+1L-k])==0L
        if (sum(covered)>=min(B,ceiling((B+1L)*(1-alpha)))) break
      }
      expect_equal(answer$order,k)
      expect_equal(answer$contained,sum(covered))
      expect_equal(answer$lower,ordered[,k])
      expect_equal(answer$upper,ordered[,B+1L-k])
    }
  }
})

test_that("ordered conditional profiles retain both fitted conditioning coordinates", {
  t <- seq_len(105L)
  d <- data.frame(x = (t + sin(t)/3)/105, z = ((19L*t) %% 107L)/107)
  d$y <- sin(3*d$x) + d$z + cos(t)
  grid <- data.frame(x = rep(.49, 4L), x2 = c(.35,.65,.35,.65), y = c(.2,.2,.5,.5))
  sel <- list(length = 4L, law = "fixed")
  for (bw in c("generalized_nn","adaptive_nn")) {
    b <- npcdistbw(y ~ x + z, data=d, bwtype=bw, regtype="lc",
                   bws=c(24,20,29), bandwidth.compute=FALSE)
    expect_true(.np_conditional_control(np_conditional_bias_control("block-reference"),
      b, TRUE, "bootstrap", "bias-corrected", "default", "fixed", FALSE, FALSE, FALSE))
    result <- .np_with_seed(9271L, .np_conditional_ann_inference(b,d$x,d$y,grid,
      19L,.05,TRUE,band="simultaneous",other.x=d$z,block.selection=sel))
    expect_identical(result$law, "fixed")
    expect_true(abs(result$original[1L]-result$original[2L]) > 1e-4)
    expect_true(all(is.finite(result$bands$simultaneous)))
    expect_lt(result$estimated.numerical.bytes, 256*1024^2)
  }
  b <- npcdensbw(y ~ x + z, data=d, bwtype="adaptive_nn", regtype="lc",
                 bws=c(24,20,29), bandwidth.compute=FALSE)
  expect_error(.np_conditional_control(np_conditional_bias_control("block-reference"),
    b, FALSE, "bootstrap", "bias-corrected", "default", "geom", FALSE, FALSE, FALSE),
    "block-reference requires")
  expect_true(.np_conditional_control(np_conditional_bias_control("block-reference"),
    b, FALSE, "bootstrap", "bias-corrected", "default", "fixed", FALSE, FALSE, FALSE))
  expect_error(.np_with_seed(9271L, .np_conditional_ann_inference(b,d$x,d$y,grid,
    19L,.05,FALSE,other.x=d$z,block.selection=list(length=5L,law="fixed"))),
    "all three fitted ranks")
  admitted <- .np_with_seed(9271L, .np_conditional_ann_inference(b,d$x,d$y,grid,
    19L,.05,FALSE,other.x=d$z,block.selection=list(length=6L,law="fixed")))
  expect_true(all(is.finite(admitted$bands$simultaneous)))
})

test_that("fixed ordered conditional profiles use both conditioning coordinates", {
  t <- seq_len(105L)
  d <- data.frame(x=(t+sin(t)/3)/105, z=((19L*t) %% 107L)/107)
  d$y <- sin(3*d$x)+d$z+cos(t)
  grid <- data.frame(x=rep(.49,4L),x2=c(.35,.65,.35,.65),y=c(.2,.2,.5,.5))
  for(cdf in c(TRUE,FALSE)){
    make <- if(cdf)npcdistbw else npcdensbw
    b <- make(y~x+z,data=d,bwtype="fixed",bws=c(.31,.12,.16),bandwidth.compute=FALSE)
    expect_true(.np_conditional_control(np_conditional_bias_control("block-reference"),
      b,cdf,"bootstrap","bias-corrected","default","geom",FALSE,FALSE,FALSE))
    call <- function(g) .np_with_seed(9271L,.np_conditional_time_reference(b,d$x,d$y,g,
      19L,.05,"all",list(length=4L,law="geom"),cdf,other.x=d$z))
    fit <- call(grid)
    expect_equal(unname(fit$physical.bandwidth),c(.12,.16,.31))
    expect_true(abs(fit$original[1L]-fit$original[2L])>1e-4)
    expect_true(all(is.finite(fit$bands$simultaneous)))
    outside <- grid
    outside$x2[1L] <- min(d$z)
    expect_error(call(outside),"central predictor profiles")
  }
})

test_that("ordered fixed conditional profiles preserve compact kernel identity", {
  i <- seq_len(125L)
  d <- data.frame(x=i/126,z=((23L*i) %% 127L)/128)
  d$y <- sin(4*d$x) + d$z + .4*cos(i/3)
  grid <- data.frame(x=c(.33,.58,.42), x2=c(.65,.42,.45), y=c(.3,.4,-.1))
  for (cdf in c(TRUE,FALSE)) for (kx in c("gaussian","epanechnikov","uniform")) {
    ky <- switch(kx,gaussian="uniform", epanechnikov="gaussian", uniform="epanechnikov")
    make <- if(cdf) npcdistbw else npcdensbw
    fit <- if(cdf) npcdist else npcdens
    b <- make(y~x+z,data=d,bws=c(.28,.27,.21),bandwidth.compute=FALSE,cxkertype=kx,cykertype=ky)
    get <- function() .np_with_seed(156L,.np_conditional_time_reference(b,d$x,d$y,grid,31L,.05,"all",
        list(length=4L,law="fixed"),cdf,other.x=d$z))
    actual <- get()
    reference <- fit(bws=b,txdat=d[c("x","z")],tydat=d["y"],exdat=data.frame(x=grid$x,z=grid$x2),eydat=grid["y"])
    expect_equal(actual$original,as.numeric(fitted(reference)),tolerance=5e-9)
    expect_true(all(is.finite(actual$bands$simultaneous)))
    expect_true(.np_conditional_control(np_conditional_bias_control("block-reference"),b,cdf,
      "bootstrap","bias-corrected","default","geom",FALSE,FALSE,FALSE))
  }
})

test_that("ordered two-predictor Epanechnikov neighbour eligibility follows the fitted family", {
  i <- seq_len(100L)
  d <- data.frame(x = i / 101, z = ((13L * i) %% 103L) / 104)
  d$y <- sin(d$x) + d$z + cos(i)
  ctrl <- np_conditional_bias_control("block-reference")
  eligible <- function(bws, cdf, law) {
    .np_conditional_control(ctrl, bws, cdf, "bootstrap", "bias-corrected", "default",
                            law, FALSE, FALSE, FALSE)
  }
  options <- list(formula = y ~ x + z, data = d, bws = c(21, 27, 25),
                  bandwidth.compute = FALSE, regtype = "lc", bwtype = "generalized_nn",
                  cxkertype = "epanechnikov", cykertype = "gaussian")
  density <- do.call(npcdensbw, options)
  distribution <- do.call(npcdistbw, options)
  for (law in c("fixed", "geom")) {
    expect_true(eligible(density, FALSE, law))
    if (law == "fixed") {
      expect_error(eligible(distribution, TRUE, law), "block-reference requires")
    } else {
      expect_true(eligible(distribution, TRUE, law))
    }
  }
  grid <- data.frame(x = quantile(d$x, .15), x2 = median(d$z), y = median(d$y))
  expect_error(.np_conditional_ann_inference(distribution, d$x, d$y, grid, 19L, .05, TRUE,
    other.x = d$z, block.selection = list(length = 4L, law = "geom")), "central 60 percent")
  options$bwtype <- "adaptive_nn"
  adaptive.cdf <- do.call(npcdistbw, options)
  for (law in c("fixed", "geom")) {
    expect_true(eligible(adaptive.cdf, TRUE, law))
  }
  adaptive.density <- do.call(npcdensbw, options)
  expect_true(eligible(adaptive.density, FALSE, "fixed"))
  expect_error(eligible(adaptive.density, FALSE, "geom"), "block-reference requires")
  expect_error(.np_conditional_ann_inference(adaptive.density, d$x, d$y, grid, 19L, .05, FALSE,
    other.x = d$z, block.selection = list(length = 8L, law = "fixed")), "central 60 percent")
  grid$x <- min(d$x)
  expect_error(.np_conditional_ann_inference(adaptive.cdf, d$x, d$y, grid, 19L, .05, TRUE,
    other.x = d$z, block.selection = list(length = 4L, law = "fixed")), "sample deciles")
})
