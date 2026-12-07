test_that("proper pairs bands preserve CDF order and coverage-scope nesting", {
  x <- seq(-2,2,length.out=80L)
  y <- sin(x)+.45*cos(19*x)
  b <- npcdistbw(y~x,bws=c(.32,.4),bandwidth.compute=FALSE)
  ar <- list(x=b,center="bias-corrected",bias.control=np_conditional_bias_control("pairs-score"),
             errors="bootstrap",bootstrap="inid",interval="reference-pairs",band="all",
             output="data",neval=8L,B=99L,random.seed=802L)
  original <- suppressWarnings(do.call(plot,ar))
  ar$proper <- TRUE
  z <- suppressWarnings(do.call(plot,ar))
  expect_match(z$inference[[1L]]$endpoint_construction, "sharp-score hull", fixed=TRUE)
  limits <- lapply(c("pointwise","simultaneous","bonferroni"),function(s)
    as.data.frame(z,panel=1,target=1,band=s))
  expect_true(z$inference[[1L]]$projection$applied)
  expect_equal(limits[[1L]]$estimate,as.data.frame(original,panel=1,target=1,band="pointwise")$estimate)
  for(i in 2:3){
    rows <- limits[[i]]; previous <- limits[[i-1L]]
    expect_true(all(rows$lower<=previous$lower & rows$upper>=previous$upper))
    expect_true(all(rows$lower>=0 & rows$lower<=rows$bias_corrected &
                    rows$upper>=rows$bias_corrected & rows$upper<=1))
    for(j in split(seq_len(nrow(rows)),rows$eval_1)){
      j <- j[order(rows$eval_2[j])]
      expect_true(all(diff(rows$lower[j])>=0 & diff(rows$upper[j])>=0))
    }
  }
  ar$proper.control <- list(mode="slice")
  expect_error(suppressWarnings(do.call(plot,ar)),"evaluation grid")
  for (where in c("fitted","both")) {
    ar$proper.control <- list(apply=where)
    expect_error(suppressWarnings(do.call(plot,ar)),"evaluation grid")
  }
})

test_that("proper CDF pairs use the fitted compact response kernel", {
  x <- seq(-1, 1, length.out=80)
  y <- sin(x) + .3*cos(16*x)
  args <- list(center="bias-corrected", bias.control=np_conditional_bias_control("pairs-score"),
               errors="bootstrap", bootstrap="inid", interval="reference-pairs", band="all",
               proper=TRUE, output="data", neval=7L, B=99L, random.seed=187L)
  for (kernel in c("epanechnikov", "uniform")) {
    b <- npcdistbw(y~x, cykertype=kernel, bws=c(.35,.5), bandwidth.compute=FALSE)
    corrected <- suppressWarnings(do.call(plot,c(list(x=b),args)))
    expect_true(corrected$inference[[1]]$projection$applied)
    joint <- as.data.frame(corrected, panel=1L, target=1L, band="simultaneous")
    point <- as.data.frame(corrected, panel=1L, target=1L, band="pointwise")
    expect_true(all(joint$lower <= point$lower & joint$upper >= point$upper))
    bounded <- npcdistbw(y~x, cykertype=kernel, cykerbound="range",
                         bws=c(.35,.5), bandwidth.compute=FALSE)
    expect_error(suppressWarnings(do.call(plot,c(list(x=bounded),args))), "proper projection")
  }
})

test_that("proper CDF pairs respect the fitted conditioning limits", {
  d <- data.frame(x=seq(.05,.95,length.out=85))
  d$y <- sin(7*d$x) + .3*cos(23*d$x)
  b <- npcdistbw(y~x,data=d,cxkerbound="fixed",cxkerlb=0,cxkerub=1,
                 bws=c(.3,.2),bandwidth.compute=FALSE)
  args <- list(x=b,center="bias-corrected",errors="bootstrap",bootstrap="inid",
               interval="reference-pairs",band="all",proper=TRUE,output="data",neval=7L,
               B=99L,random.seed=211L,bias.control=np_conditional_bias_control("pairs-score"))
  accepted <- suppressWarnings(do.call(plot,args))
  expect_true(accepted$inference[[1]]$projection$applied)
  half <- npcdistbw(y~x,data=d,cxkerbound="fixed",cxkerlb=0,cxkerub=Inf,
                    bws=c(.3,.2),bandwidth.compute=FALSE)
  args$x <- half
  expect_error(suppressWarnings(do.call(plot,args)), "half-line predictor")
  args$proper <- FALSE
  unprojected <- suppressWarnings(do.call(plot,args))
  expect_false(isTRUE(unprojected$inference[[1]]$projection$applied))
})

test_that("projected beta-response pairs bands honor known continuous CDF limits", {
  x <- seq(-1,1,length.out=80)
  y <- plogis(sin(5*x) + .4*cos(23*x))
  b <- npcdistbw(y~x,cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1,
                 bws=c(.08,.38),bandwidth.compute=FALSE)
  grid <- expand.grid(x=c(-.5,.3), y=c(0,min(y),.5,max(y),1))
  control <- .np_condist_normalize_proper_control(list())
  ans <- .np_with_seed(701L,suppressWarnings(.np_conditional_plot_interval(
    b,data.frame(x),data.frame(y),grid[1],grid[2],TRUE,"bootstrap","default",
    99L,.05,"all",construction="pairs-score",proper.control=control)))$inference
  at <- grid$y %in% c(0,1)
  expect_equal(ans$center[at],grid$y[at],tolerance=0)
  expect_true(all(ans$se[at]==0))
  for (band in ans$bands) {
    expect_true(all(band[at,1L]==grid$y[at] & band[at,2L]==grid$y[at]))
    expect_true(all(band[!at,2L]>band[!at,1L]))
  }
})

test_that("projected double-beta CDF obeys its known response faces", {
  x <- seq(.01,.99,length.out=80)
  y <- plogis(sin(5*x)+.5*cos(21*x))
  b <- npcdistbw(y~x,cxkertype="beta",cxkerbound="fixed",cxkerlb=0,cxkerub=1,
                 cykertype="beta",cykerbound="fixed",cykerlb=0,cykerub=1,
                 bws=c(.1,.14),bandwidth.compute=FALSE)
  grid <- expand.grid(x=c(0,.45,1),y=c(0,min(y),.5,max(y),1))
  ans <- .np_with_seed(403L,suppressWarnings(.np_conditional_plot_interval(
    b,data.frame(x),data.frame(y),grid[1],grid[2],TRUE,"bootstrap","default",
    99L,.05,"all",construction="pairs-score",
    proper.control=.np_condist_normalize_proper_control(list()))))$inference
  face <- grid$y %in% c(0,1)
  expect_equal(ans$center[face],grid$y[face],tolerance=0)
  expect_equal(ans$se[face],rep(0,sum(face)),tolerance=0)
  for (band in ans$bands) {
    expect_true(all(band[face,1L]==grid$y[face] & band[face,2L]==grid$y[face]))
    expect_true(all(band[!face,2L] > band[!face,1L]))
  }
})

test_that("resizing projected CDF tiles retains both beta provider allocations", {
  n <- 1675L
  ny <- 6L
  m <- ny^2
  B <- 7999L
  providers <- 8 * (12*n*ny + 12*n) + 8 * (8*(n + 65)*ny + 12*n)
  projection <- 8 * (8*ny*B + 20*m + 4*B)
  limit <- 256 * 1024^2
  a <- .np_conditional_pairs_shape_retile(n, m, B, providers, projection)
  size <- floor(a$tile.size / ny) * ny
  concurrent <- 8 * (2*n*B + 12*n*128 + 256*n + 16*m + 8*B + size*(24*n + 6*B))
  expect_equal(size, 30)
  expect_gte(a$estimated.bytes, concurrent + providers)
  expect_lte(a$estimated.bytes + projection, limit)
  ordinary <- .np_conditional_pairs_shape_retile(n, m, B, 0, projection)
  expect_identical(ordinary, .np_conditional_pairs_allocation(n, m, B, limit - projection))
  expect_error(.np_conditional_pairs_shape_retile(n, m, B, limit, projection), "workspace")
})

test_that("projected Gaussian CDF pairs with a known beta predictor protect local probabilities", {
  x <- rep(seq(.04,.96,length.out=15),each=6)
  y <- sin(5*x) + .4*cos(1:90)
  b <- npcdistbw(y~x,cxkertype="beta",cxkerbound="fixed",cxkerlb=0,cxkerub=1,
                 bws=c(.25,.17), bandwidth.compute=FALSE)
  grid <- expand.grid(x=c(0,.5,1),y=c(min(y),0,max(y)))
  control <- .np_condist_normalize_proper_control(list())
  ans <- .np_with_seed(83L,suppressWarnings(.np_conditional_plot_interval(
    b,data.frame(x),data.frame(y),grid[1],grid[2],TRUE,"bootstrap","default",
    99L,.05,"all",construction="pairs-score",proper.control=control)))$inference
  expect_match(ans$endpoint.construction,"local conditional probability")
  expect_true(ans$projection.applied)
  extremes <- grid$y %in% range(y)
  expect_true(all(ans$bands$pointwise[extremes,2L]>ans$bands$pointwise[extremes,1L]))
  expect_true(all(ans$bands$simultaneous[,1L]<=ans$bands$pointwise[,1L]))
  expect_true(all(ans$bands$simultaneous[,2L]>=ans$bands$pointwise[,2L]))
  expect_error(.np_conditional_bounded_reference(rep(1,30),1:30,1,15,1L,1L,.05,1L,
                                                  FALSE,include.ties=TRUE),"zero conditioning range")
})


test_that("proper neighbour CDF inference uses a common ordered surface", {
  x <- seq(-1.8,1.8,length.out=100L)
  y <- sin(2*x)+.4*cos(24*x)
  for (type in c("generalized_nn", "adaptive_nn")) {
    b <- npcdistbw(y~x, bwtype=type, cxkertype="epanechnikov",
                   bws=c(24L,28L), bandwidth.compute=FALSE)
    args <- list(x=b, errors="bootstrap", bootstrap="inid", interval="reference-pairs",
                 bias.control=np_conditional_bias_control("nearest-pairs"), center="bias-corrected",
                 band="all", B=99L, neval=7L, xtrim=.1, random.seed=810L, output="data")
    raw <- suppressWarnings(do.call(plot,args))
    args$proper <- TRUE
    z <- suppressWarnings(do.call(plot,args))
    expect_true(z$inference[[1L]]$projection$applied)
    expect_true(grepl(raw$inference[[1L]]$endpoint_construction,
                      z$inference[[1L]]$endpoint_construction, fixed=TRUE))
    bands <- lapply(c("pointwise","simultaneous","bonferroni"),function(scope)
      as.data.frame(z, panel=1L, target=1L, band=scope))
    joint <- bands[[2L]]
    prior <- as.data.frame(raw,panel=1L,target=1L,band="simultaneous")
    shape <- .np_conditional_cdf_shape_plan(data.frame(x=prior$eval_1),
      data.frame(y=prior$eval_2), list(mode="grid",apply="evaluation",tol=1e-8))
    expect_equal(joint$estimate, .np_condist_project_values_with_plan(prior$estimate,shape))
    expect_true(any(abs(joint$lower-prior$lower)>1e-6 | abs(joint$upper-prior$upper)>1e-6))
    expect_true(all(joint$lower>=0 & joint$upper<=1))
    for (i in split(seq_len(nrow(joint)),joint$eval_1)) {
      i <- i[order(joint$eval_2[i])]
      expect_true(all(diff(joint$bias_corrected[i])>=-1e-10 &
                      diff(joint$lower[i])>=-1e-10 & diff(joint$upper[i])>=-1e-10))
    }
    for (j in 2:3)
      expect_true(all(bands[[j]]$lower<=bands[[j-1L]]$lower+1e-12 &
                      bands[[j]]$upper>=bands[[j-1L]]$upper-1e-12))
    args$perspective <- FALSE
    expect_error(do.call(plot,args),"common ordered Y grid")
    args$perspective <- NULL
    args$interval <- "asymmetric-sd"
    expect_error(do.call(plot,args),"conditional nearest-pairs")
  }
})


test_that("proper nearest-neighbour CDF intervals preserve kernel and support choices", {
  kernels <- c("gaussian", "epanechnikov", "uniform")
  whole <- c(-Inf, Inf)
  for (bw in c("adaptive_nn", "generalized_nn")) {
    for (x in kernels) for (y in kernels) {
      b <- list(type=bw, cxkertype=x, cykertype=y, cxkerbound="none", cykerbound="none")
      expect_true(.np_conditional_nn_cdf_projection(b, whole, whole))
      expect_false(.np_conditional_nn_cdf_projection(b, c(0,Inf), whole))
      expect_false(.np_conditional_nn_cdf_projection(b, whole, c(0,1)))
    }
  }
})


test_that("a proper scalar beta predictor uses its declared support", {
  for (bw in c("adaptive_nn", "generalized_nn")) for (y in c("gaussian", "epanechnikov", "uniform")) {
    b <- list(type=bw, cxkertype="beta", cykertype=y, cxkerbound="fixed", cykerbound="none")
    expect_true(.np_conditional_nn_cdf_projection(b, c(0,1), c(-Inf,Inf)))
    b$cxkerbound <- "range"
    expect_false(.np_conditional_nn_cdf_projection(b, c(0,1), c(-Inf,Inf)))
  }
})


test_that("projected nearest-neighbour CDFs fix known beta response endpoints", {
  n <- 100L
  x <- seq_len(n)/(n+1)
  y <- 2+3*plogis(sin(seq_len(n)))
  for (bw in c("adaptive_nn", "generalized_nn")) {
    b <- npcdistbw(y~x, bwtype=bw, cykertype="beta", cykerbound="fixed",
                   cykerlb=2, cykerub=5, bws=c(30,28), bandwidth.compute=FALSE)
    for (yy in list(c(2,5), c(2,3.5,5))) {
      grid <- expand.grid(x=c(.4,.6), y=yy)
      plan <- .np_conditional_cdf_shape_plan(grid["x"], grid["y"],
                    list(mode="grid", apply="evaluation", tol=1e-8))
      z <- .np_with_seed(817L,.np_conditional_ann_inference(b,x,y,grid,29L,.05,TRUE,shape=plan))
      i <- which(grid$y %in% c(2,5))
      value <- as.double(grid$y[i]==5)
      expect_equal(z$center[i], value, tolerance=0)
      expect_true(all(z$se[i]==0))
      for (interval in z$bands) {
        expect_equal(unname(interval[i,1]),value,tolerance=0)
        expect_equal(unname(interval[i,2]),value,tolerance=0)
      }
      if (bw=="generalized_nn" && length(yy)==2L) expect_equal(z$B,0)
    }
    for (xk in c("gaussian","epanechnikov","uniform","beta")) {
      b <- list(type=bw,cxkertype=xk,cykertype="beta",
                cxkerbound=if(xk=="beta") "fixed" else "none",cykerbound="fixed")
      xb <- if(xk=="beta") c(0,1) else c(-Inf,Inf)
      expect_true(.np_conditional_nn_cdf_projection(b,xb,c(2,5)))
      b$cykerbound <- "range"
      expect_false(.np_conditional_nn_cdf_projection(b,xb,c(2,5)))
    }
  }
})


test_that("flat finite CDF draws retain pointwise uncertainty at a compact-kernel tail", {
  set.seed(714531L)
  n <- 600L
  x <- runif(n,-1.8,1.8)
  p <- plogis(1.3*x-.4)
  u <- runif(n)
  y <- rnorm(n,.65*sin(1.5*x)+.25*x+ifelse(u<p,.8,-.5),.37+.25*plogis(x))
  for (bw in c("adaptive_nn","generalized_nn")) {
    k <- if (bw=="adaptive_nn") c(31L,69L) else c(23L,79L)
    b <- npcdistbw(y~x,bwtype=bw,cxkertype="epanechnikov",cykertype="epanechnikov",
                  bws=k,bandwidth.compute=FALSE)
    v <- suppressWarnings(plot(b,xdat=data.frame(x),ydat=data.frame(y),
              center="bias-corrected",bias.control=np_conditional_bias_control("nearest-pairs"),
              errors="bootstrap",bootstrap="inid",interval="reference-pairs",band="all",
              neval=11L,xtrim=.1,ytrim=0,B=199L,random.seed=390L,output="data"))
    z <- as.data.frame(v,panel=1L,band="pointwise")
    at <- v$inference[[1L]]$calibration_details$constant_empirical_rows
    expect_gt(length(at),0)
    expect_identical(which(z$std_error==0),as.integer(at))
    expect_true(all(z$bias_corrected[at] %in% c(0,1)))
    expect_true(all(z$upper[at]>z$lower[at]))
  }
})


test_that("proper Gaussian conditioning distinguishes declared and fitted bounds", {
  for (bw in c("adaptive_nn","generalized_nn")) {
    b <- list(type=bw,cxkertype="gaussian",cykertype="gaussian",cxkerbound="fixed",cykerbound="none")
    for (xb in list(c(-Inf,0),c(0,Inf),c(0,1))) {
      expect_true(.np_conditional_nn_cdf_projection(b,xb,c(-Inf,Inf)))
      fitted.range <- b
      fitted.range$cxkerbound <- "range"
      expect_false(.np_conditional_nn_cdf_projection(fitted.range,xb,c(-Inf,Inf)))
      restricted <- b
      restricted$cykertype <- "uniform"
      expect_false(.np_conditional_nn_cdf_projection(restricted,xb,c(-Inf,Inf)))
      expect_false(.np_conditional_nn_cdf_projection(b,xb,c(-Inf,1)))
    }
  }
})

test_that("proper raw-SD CDF limits retain raw uncertainty and identify the constraint", {
  x <- seq(-1, 1, length.out = 90)
  y <- sin(3*x) + 0.4*cos(19*x)
  b <- npcdistbw(y ~ x, bwtype = "adaptive_nn", bws = c(17L, 20L),
                 bandwidth.compute = FALSE)
  args <- list(x = b, xdat = data.frame(x), ydat = data.frame(y),
               center = "bias-corrected", errors = "bootstrap", bootstrap = "inid",
               interval = "symmetric-sd", band = "all", B = 99L, neval = 6L,
               output = "data", random.seed = 370L,
               bias.control = np_conditional_bias_control("nearest-pairs"))
  raw <- suppressWarnings(do.call(plot, args))
  args$proper <- TRUE
  expect_error(suppressWarnings(do.call(plot, args)), "nearest-pairs")
  args$bias.control <- np_conditional_bias_control("nearest-pairs", cdf.constraint = "raw-sd")
  shaped <- suppressWarnings(do.call(plot, args))
  expect_match(shaped$inference[[1L]]$projection$status, "raw pairs SD", fixed = TRUE)
  lo <- NULL
  for (scope in c("pointwise", "simultaneous", "bonferroni")) {
    ref <- as.data.frame(raw, panel = 1L, target = 1L, band = scope)
    out <- as.data.frame(shaped, panel = 1L, target = 1L, band = scope)
    expect_identical(out$std_error, ref$std_error)
    expect_true(all(0 <= out$lower & out$lower <= out$bias_corrected &
                    out$bias_corrected <= out$upper & out$upper <= 1))
    if (!is.null(lo)) {
      expect_true(all(out$lower <= lo & out$upper >= hi))
      for (i in split(seq_len(nrow(out)), out$eval_1)) {
        i <- i[order(out$eval_2[i])]
        expect_true(all(diff(out$lower[i]) >= -1e-14 & diff(out$upper[i]) >= -1e-14))
      }
    }
    lo <- out$lower
    hi <- out$upper
  }
  profile <- args
  profile$perspective <- FALSE
  expect_error(suppressWarnings(do.call(plot, profile)), "common ordered Y grid")
  display <- .np_conditional_display_construction(args$bias.control, "symmetric-sd", b)
  subtitle <- .np_plot_variability_descriptor("bootstrap", "simultaneous", .05,
                 "bias-corrected", construction = display)$candidates
  expect_true(all(grepl("raw pairs SD", subtitle, fixed = TRUE)))
  expect_match(.np_plot_all_band_legend_labels("bootstrap", display)[["simultaneous"]],
               "shape-constrained CDF", fixed = TRUE)
  args$proper <- FALSE
  expect_error(do.call(plot, args), "cdf.constraint", fixed = TRUE)
  args$proper <- TRUE
  args$interval <- "reference-pairs"
  expect_error(do.call(plot, args), "cdf.constraint", fixed = TRUE)
  expect_error(np_conditional_bias_control("pairs-score", cdf.constraint = "raw-sd"),
               "requires nearest-pairs")
})
