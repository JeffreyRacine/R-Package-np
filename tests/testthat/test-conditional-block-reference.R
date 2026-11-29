test_that("ordered conditional pairs require a compatible law and retain clustering", {
  set.seed(610)
  d <- data.frame(x=rnorm(63L),y=rnorm(63L))
  b <- npcdistbw(y~x,data=d,bws=c(.4,.45),bandwidth.compute=FALSE)
  c <- np_conditional_bias_control("block-reference")
  admit <- function(law,grad=FALSE,cdf=TRUE)
    .np_conditional_control(c,b,cdf,"bootstrap","bias-corrected","default",law,grad,FALSE,FALSE)
  expect_true(admit("geom"))
  expect_true(admit("fixed"))
  expect_error(admit("inid"),"block-reference")
  expect_error(admit("geom",grad=TRUE),"block-reference")
  grid <- data.frame(x=c(-.1,.2,.4),y=c(-.6,.3,.7))
  sel <- .np_udist_bc_block_request(d["x"],"fixed",4L)
  root <- function(scope,selection)
    .np_with_seed(810,.np_conditional_time_reference(b,d$x,d$y,grid,99L,.05,scope,selection))
  before <- .Random.seed
  point <- root("pointwise",sel)
  all <- root("all",sel)
  expect_identical(point$bands$pointwise,all$bands$pointwise)
  expect_identical(names(point$bands),"pointwise")
  expect_false(point$resolution.limited)
  expect_true(all$resolution.limited)
  expect_identical(all$block.selection$length,4L)
  expect_true(all(all$bands$simultaneous[,1]<=all$bands$pointwise[,1]))
  expect_true(all(all$bands$bonferroni[,2]>=all$bands$simultaneous[,2]))
  expect_identical(before,.Random.seed)
})

test_that("fixed ordered level bands recognize two zero polynomial degrees", {
  i <- seq_len(80L)
  d <- data.frame(x=sin(i/11), z=cos(i/13), y=sin(i/15))
  control <- np_conditional_bias_control("block-reference")
  for (cdf in c(FALSE, TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    for (bwtype in c("fixed", "generalized_nn", "adaptive_nn")) {
      for (degree in list(c(0L, 0L), c(1L, 0L), c(0L, 1L))) {
        b <- make(y~x+z, data=d, bwtype=bwtype, regtype="lp", degree=degree,
                  bws=if (bwtype=="fixed") rep(.35,3) else rep(18,3), bandwidth.compute=FALSE)
        call <- function(law, gradient=FALSE)
          .np_conditional_control(control, b, cdf, "bootstrap", "bias-corrected",
                                  "default", law, gradient, FALSE, FALSE)
        for (law in c("geom","fixed")) {
          if (bwtype=="fixed" && all(degree==0L)) {
            expect_true(call(law))
            expect_error(call(law,TRUE), "block-reference requires")
          } else {
            expect_error(call(law), "block-reference requires")
          }
        }
      }
    }
  }
})

test_that("ordered radial profiles preserve the requested law and screen all displayed axes", {
  i <- seq_len(100)
  d <- data.frame(x=i/100, z=cos(i), y=sin(i/7)+i/200)
  b <- npcdistbw(y~x+z, data=d, regtype="lc", bwtype="generalized_nn",
                 cxkertype="epanechnikov", cykertype="uniform",
                 bws=c(25,23,27), bandwidth.compute=FALSE)
  expect_true(.np_conditional_central_radial_blocks(b, TRUE, "geom"))
  expect_false(.np_conditional_central_radial_blocks(b, TRUE, "fixed"))
  expect_true(.np_conditional_central_radial_blocks(b, FALSE, "fixed"))
  u <- b
  u$cxkertype <- "uniform"
  u$type <- "adaptive_nn"
  expect_false(.np_conditional_central_radial_blocks(u, FALSE, "fixed"))
  u$cykertype <- "gaussian"
  expect_true(.np_conditional_central_radial_blocks(u, FALSE, "fixed"))
  expect_false(.np_conditional_central_radial_blocks(u, FALSE, "geom"))
  expect_false(.np_conditional_central_radial_blocks(u, TRUE, "fixed"))
  g <- data.frame(x=median(d$x), x2=median(d$z), y=median(d$y))
  call <- function(grid) .np_conditional_ann_inference(b,d$x,d$y,grid,29L,.05,TRUE,
    other.x=d$z, block.selection=list(length=4L,law="geom"))
  for (axis in c("x","x2","y")) {
    shown <- g
    shown[[axis]] <- min(d[[if (axis=="x2") "z" else axis]])
    expect_error(call(shown), if (axis=="y") "central 90 percent" else "central 60 percent")
  }
})

test_that("ordered two-predictor beta density references use physical response units", {
  i <- seq_len(100L)
  x <- sin(i * .25) + i / 1000
  z <- cos(i * .20) - i / 900
  y <- plogis(sin(i * .35) + .25 * x)
  at <- c(.5, .05, 1, .5, 0)
  plan <- list(x=x, x2=z, y=y, gx=c(-.1, .2), gx2=c(.15, 0),
               gy=unique(at), index=cbind(c(1L, 2L, 2L, 1L, 2L), match(at, unique(at))),
               rank=c(20L, 25L), rank2=22L, cdf=FALSE, kernel="beta")
  reference <- function(lower, span, generalized, empirical) {
    plan$physical.span <- span
    plan$empirical.response <- empirical
    grid <- data.frame(x=plan$gx[plan$index[, 1L]], x2=plan$gx2[plan$index[, 1L]],
                       y=lower + span * at)
    .np_conditional_time_profile_reference(plan, grid, list(length=5L), .05,
                                           .05 / (2 * nrow(unique(grid))), TRUE, generalized)
  }
  for (generalized in c(FALSE, TRUE)) for (empirical in c(FALSE, TRUE)) {
    unit <- reference(0, 1, generalized, empirical)
    physical <- reference(2, 3, generalized, empirical)
    expect_equal(3 * physical$point, unit$point, tolerance=1e-12)
    expect_equal(3 * physical$joint, unit$joint, tolerance=1e-12)
    expect_equal(unit$point[1L, ], unit$point[4L, ], tolerance=0)
    expect_equal(unit$point[c(3L, 5L), 1L], c(0, 0), tolerance=0)
  }
})

test_that("bounded ordered CDFs count two-predictor work only when evaluating stochastic rows", {
  stub <- function(...) stop("draw allocation began before the resource check")
  plan <- list(x=1:30, y=seq(.01, .99, length.out=30), gx=.4, gy=.5,
               cdf=TRUE, kernel="beta", conditioning.kernel="gaussian",
               rank=c(6L, 8L), empirical.response=FALSE)
  grid <- data.frame(x=.4, y=.5)
  limit <- 256 * 1024^2
  checked <- function(at, paired) {
    grid$y <- at
    .np_conditional_bounded_time_cdf(plan, grid, c(6, 7, 8), 99L, .05,
      "all", list(length=5L, law="fixed"), stub, stub, "nearest-pairs",
      paired, FALSE, response.bounds=c(0, 1), reference.bytes=limit)
  }
  for (paired in c(FALSE, TRUE)) {
    expect_error(checked(.5, paired), "256 MiB")
    for (at in c(0, 1)) {
      face <- checked(at, paired)
      expect_identical(face$B, 0L)
      expect_equal(face$bands$simultaneous, cbind(lower=at, upper=at), tolerance=0)
    }
  }
})

test_that("two-predictor ordered beta profiles distinguish observed targets from known CDF faces", {
  i <- seq_len(90)
  d <- data.frame(x=i/90, z=cos(i), y=2+3*plogis(sin(i/5)+i/120))
  b <- npcdistbw(y~x+z, data=d, bws=c(24,25,22), bandwidth.compute=FALSE,
    bwtype="generalized_nn", regtype="lc", cykertype="beta",
    cykerbound="fixed", cykerlb=2, cykerub=5)
  expect_true(.np_conditional_ordered_beta_profile(b))
  fitted.support <- b
  fitted.support$cykerbound <- "range"
  expect_false(.np_conditional_ordered_beta_profile(fitted.support))
  g <- data.frame(x=median(d$x),x2=median(d$z),y=c(2,5))
  call <- function(grid, cdf) .np_conditional_ann_inference(b,d$x,d$y,grid,
    29L,.05,cdf,other.x=d$z,block.selection=list(length=5L,law="fixed"))
  got <- call(g, TRUE)
  expect_equal(got$bands$simultaneous, cbind(lower=c(0,1),upper=c(0,1)),tolerance=0)
  expect_identical(got$B, 0L)
  expect_error(call(g,FALSE),"observed response range")
  g$y <- (2+min(d$y))/2
  expect_error(call(g,TRUE),"observed response range")
  g$y <- median(d$y)
  g$x2 <- min(d$z)
  expect_error(call(g,TRUE),"central 60 percent")
})

test_that("ordered all-uniform CDFs qualify each requested scope separately", {
  i <- seq_len(105)
  d <- data.frame(x=i/105, z=cos(i), y=sin(i/7)+i/220)
  bw <- npcdistbw(y~x+z,data=d,bws=c(39,40,42),bandwidth.compute=FALSE,
    regtype="lc",bwtype="generalized_nn",cxkertype="uniform",cykertype="uniform")
  ctrl <- np_conditional_bias_control("block-reference")
  for (law in c("fixed","geom")) for (cal in c("default","symmetric-sd","asymmetric-sd")) {
    check <- function(scope) .np_conditional_control(ctrl,bw,TRUE,"bootstrap",
      "bias-corrected",cal,law,FALSE,FALSE,FALSE,band=scope)
    for (scope in c("pointwise","simultaneous","bonferroni","all")) {
      ok <- scope=="pointwise" || cal=="asymmetric-sd" || (cal=="default" && scope=="simultaneous")
      if (ok) expect_true(check(scope)) else expect_error(check(scope),"block-reference")
    }
  }
  g <- data.frame(x=median(d$x),x2=median(d$z),y=quantile(d$y,c(.4,.6),names=FALSE))
  z <- .np_with_seed(189L, .np_conditional_ann_inference(bw,d$x,d$y,g,99L,.05,TRUE,
    band="simultaneous", other.x=d$z,block.selection=list(length=4L,law="fixed")))
  expect_identical(names(z$bands),c("pointwise","simultaneous"))
})

test_that("ordered Gaussian GNN levels honor the two fitted predictor supports", {
  i <- seq_len(121)
  d <- data.frame(x=i/130, z=sin(i), y=cos(i/13))
  control <- np_conditional_bias_control("block-reference")
  for (cdf in c(TRUE, FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    bw <- make(y~x+z, data=d, bws=c(35,37,39), bandwidth.compute=FALSE,
               regtype="lc", bwtype="generalized_nn", cxkerbound="fixed",
               cxkerlb=c(0,-Inf), cxkerub=c(Inf,1))
    admit <- function(b, law="fixed", calibration="default", gradient=FALSE)
      .np_conditional_control(control, b, cdf, "bootstrap", "bias-corrected",
                              calibration, law, gradient, FALSE, FALSE, band="all")
    for (law in c("fixed", "geom")) {
      for (cal in c("default", "symmetric-sd", "asymmetric-sd"))
        expect_true(admit(bw, law, cal))
    }
    expect_error(admit(bw, "inid"), "block-reference")
    expect_error(admit(bw, calibration="normal-sd"), "block-reference")
    expect_error(admit(bw, gradient=TRUE), "block-reference")
    outside <- function(x, y) {
      grid <- data.frame(x=x, x2=median(d$z), y=y)
      .np_conditional_ann_inference(bw,d$x,d$y,grid,99L,.05,cdf,band="all",
        other.x=d$z, block.selection=list(length=4L,law="fixed"))
    }
    expect_error(outside(min(d$x), median(d$y)), "central 60 percent")
    expect_error(outside(median(d$x), max(d$y)), "central 90 percent")
    invalid.range <- bw
    invalid.range$cxkerbound <- "range"
    expect_error(admit(invalid.range), "block-reference")
    bounded.y <- bw
    bounded.y$cykerbound <- "fixed"
    bounded.y$cykerlb <- -1
    bounded.y$cykerub <- 1
    expect_error(admit(bounded.y), "block-reference")
  }
})

test_that("bounded adaptive blocks respect the fitted predictor counts and response role", {
  i <- seq_len(120)
  d <- data.frame(x = i/130, z = sin(i/9), y = cos(i/21))
  ctrl <- np_conditional_bias_control("block-reference")
  make <- function(cdf, counts) {
    fun <- if (cdf) npcdistbw else npcdensbw
    fun(y~x+z, data=d, bws=counts, bandwidth.compute=FALSE, regtype="lc",
        bwtype="adaptive_nn", cxkerbound="range")
  }
  scope <- function(b, cdf, law) {
    .np_conditional_control(ctrl, b, cdf, "bootstrap", "bias-corrected",
                            "default", law, FALSE, FALSE, FALSE, band="all")
  }
  # At length ten each block can contribute one copy of each source row.
  k <- 12L
  at <- data.frame(x=median(d$x), x2=median(d$z), y=quantile(d$y,c(.4,.6),names=FALSE))
  level <- function(b, cdf) {
    .np_with_seed(301L, .np_conditional_ann_inference(b,d$x,d$y,at,99L,.05,cdf,
      band="all",other.x=d$z,block.selection=list(length=10L,law="fixed")))
  }
  b <- make(TRUE,c(8L,k,k))
  expect_true(scope(b, TRUE, "fixed"))
  expect_true(scope(b, TRUE, "geom"))
  expect_true(all(is.finite(level(b, TRUE)$center)))
  for (counts in list(c(8L,k-1L,k),c(8L,k,k-1L)))
    expect_error(level(make(TRUE,counts),TRUE), "both fitted predictor counts")
  density <- make(FALSE,c(k,k,k))
  expect_true(scope(density, FALSE, "fixed"))
  expect_error(scope(density, FALSE, "geom"), "block-reference")
  expect_true(all(is.finite(level(density, FALSE)$center)))
  expect_error(level(make(FALSE,c(k-1L,k,k)),FALSE), "all three fitted ranks")
})

test_that("generalized-neighbour block profiles respect known predictor and response limits", {
  i <- seq_len(120)
  d <- data.frame(x=i/121, z=sin(i/8), y=2+3*plogis(cos(i/9)+i/120))
  for (kernel in c("gaussian","epanechnikov","uniform","beta")) {
    args <- list(formula=y~x+z, data=d, bws=c(43,35,38), bandwidth.compute=FALSE,
                 regtype="lc", bwtype="generalized_nn", cxkerbound="fixed",
                 cxkerlb=c(0,-1), cxkerub=c(1,1), cykertype=kernel)
    if (kernel == "beta") args <- c(args, list(cykerbound="fixed", cykerlb=2, cykerub=5))
    for (cdf in c(FALSE, TRUE)) {
      b <- do.call(if (cdf) npcdistbw else npcdensbw, args)
      select <- function(bandwidth) .np_conditional_control(np_conditional_bias_control("block-reference"),
               bandwidth, cdf, "bootstrap","bias-corrected","default","fixed",FALSE,FALSE,FALSE,band="all")
      expect_true(select(b))
      other <- b
      other$cxkerub[2L] <- Inf
      for (lb in c(-1, -Inf)) {
        other$cxkerlb[2L] <- lb
        if (kernel %in% c("gaussian","epanechnikov")) expect_true(select(other))
        else expect_error(select(other), "block-reference")
        if (kernel == "gaussian") {
          expect_true(.np_conditional_ordered_bounded_x_profile(other))
          for (support in c("fixed", "range")) {
            bounded.y <- other
            bounded.y$cykerbound <- support
            bounded.y$cykerlb <- 2
            bounded.y$cykerub <- 5
            expect_error(select(bounded.y), "block-reference")
          }
        }
        adaptive <- other
        adaptive$type <- "adaptive_nn"
        if (kernel %in% c("gaussian","epanechnikov")) expect_true(select(adaptive))
        else expect_error(select(adaptive), "block-reference")
      }
      other <- b
      other$cxkerbound <- "range"
      expect_true(select(other))
      other <- b
      other$cxkerlb[2L] <- -Inf
      other$cxkerub[1L] <- Inf
      expect_true(select(other))
      other$cxkerbound <- "range"
      expect_error(select(other), "block-reference")
      other <- b
      other$type <- "adaptive_nn"
      expect_true(select(other))
      calc <- function(grid,bw=b) .np_conditional_ann_inference(bw,d$x,d$y,grid,99L,.05,cdf,
        other.x=d$z,block.selection=list(law="fixed",length=5))
      g <- data.frame(x=median(d$x),x2=median(d$z),y=min(d$y))
      expect_error(calc(g), "central 90 percent")
      g$y <- median(d$y)
      g$x2 <- min(d$z)
      expect_error(calc(g), "central 60 percent")
      if (kernel == "beta" && cdf) {
        faces <- data.frame(x=median(d$x),x2=median(d$z),y=c(2,5))
        v <- calc(faces)
        expect_identical(v$B,0L)
        expect_equal(unname(v$bands$simultaneous),matrix(c(0,1,0,1),2),tolerance=0)
      }
    }
  }
})

test_that("ordered uniform density uses its fitted extended predictor distance", {
  i <- seq_len(80L)
  data <- data.frame(x=i/82,z=sin(i/11),y=cos(i/7)+i/130)
  fits <- function(widths, swap=FALSE, bound=TRUE) {
    vars <- if(swap)c("z","x") else c("x","z")
    extra <- if(bound)list(cxkerbound="fixed",cxkerlb=if(swap)c(-1,0)else c(0,-1),
                          cxkerub=if(swap)c(1,1)else c(1,1))else list()
    do.call(npcdensbw,c(list(xdat=data[vars],ydat=data["y"],bws=widths,bandwidth.compute=FALSE,
             regtype="lc",bwtype="generalized_nn",cxkertype="gaussian",cykertype="uniform"),extra))
  }
  get.band <- function(b,swapped=FALSE) {
    x <- if(swapped)data$z else data$x
    z <- if(swapped)data$x else data$z
    grid <- data.frame(x=median(x),x2=median(z),y=quantile(data$y,c(.3,.5,.7),names=FALSE))
    .np_with_seed(410L,.np_conditional_ann_inference(b,x,data$y,grid,99L,.05,FALSE,
          band="all",paired.sd=TRUE,other.x=z,block.selection=list(length=5L,law="fixed")))
  }
  b <- fits(c(22,100,19))
  c <- get.band(b)
  identical.axes <- get.band(fits(c(22,19,100),TRUE),TRUE)
  expect_equal(c$center,identical.axes$center,tolerance=1e-12)
  for(scope in c("simultaneous","pointwise","bonferroni"))
    expect_equal(c$bands[[scope]],identical.axes$bands[[scope]],tolerance=1e-11)
  plain <- get.band(fits(c(22,100,19),bound=FALSE))
  expect_equal(plain$bands,c$bands,tolerance=1e-11)
  expect_error(get.band(fits(c(22,100,81))),"unscaled donor ranks")
  expect_error(get.band(fits(c(81,23,19))),"unscaled donor ranks")
  expect_error(get.band(fits(c(2,23,19))),"above two")
})

test_that("ordered generalized-neighbour profiles honor reflected one-sided predictor supports", {
  i <- seq_len(110)
  d <- data.frame(x=i/120,z=sin(i/19),y=2+3*plogis(cos(i/13)+i/120))
  get.cdf <- function(d,lower,upper) {
    b <- npcdistbw(xdat=d[c("x","z")],ydat=d["y"],regtype="lc",bwtype="generalized_nn",
      bws=c(36,44,28),bandwidth.compute=FALSE,cxkerbound="fixed",cxkerlb=lower,
      cxkerub=upper,cykertype="beta",cykerbound="fixed",cykerlb=2,cykerub=5)
    grid <- data.frame(x=median(d$x),x2=median(d$z),y=c(2,quantile(d$y,c(.35,.6),names=FALSE),5))
    .np_with_seed(3109L,.np_conditional_ann_inference(b,d$x,d$y,grid,99L,.05,TRUE,
       other.x=d$z,paired.sd=TRUE,asymmetric=TRUE,band="all",block.selection=list(law="geom",length=5L)))
  }
  a <- get.cdf(d,c(0,-Inf),c(Inf,1))
  d$x <- -d$x
  b <- get.cdf(d,c(-Inf,-Inf),c(0,1))
  expect_equal(a$center,b$center,tolerance=1e-11)
  expect_equal(a$se,b$se,tolerance=1e-11)
  for (sc in c("simultaneous","pointwise","bonferroni")) {
    expect_equal(a$bands[[sc]],b$bands[[sc]],tolerance=1e-11)
    expect_equal(unname(a$bands[[sc]][c(1L,4L),,drop=FALSE]),matrix(c(0,1,0,1),2L),tolerance=0)
  }
})

test_that("bounded adaptive block CDFs use both fitted predictor counts", {
  n <- 120L
  i <- seq_len(n)
  d <- data.frame(x = sin(i / 8), z = cos(i / 11), y = 2 + 3 * plogis(sin(i / 8) + i / n))
  support <- list(cxkerbound = "fixed", cxkerlb = c(-1, -Inf), cxkerub = c(Inf, 1))
  grid <- data.frame(x = median(d$x), x2 = median(d$z), y = quantile(d$y, c(.35, .65), names = FALSE))
  fit <- function(k, support) {
    do.call(npcdistbw, c(list(xdat = d[c("x", "z")], ydat = d["y"], regtype = "lc",
      bwtype = "adaptive_nn", bws = k, bandwidth.compute = FALSE, cykertype = "beta",
      cykerbound = "fixed", cykerlb = 2, cykerub = 5), support))
  }
  evaluate <- function(b) .np_with_seed(301L, .np_conditional_ann_inference(
    b, d$x, d$y, grid, 99L, .05, TRUE, band = "all", other.x = d$z,
    block.selection = list(length = 10L, law = "fixed")))
  for (domain in list(support, list(cxkerbound = "range"))) {
    for (counts in list(c(8L, 11L, 12L), c(8L, 12L, 11L))) {
      expect_error(evaluate(fit(counts, domain)), "both fitted predictor counts")
    }
    b <- fit(c(8L, 12L, 12L), domain)
    result <- evaluate(b)
    native <- npcdist(bws = b, txdat = d[c("x", "z")], tydat = d["y"],
      exdat = setNames(grid[c("x", "x2")], c("x", "z")), eydat = grid["y"])
    expect_equal(as.numeric(result$original), as.numeric(fitted(native)), tolerance = 1e-9)
  }
})
