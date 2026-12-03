# Nonlexical labels and repeated observations give a single ordinal axis.
ordered_shape_data <- function() {
  set.seed(20983)
  lev <- c("trial", "basic", "plus", "advanced")
  z <- ordered(sample(rep(lev, c(18, 9, 13, 8))), levels = lev)
  d <- data.frame(z = z, x = rnorm(length(z)))
  d$y <- c(1, 2.5, 1.8, 3.4)[as.integer(z)] + .2*d$x + rnorm(nrow(d), sd = .13)
  d
}

test_that("ordered shape restrictions use fitted levels and their actual predecessor", {
  d <- ordered_shape_data()
  g <- ordered(levels(d$z), levels = levels(d$z))
  b <- npregbw(y ~ z, data = d, bws = .12, bandwidth.compute = FALSE)
  f <- npreg(b)
  free <- npshape(f, lower = function(z) {stopifnot(is.ordered(z)); -100})
  expect_identical(unname(weights(free)), rep(1, nrow(d)))
  expect_gte(min(diff(npshape(f, "convex")$shape$nodes$fitted, differences=2)), -1e-7)
  expect_error(npshape(f, "nondecreasing", grid = "other"), "level")
  expect_error(npshape(f, "nondecreasing", grid = 1:4), "level")
  expect_error(npshape(f, bounds = list(list(s = 4, lower = 0))), "highest supported order 3")
  coarse <- npshape(f, "nondecreasing", at = "grid", grid = g[c(4, 1)])
  sc <- npshaperefine(coarse, g[2:3])
  v <- as.numeric(predict(sc, component = TRUE, grid = g))
  expect_gt(max(abs(weights(sc)-1)), .02)
  expect_true(all(diff(v) >= -1e-7))
  wfit <- npreg(bws = b, txdat = d["z"], tydat = d$y*weights(sc), exdat = data.frame(z = g))
  expect_equal(v, as.numeric(fitted(wfit)), tolerance = 1e-9)
  expect_equal(as.numeric(fitted(sc)), v[as.integer(d$z)], tolerance = 1e-9)
  expect_equal(predict(sc, component = TRUE, grid = g, gradient.order = 1),
               c(NA_real_, diff(v)), tolerance = 1e-10)
  scoped <- npshape(f, at = "grid", grid = g[c(1,3)], bounds = list(list(s = 1, lower = 0)))
  u <- as.numeric(predict(scoped, component = TRUE, grid = g))
  expect_gt(max(abs(weights(scoped)-1)), .02)
  expect_gte(u[3]-u[2], -1e-7)
  p <- plot(sc, output = "data")$panels[[1L]]
  expect_equal(as.character(p$grid[[1L]]), as.character(g))
  expect_equal(as.numeric(p$display$shape$estimate), v, tolerance = 1e-9)
  expect_error(plot(sc, band.target = "constrained"), "constrained intervals")
})

test_that("ordered semiparametric shapes restrict the selected component", {
  d <- ordered_shape_data()
  g <- ordered(levels(d$z), levels = levels(d$z))
  for (method in c("robinson", "joint.cv", "coefficient")) {
    if (method == "coefficient") {
      b <- npscoefbw(y ~ x | z, data = d, bws = .12, bandwidth.compute = FALSE)
      f <- npscoef(b, iterate = FALSE, betas = TRUE)
      sc <- npshape(f, "nondecreasing", coefficient = "(Intercept)")
      other <- npscoef(b, txdat=d["x"], tzdat=d["z"], tydat=d$y*weights(sc),
                       exdat=data.frame(x=rep(0,4)), ezdat=data.frame(z=g), iterate=FALSE, betas=TRUE)$beta[,1L]
    } else {
      h <- if (method == "robinson") matrix(c(.12,.18),2L) else .12
      b <- npplregbw(y ~ x | z, data=d, bws=h, bandwidth.compute=FALSE, plmethod=method)
      f <- npplreg(b)
      sc <- npshape(f, "nondecreasing")
      fit <- npplreg(b, txdat=d["x"], tzdat=d["z"], tydat=d$y*weights(sc),
                     exdat=data.frame(x=rep(0,4)), ezdat=data.frame(z=g))
      other <- if (method == "joint.cv") fit$g else fitted(fit)
    }
    v <- predict(sc, component=TRUE, grid=g)
    expect_equal(as.numeric(v), as.numeric(other), tolerance=1e-8)
    expect_gt(max(abs(weights(sc)-1)), .02)
    expect_gte(min(diff(v)), -1e-7)
    expect_equal(predict(sc, component=TRUE, grid=g, gradient.order=1), c(NA_real_,diff(v)), tolerance=1e-9)
    curved <- if (method == "coefficient") npshape(f,"convex",coefficient="(Intercept)") else npshape(f,"convex")
    u <- as.double(predict(curved,component=TRUE,grid=g))
    expect_gte(min(diff(u,differences=2)), -1e-7)
    expect_equal(predict(curved,component=TRUE,grid=g,gradient.order=2),
                 c(NA_real_,NA_real_,diff(u,differences=2)),tolerance=1e-9)
  }
})

test_that("ordered quantiles agree with their fitted final regression or tilted CDF", {
  d <- ordered_shape_data()
  g <- ordered(levels(d$z), levels = levels(d$z))
  e <- data.frame(z = g)
  for (method in c("lsq", "inverse")) {
    if (method == "lsq") {
      b <- nplsqregbw(bws=y~z,data=d,bw=.12,delta=.3,tau=.25,scale=rep(1,nrow(d)),bandwidth.compute=FALSE)
      f <- nplsqreg(b)
    } else {
      skip_if_not_installed("nloptr")
      b <- npcdistbw(y~z,data=d,bws=c(.24,.12),oxkertype="liracine",bandwidth.compute=FALSE)
      f <- npqreg(b,tau=.25,tol=1e-12,small=1e-12)
    }
    sc <- npshape(f,"nondecreasing")
    v <- as.numeric(predict(sc,newdata=e))
    expect_gt(max(abs(weights(sc)-1)),.02)
    expect_gte(min(diff(v)),-1e-7)
    expected <- if (method == "lsq") drop(nplsqreghat(f,exdat=e) %*% (weights(sc)*b$qdat)) else
      vapply(seq_along(g),function(j) {
        k <- .12^abs(as.integer(d$z)-j)*weights(sc)
        uniroot(function(q) sum(k*(pnorm((q-d$y)/.24)-.25)),range(d$y),tol=1e-12)$root
      },numeric(1))
    expect_equal(v,as.numeric(expected),tolerance=2e-8)
    expect_equal(as.numeric(gradients(sc)), c(NA_real_,diff(v))[as.integer(d$z)], tolerance=1e-8)
    expect_equal(as.numeric(plot(sc,output="data")$panels[[1L]]$display$shape$estimate),v,tolerance=1e-8)
    sc <- npshape(f,at="grid",grid=g[3],bounds=list(list(s=2,lower=.1)))
    sc <- npshaperefine(sc,g)
    v <- as.numeric(predict(sc,newdata=e))
    second <- diff(v,differences=2)
    expect_gte(min(second),.1-1e-7)
    expect_equal(as.numeric(gradients(sc,gradient.order=2)),
                 c(NA_real_,NA_real_,second)[as.integer(d$z)],tolerance=1e-8)
    if (method == "inverse") {
      score <- vapply(seq_along(g),function(j)
        sum(.12^abs(as.integer(d$z)-j)*weights(sc)*(pnorm((v[j]-d$y)/.24)-.25)),numeric(1))
      expect_lt(max(abs(score)),1e-7)
    }
  }
})

test_that("ordered density shapes preserve finite-support mass and a named mode", {
  d <- ordered_shape_data()
  g <- ordered(levels(d$z),levels=levels(d$z))
  for (conditional in c(FALSE, TRUE)) {
    if (conditional) {
      b <- npcdensbw(z~x,data=d,bws=c(.14,.44),oykertype="racineliyan",bandwidth.compute=FALSE)
      f <- npcdens(b)
      shape <- function(...) npshape(f,x=0,...)
      value <- function(s) as.numeric(predict(s,eydat=g))
      ordinary <- fitted(npcdens(b,exdat=data.frame(x=rep(0,4)),eydat=data.frame(z=g)))
    } else {
      b <- npudensbw(~z,data=d,bws=.14,okertype="racineliyan",bandwidth.compute=FALSE)
      f <- npudens(b)
      shape <- function(...) npshape(f,...)
      value <- function(s) as.numeric(predict(s,component=TRUE,grid=g))
      ordinary <- fitted(npudens(b,edat=data.frame(z=g)))
    }
    expect_equal(value(shape(lower=0)),as.numeric(ordinary),tolerance=1e-9)
    sc <- shape(constraint="unimodal",mode="basic",bounds=list(list(s=1L,lower=-1)))
    v <- value(sc)
    expect_gte(min(v),0)
    expect_equal(sum(v),1,tolerance=1e-10)
    expect_true(all(diff(v)*c(1,-1,-1) >= -1e-7))
    expect_gt(max(abs(weights(sc)-1)),.01)
    change <- if (conditional) predict(sc,eydat=g,s=1) else predict(sc,component=TRUE,grid=g,gradient.order=1)
    expect_equal(as.numeric(change),c(NA_real_,diff(v)),tolerance=1e-9)
  }
})

test_that("unoccupied ordered levels retain their fitted probability and grid position", {
  lev <- c("fair", "middle", "good", "best")
  z <- ordered(rep(lev[c(1,3,4)], c(12,10,14)), levels=lev)
  d <- data.frame(z, y=1+as.integer(z)+sin(seq_along(z)))
  g <- ordered(lev,levels=lev)
  b <- npudensbw(~z,data=d,bws=.2,okertype="racineliyan",bandwidth.compute=FALSE)
  f <- npudens(b)
  sc <- npshape(f, lower=0)
  v <- as.numeric(predict(f, edat=data.frame(z=g)))
  expect_gt(v[2], .05)
  expect_equal(sc$shape$nodes$fitted, v, tolerance=1e-10)
  expect_equal(sum(v),1,tolerance=1e-10)
  expect_equal(as.character(npshape(f,lower=0,at="sample")$shape$nodes$level),lev[-2])
  reg <- npreg(npregbw(y~z,data=d,bws=.1,bandwidth.compute=FALSE))
  sc <- npshape(reg,"nonincreasing")
  saved <- unserialize(serialize(sc,NULL))
  p <- plot(saved,output="data")$panels[[1L]]
  expect_equal(as.character(p$grid[[1L]]),lev)
  expect_equal(as.numeric(p$display$shape$estimate),as.numeric(predict(sc,component=TRUE,grid=g)))
})

test_that("ordered envelopes use complete backward differences even on sparse grids", {
  d <- ordered_shape_data()
  g <- levels(d$z)
  f <- npreg(npregbw(y ~ z, data=d, bws=.12, bandwidth.compute=FALSE))
  bound <- function(z) { stopifnot(is.ordered(z)); .1 }
  b <- list(list(s=2, lower=bound), list(s=3, upper=5))
  sc <- npshape(f, at="grid", grid=g[3:4], bounds=b)
  v <- as.double(predict(sc, component=TRUE, grid=g))
  expect_gte(min(diff(v, differences=2)), .1-1e-7)
  expect_lte(diff(v, differences=3), 5+1e-7)
  for (s in 1:3) {
    i <- c(4,1,3,4,2)
    expect_equal(as.double(predict(sc, component=TRUE, grid=g[i], gradient.order=s)),
                 c(rep(NA_real_,s),diff(v,differences=s))[i], tolerance=1e-9)
  }
  expect_error(npshaperefine(sc,g[1:2]), "resupply")
  full <- npshaperefine(sc,g[1:2],bounds=b)
  expect_equal(full$shape$nodes$fitted,v,tolerance=1e-7)
  expect_error(npshape(f,at="grid",grid=g[2],bounds=b),"no applicable")
  expect_error(npshape(f,bounds=list(list(s=2,lower=1,upper=0))), "incompatible")
  both <- npshape(f,c("nondecreasing","concave"),distance="fits")
  expect_gte(min(diff(both$shape$nodes$fitted)), -1e-7)
  expect_lte(max(diff(both$shape$nodes$fitted,differences=2)), 1e-7)
})

test_that("ordered log-concavity preserves normalization and contiguous support", {
  d <- ordered_shape_data()
  g <- levels(d$z)
  f <- npudens(npudensbw(~z,data=d,bws=.14,okertype="racineliyan",bandwidth.compute=FALSE))
  expect_error(npshape(f,"log-concave",at="grid",grid=g[-1]), "complete fitted support")
  a <- npshape(f,"log-concave")
  h <- npcdens(npcdensbw(z~x,data=d,bws=c(.14,.44),oykertype="racineliyan",bandwidth.compute=FALSE))
  b <- npshape(h,"log-concave",x=0,distance="fits")
  for (sc in list(a,b)) {
    v <- if (inherits(sc,"npcdensshape")) predict(sc,eydat=g) else predict(sc,component=TRUE,grid=g)
    expect_equal(sum(v),1,tolerance=1e-10)
    expect_lte(max(diff(log(v),differences=2)),1e-8)
    cert <- sc$shape$log.search
    expect_gt(cert$regions,0)
    expect_lte(cert$upper-cert$lower,cert$tolerance)
  }
  expect_equal(predict(b,eydat=g,s=3),c(rep(NA_real_,3),diff(predict(b,eydat=g),differences=3)))
  z <- ordered(rep(c("a","d"),c(3,6)),levels=letters[1:4])
  holes <- npudens(npudensbw(~z,bws=0,okertype="racineliyan",bandwidth.compute=FALSE))
  expect_equal(npshape(holes,"log-concave")$shape$nodes$fitted,c(0,0,0,1))
  # The symmetric three-level optimum is uniform. Each category has
  # constant donor multipliers, so the objective is available independently.
  z <- ordered(rep(letters[1:3],c(9,5,9)))
  f <- npudens(npudensbw(~z,bws=0,okertype="racineliyan",bandwidth.compute=FALSE))
  sc <- npshape(f,"log-concave")
  loss <- sum(c(9,5,9)*(23/(3*c(9,5,9))-1)^2)/2
  expect_lte(sc$shape$log.search$lower,loss+1e-11)
  expect_gte(sc$shape$log.search$upper,loss-1e-11)
})
