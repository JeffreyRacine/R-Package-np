test_that("a fixed-x conditional shape retains its kernel masses and normalizes its tilted slice", {
  dat <- data.frame(x = factor(rep(c("a","a","b"), 6)), y = seq(-1,1,length.out=18))
  bw <- npcdensbw(y ~ x, data=dat, bws=c(.45,0), bwscaling=FALSE, bandwidth.compute=FALSE)
  model <- npcdens(bw)
  g <- seq(-.7,.7,length.out=9)
  free <- npshape(model, lower=0, at="grid", grid=g)
  expect_identical(as.character(free$shape$conditioning$x), "a")
  expect_identical(unname(weights(free)), rep(1,18))
  ordinary <- function(y, at) as.double(fitted(npcdens(bw,
    exdat=data.frame(x=factor(rep(at,length(y)), levels=levels(dat$x))),eydat=data.frame(y=y))))
  expect_equal(fitted(free),ordinary(g,"a"),tolerance=1e-10)
  expect_error(npshape(model,x="new",lower=0),"level")
  expect_error(npshape(model,x=c("a","b"),lower=0),"one nonmissing")
  for (distance in c("weights","fits")) {
    cap <- .96*ordinary(0,"b")
    sc <- npshape(model,x="b",at="grid",grid=0,upper=cap,distance=distance)
    expect_equal(predict(sc,0),cap,tolerance=1e-8)
    expect_equal(unname(weights(sc)[dat$x=="a"]),rep(1,sum(dat$x=="a")))
    expect_equal(sum(weights(sc)*sc$shape$conditioning.mass),1,tolerance=1e-11)
    expect_equal(integrate(function(y) predict(sc,y),-8,8)$value,1,tolerance=1e-7)
    expect_equal(predict(sc,newdata=data.frame(y=g)),predict(sc,eydat=g))
    expect_error(predict(sc,newdata=data.frame(x=g)),"response column")
    expect_equal(predict(sc,c(NA_real_,0))[1],NA_real_)
    refined <- npshaperefine(sc,.13,upper=cap)
    expect_identical(refined$shape$conditioning,sc$shape$conditioning)
    expect_true(all(predict(refined,c(0,.13))<=cap+1e-8))
    p <- plot(model,shape=refined,output="data",neval=11)
    expect_identical(p,plot(refined,output="data",neval=11))
    expect_equal(p$panels[[1]]$display$shape$estimate,predict(refined,p$panels[[1]]$grid[[1]]))
    expect_error(plot(refined,errors="bootstrap"),"point estimates")
  }
})

test_that("conditional density log curvature and response derivatives use the fitted slice", {
  # Unequal conditioning weights within two tied response centres exercise
  # the multiplier objective rather than uniform mass within each centre.
  d <- data.frame(x=c(-1,-.3,.3,1),y=c(-1,-1,1,1))
  b <- npcdensbw(y~x,data=d,bws=c(.5,.7),bwscaling=FALSE,bandwidth.compute=FALSE)
  model <- npcdens(b)
  for (dist in c("weights","fits")) {
    sc <- npshape(model,x=.2,constraint="log-concave",grid=0,at="grid",distance=dist)
    f <- predict(sc,0); d1 <- predict(sc,0,s=1); d2 <- predict(sc,0,s=2)
    expect_lte((f*d2-d1^2)/f^2,1e-7)
    expect_gt(max(abs(weights(sc)-1)),.1)
    expect_lte(sc$shape$log.search$upper-sc$shape$log.search$lower,sc$shape$log.search$tolerance+1e-12)
  }
  restricted <- npshape(model,x=.2,at="grid",grid=0,bounds=list(list(s=1L,upper=0)))
  expect_lte(predict(restricted,0,s=1),1e-8)
  smooth <- npshape(model,x=.2,at="grid",grid=c(-1,-.6,0,.4),constraint="unimodal",mode=-1)
  expect_lte(max(diff(predict(smooth,c(-1,-.6,0,.4)))),1e-8)
})

test_that("three-centre conditional log-concavity reduces to the analytic equal-mass case", {
  y <- c(rep(-1,3),0,rep(1,3))
  d <- data.frame(x=c(-1,1,-1,1,-1,1,-1),y=y)
  model <- npcdens(npcdensbw(y~x,data=d,bws=c(.5,.65),bwscaling=FALSE,bandwidth.compute=FALSE))
  total <- 7/(1+3*exp(-2))
  expected <- ifelse(y==0,7-total,total/6)
  for (dist in c("weights","fits")) {
    sc <- npshape(model,x=0,constraint="log-concave",distance=dist,grid=0,at="grid",
                 bounds=list(list(s=1L,lower=0,upper=0)))
    expect_equal(unname(weights(sc)),expected,tolerance=2e-7)
    expect_lte(sc$shape$log.search$upper-sc$shape$log.search$lower,sc$shape$log.search$tolerance)
  }
})

test_that("unequal conditioning masses reproduce the independent three-centre constrained optimum", {
  y <- c(rep(-1,3),0,rep(1,3))
  d <- data.frame(x=c(-.6,.35,.15,-.05,.15,.35,-.6),y=y)
  model <- npcdens(npcdensbw(y~x,data=d,bws=c(.5,.7),bwscaling=FALSE,bandwidth.compute=FALSE))
  a <- dnorm(d$x/.7); a <- a/sum(a)
  # Equal outer masses give zero slope. The Gaussian curvature bound at zero
  # then fixes the largest admissible total outer mass.
  total <- 1/(1+3*exp(-2))
  mass <- c(total/2,1-total,total/2)
  w <- rep(1,length(y))
  for (j in 1:3) {
    i <- y==j-2
    w[i] <- 1+(mass[j]-sum(a[i]))*a[i]/sum(a[i]^2)
  }
  sc <- npshape(model,x=0,at="grid",grid=0,constraint="log-concave",
               bounds=list(list(s=1,lower=0,upper=0)))
  expect_equal(unname(weights(sc)), w,tolerance=2e-7)
  expect_equal(sum(a*weights(sc)),1,tolerance=1e-11)
  expect_lte(sc$shape$log.search$upper-sc$shape$log.search$lower,sc$shape$log.search$tolerance)
})

test_that("a concentrated slice certifies a distant mode under both distances", {
  grid <- seq(10, 90, by = 10)
  bw <- npcdensbw(dist ~ speed, data = cars, bws = c(12.245, .768),
                  bwscaling = FALSE, bandwidth.compute = FALSE)
  fit <- npcdens(bw)
  mass <- dnorm(cars$speed - 20, sd = .768)
  mass <- mass / sum(mass)
  for (distance in c("weights", "fits")) {
    sc <- npshape(fit, x = 20, constraint = "unimodal", mode = 20,
                  at = "grid", grid = grid, distance = distance)
    for (z in list(sc, npshaperefine(sc, grid = 42))) {
      w <- weights(z)
      y <- z$shape$nodes$x
      level <- drop(dnorm(outer(y, cars$dist, "-"), sd = 12.245) %*% (mass * w))
      slack <- diff(level) * ifelse(tail(y, -1L) <= 20, 1, -1)
      expect_equal(sum(mass * w), 1, tolerance = 1e-12)
      expect_true(all(w >= 0))
      expect_equal(predict(z, eydat = y), level, tolerance = 1e-12)
      expect_gte(min(slack), -1.01 * z$shape$scale$relative * z$shape$scale$level)
      certificate <- z$shape$optimality
      expect_lte(certificate$upper - certificate$lower, certificate$tolerance)
    }
  }
})

test_that("dependent active bounds have the correct relation in multiplier units", {
  mass <- c(.25, .5, .25)
  M <- rbind(mass, c(1, 2, 3) * mass, diag(3L))
  design <- sweep(M[1:2, , drop = FALSE], 2L, mass, "/")
  face <- c(1L, 3L, 4L, 5L)
  relation <- .np_shape_slice_dependency(M, design, mass, face)
  expect_equal(as.double(relation), c(4, -1, -2), tolerance = 1e-13)
  expect_null(.np_shape_slice_dependency(M, design, mass, c(1L, 3L, 4L)))
})

test_that("conditional shape graphics preserve the response grid and statistical target", {
  dat <- data.frame(y=seq(-1,1,length.out=18), x=factor(rep(c("a","b","b"),6)))
  b <- npcdensbw(y ~ x, data=dat, bws=c(.45,.1), bwscaling=FALSE, bandwidth.compute=FALSE)
  fit <- npcdens(b)
  sc <- npshape(fit, lower=0)
  reference <- plot(sc, output="data")
  d <- plot(fit, shape=sc, output="data", xlim=c(-.4,.4),
            xlab=NULL, ylab=expression(f(y)), sub="", data.overlay=FALSE)
  p <- d$panels[[1L]]
  expect_identical(p$grid, reference$panels[[1L]]$grid)
  expect_identical(p$values, reference$panels[[1L]]$values)
  expect_identical(p$display$shape, reference$panels[[1L]]$display$shape)
  expect_identical(d$targets, reference$targets)
  expect_identical(p$display$style$xlab, "y")
  expect_identical(p$display$style$ylab, expression(f(y)))
  expect_identical(p$display$style$xlim, c(-.4,.4))
  expect_identical(p$display$style$main, "x = b")
  expect_identical(d$targets$label, "Conditional Density")
  expect_identical(p$display$graphics_defaults, list(xlab="y", ylab="Conditional Density", main="x = b"))
  expect_error(plot(sc, output="data", data.overlay=TRUE), "data.overlay")
})
