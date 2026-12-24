test_that("IV tuning retains row order, evaluates the response once and freezes the fit", {
  w <- seq(-1,1,length.out=24L)
  z <- w + .21*sin(seq_along(w))
  y <- setNames(cos(z),paste0("r",seq_along(w)))
  b <- list(bw.E.y.w=.5,bw.E.y.z=.45,bw.resid.w=matrix(.4),
            bw.resid.fitted.w.z=matrix(.6),norm.index=1L)
  count <- 0L
  response <- function() {count <<- count+1L; y}
  s <- npregivbw(response(),z=z,w=w,bw=b,regtype="ll",starting.values=sin(z))
  expect_identical(count,1L)
  expect_error(npregiv(y=rev(y),bws=s),"row order")
  grid <- z[c(4,9,4)]
  op <- npregivhat(s,grid,output="operator")
  direct <- function(v) as.numeric(npregiv(y=v,bws=s,zeval=grid)$phi.eval)
  delta <- sin(w)
  H <- npregivhat(s,grid)
  expect_equal(drop(op$apply(delta)),direct(y+delta)-direct(y),tolerance=1e-9)
  expect_equal(drop(op$apply(y))+op$offset(),direct(y),tolerance=1e-9)
  expect_equal(drop(op$transpose(c(1,2,-1))),drop(crossprod(H,c(1,2,-1))),tolerance=1e-9)
  expect_equal(npregivhat(s,grid,y=y,output="constraint"),t(H)*as.numeric(y))
  d <- data.frame(y=unname(y),z,w)
  d$y[2] <- NA
  s <- npregivbw(y~z|w,data=d,subset=z>-.5,na.action=na.exclude,bw=b,regtype="ll")
  s <- unserialize(serialize(s,NULL)); rm(d)
  expect_identical(environment(s$metadata$formula),baseenv())
  expect_equal(as.numeric(npregivhat(s,y=s$response,output="apply")),as.numeric(npregiv(s)$phi),
               tolerance=1e-9)
})

test_that("singular instrument support distinguishes a fit from reliable response weights", {
  z <- seq(-1,1,length.out=24)
  w <- rep(c(-.4,.4),12)
  b <- list(bw.E.y.w=.5,bw.E.y.z=.45,bw.resid.w=matrix(.4),
            bw.resid.fitted.w.z=matrix(.6),norm.index=1L)
  fit <- npregiv(cos(z),z,w,bw=b,regtype="lp",degree=2L)
  expect_error(npregivhat(fit),"numerically unresolved")
  expect_warning(npregiv(cos(z),z,w,bw=b,regtype="lp",degree=2L,
                         return.weights.phi=TRUE),"historical IV weight fields")
})

test_that("a categorical-only instrument stage contributes a mean without continuous partials", {
  z <- seq(-1,1,length.out=21L)
  w <- ordered(rep(1:3,7))
  b <- list(bw.E.y.w=.3,bw.E.E.y.w.z=.55,bw.E.phi.w=.35,
            bw.E.E.phi.w.z=.45,alpha=.05,alpha.iter=.05)
  warnings <- character()
  f <- withCallingHandlers(
    npregiv(sin(z),z,w,bw=b,method="tikhonov",regtype="ll",return.weights.phi=TRUE),
    warning=function(e) {warnings <<- c(warnings,conditionMessage(e)); invokeRestart("muffleWarning")})
  expect_false(any(grepl("zero-extent",warnings)))
  expect_equal(drop(f$phi.weights %*% sin(z)),as.numeric(f$phi),tolerance=1e-9)
})

test_that("streamed IV levels and adjoint integral preserve response-column order", {
  z <- seq(-1,1,length.out=28)
  x <- data.frame(z, group=ordered(rep(1:2,14)))
  grid <- x[c(8L,4L,8L),,drop=FALSE]
  U <- cbind(cos(z), z^2, sin(3*z))
  cache <- new.env(parent=emptyenv())
  cache$remaining <- 0
  stage <- .np_iv_glp_stage(x,grid,c(.45,.2),2L,0L,1L,list(),cache)
  H <- .np_iv_glp_stage(x,grid,c(.45,.2),2L,0L,1L,list(),NULL,dense=TRUE)
  expect_equal(stage(U),H %*% U,tolerance=1e-11)
  expect_equal(stage(diag(3),TRUE),t(H),tolerance=1e-11)
  at <- grid["z"]
  stage <- .np_iv_deriv_adjoint(x["z"],at,.55,list(),cache)
  D <- outer(at$z,z,"-")/.55
  F <- rowMeans(pnorm(D))
  density <- rowMeans(dnorm(D))/.55
  J <- (F-pnorm(D))/(length(z)*density)
  expect_equal(stage(U),J %*% U,tolerance=1e-8)
})

test_that("IV structural slices and constraint displays identify their evaluation sites", {
  z <- seq(-1, 1, length.out = 28L)
  w <- z + .21 * sin(seq_along(z))
  x <- cos(3*z)
  y <- sin(z) + .1*cos(4*w)
  bw <- function(d) list(bw.E.y.w = rep(.5, d), bw.E.y.z = rep(.45, d),
    bw.resid.w = matrix(.4, 1, d), bw.resid.fitted.w.z = matrix(.6, 1, d),
    norm.index = 1L)
  f <- npregiv(y ~ z | w | x, data = data.frame(y,z,w,x), bw = bw(2L), regtype = "ll")
  s <- plot(f, gradients = TRUE, plot.vars = "z", neval = 11L, output = "data")
  p <- s$panels[[1L]]
  expected <- npregiv(y = y, bws = npregivbw(f), zeval = p$grid[[1L]],
                      xeval = rep(median(x), 11L))
  expect_equal(p$values$estimate, as.numeric(expected$phi.deriv.eval.1[,1L]), tolerance = 1e-9)
  expect_equal(as.numeric(s$request$conditioning$x), median(x))
  f <- npregiv(y,z,w, bw = bw(1L), regtype = "ll")
  shape <- npshape(f, at = "grid", grid = c(-.6, .1, .8), target = "derivative", upper = 20)
  panel <- plot(shape, output = "data")$panels[[1L]]
  expect_identical(panel$grid[[1L]], shape$nodes)
  expect_equal(panel$values$estimate, shape$values)
  expect_true(panel$display$iv_constraint$enforced)
  expect_equal(residuals(shape), as.numeric(f$y) - as.numeric(shape$fit$phi))
})

test_that("direct IV forward and reverse stages use the same fitted projection", {
  z <- seq(-1, 1, length.out = 31L)
  x <- data.frame(z)
  at <- x[c(8L, 4L, 8L, 25L), , drop = FALSE]
  y <- cbind(z, sin(3*z))
  bw <- npregbw(xdat = x, ydat = y[,1L], bws = .35,
                bandwidth.compute = FALSE, regtype = "lp", degree = 2L)
  cache <- new.env(parent = emptyenv())
  cache$remaining <- 0
  for (deriv in list(NULL, 1L)) {
    H <- as.matrix(npreghat(bw, txdat = x, exdat = at, s = deriv))
    op <- .np_iv_reg_stage(bw, x, at, deriv, cache)
    expect_equal(unname(op(y)), unname(H %*% y), tolerance = 1e-10)
    expect_equal(unname(op(diag(4L), TRUE)), unname(t(matrix(H, 4L))), tolerance = 1e-10)
  }
})

test_that("frozen LC slope rows preserve kernel units without selecting bandwidths", {
  z <- seq(-1, 1, length.out = 36L)
  x <- data.frame(z, group = ordered(rep(1:3, 12L)))
  at <- x[c(3L, 19L, 7L, 3L), , drop = FALSE]
  h <- c(.4, .23)
  for (scaled in c(FALSE, TRUE)) {
    bw <- npregbw(xdat = x, ydat = sin(z), bws = h, bandwidth.compute = FALSE,
                  regtype = "lc", bwscaling = scaled, ukertype = "liracine")
    expected <- npreghat(bw, txdat = x, exdat = at, s = 1L)
    H <- .np_iv_glp_stage(x, at, h, 0L, 1L, 1L, list(bwscaling = scaled),
                          NULL, dense = TRUE)
    expect_equal(as.numeric(H), as.numeric(expected), tolerance = 1e-11)
  }
})

test_that("an isolated donor has the same IV weight on each evaluation grid", {
  z <- c(seq(-1, .35, length.out = 59L), 1)
  x <- data.frame(z)
  rows <- function(grid) {
    .np_iv_glp_stage(x, data.frame(z = grid), .1, 1L, 0L, 1L,
                     list(ckertype = "epanechnikov"), NULL, dense = TRUE)[1L, ]
  }
  expect_equal(rows(.9), rows(c(.9, rep(0, 59L))), tolerance = 1e-10)
})

test_that("a selected scalar IV first stage preserves level, slope and adjoint near an isolated donor", {
  # A skewed instrument realization and fixed CV bandwidth from a public fit.
  set.seed(87600000L + 15L * 200L + 5L * 20L + 5L)
  w <- (rgamma(200L, 3) - 3) / sqrt(3)
  x <- data.frame(w)
  j <- which.max(w)
  q <- w[j]
  h <- .5752139
  y <- cbind(1, w, sin(w) + w / 8)
  kernel <- dnorm((w - q) / h)
  dx <- w - q
  # This reference solves the square-root weighted least-squares problem by
  # QR in locally scaled coordinates, without forming normal equations.
  scale <- sqrt(sum(kernel * dx^2) / sum(kernel))
  design <- cbind(1, dx / scale)
  reference <- qr.coef(qr(sqrt(kernel) * design), sqrt(kernel) * y)
  reference[2L, ] <- reference[2L, ] / scale
  expect_gt(max(kernel) / sum(kernel), 1 - 1e-10)
  zero <- new.env(parent = emptyenv())
  zero$remaining <- 0
  for (order in 0:1) {
    mk <- function(grid, dense = FALSE) {
      .np_iv_glp_stage(x, grid, h, 1L, order, 1L, list(), zero, dense)
    }
    row <- mk(x[j, , drop = FALSE], TRUE)
    expect_equal(as.numeric(row %*% y), as.numeric(reference[order + 1L, ]), tolerance = 1e-9)
    dense <- mk(x, TRUE)
    apply <- mk(x)
    probe <- cbind(sin(w), exp(-w^2))
    expect_equal(unname(apply(y)), unname(dense %*% y), tolerance = 1e-9)
    expect_equal(unname(apply(probe, TRUE)), unname(crossprod(dense, probe)), tolerance = 1e-9)
  }
})

test_that("stable scalar IV weights respect units, ties, and support", {
  x <- c(-1, 0, 0, 2)
  kernel <- c(2^-42, 1, 1, 2^-44)
  at <- .25
  w <- .np_iv_glp_centered_row(x, at, kernel)
  expect_equal(c(sum(w$level), sum(w$slope), sum(w$level*x), sum(w$slope*x)),
               c(1, 0, at, 1), tolerance = 1e-13)
  p <- c(3, 1, 4, 2)
  v <- .np_iv_glp_centered_row(4096 + 4*x[p], 4096 + 4*at, kernel[p])
  expect_equal(v$level, w$level[p], tolerance = 1e-13)
  expect_equal(v$slope, w$slope[p]/4, tolerance = 1e-13)
  expect_null(.np_iv_glp_centered_row(x, at, c(0, 1, 0, 0)))
  expect_null(.np_iv_glp_centered_row(x, at, c(1, -1, 1, 0)))
  expect_null(.np_iv_glp_centered_row(x, at, c(.Machine$double.xmin/4, 1, 0, 0)))
})

test_that("categorical Tikhonov fits retain levels and their response operator", {
  d <- data.frame(y = cos(seq_len(32L)) + rep(c(.2, .7), 16L),
                  z = factor(rep(c("a", "b", "a", "b"), 8L)),
                  w = factor(rep(c("v", "u", "u", "u", "v", "u", "v", "v"), 4L)))
  h <- list(bw.E.y.w=.2,bw.E.E.y.w.z=.14,bw.E.phi.w=.18,
            bw.E.E.phi.w.z=.12,alpha=.06,alpha.iter=.06)
  for (ord in c(FALSE, TRUE)) {
    d$z <- factor(d$z, ordered=ord)
    q <- d[c(2L,1L,2L),"z",drop=FALSE]
    f <- npregiv(y~z|w,data=d,method="tikhonov",regtype="lc",bw=h)
    b <- npregivbw(f)
    g <- npregiv(b, zeval=q)
    H <- npregivhat(b, zeval=q)
    expect_equal(drop(H %*% d$y), as.numeric(g$phi.eval), tolerance=1e-8)
    expect_equal(as.numeric(g$phi.eval), as.numeric(f$phi[c(2L,1L,2L)]), tolerance=1e-8)
    expect_null(f$phi.deriv.1)
    expect_null(g$phi.deriv.eval.1)
    expect_error(gradients(f), "not available")
    expect_error(npregivhat(f, s=1L), "derivative|order")
    expect_error(npregiv(d$y,d$z,d$w,method="tikhonov",regtype="lc",bw=h,
                         return.weights.phi=TRUE,return.weights.phi.deriv.1=TRUE),
                 "continuous structural")
    op <- npregivhat(b, zeval=q, output="operator")
    expect_equal(drop(op$transpose(c(-1,2,1))), drop(crossprod(H,c(-1,2,1))), tolerance=1e-8)
    out <- plot(f,plot.vars="z",output="data")
    expect_equal(sort(out$panels[[1L]]$values$estimate),
                 sort(as.numeric(f$phi[match(levels(d$z),d$z)])), tolerance=1e-8)
  }
})

test_that("frozen categorical Tikhonov level hats preserve the observation-level map", {
  old <- options(np.categorical.compress=TRUE)
  on.exit(options(old), add=TRUE)
  n <- 270L
  i <- seq_len(n)
  w <- ordered(rep(c(2, 2, 2, 7, 11), length.out=n))
  z <- factor(rep(c("x", "y", "y", "z", "y", "x", "z"), length.out=n))
  h <- list(bw.E.y.w=.12, bw.E.E.y.w.z=.14, bw.E.phi.w=.18,
            bw.E.E.phi.w.z=.16, alpha=.08, alpha.iter=.08)
  tuning <- npregivbw(cos(i), z=z, w=w, method="tikhonov", regtype="lc", bw=h)
  e <- data.frame(z=z[c(1, 2, 1, 2)])
  rhs <- cbind(first=sin(i), second=cos(i))
  direction <- cbind(first=c(-1, 2, 3, 1), second=c(1, 1, 0, -1))
  op <- npregivhat(tuning, zeval=e, output="operator")
  forward <- op$apply(rhs)
  reverse <- op$transpose(direction)
  expect_equal(unname(crossprod(forward, direction)), unname(crossprod(rhs, reverse)), tolerance=1e-10)
  expect_equal(drop(op$apply(rep(1, n))), rep(1/(1 + h$alpha.iter), nrow(e)),
               tolerance=1e-10)
  options(np.categorical.compress=FALSE)
  dense <- npregivhat(tuning, zeval=e, output="operator")
  expect_equal(forward, dense$apply(rhs), tolerance=1e-10)
  expect_equal(reverse, dense$transpose(direction), tolerance=1e-10)
})
