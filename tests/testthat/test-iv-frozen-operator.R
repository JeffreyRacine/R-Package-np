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
    npregiv(sin(z),z,w,bw=b,method="Tikhonov",regtype="ll",return.weights.phi=TRUE),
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
