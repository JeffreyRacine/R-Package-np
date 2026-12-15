test_that("the local constant IV beta derivative uses the selected bandwidth", {
  x <- data.frame(z=seq(.03,.97,length.out=30L))
  e <- x[c(7L,17L,7L),,drop=FALSE]
  opts <- list(ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1)
  .np_iv_ad_local({
    row <- function(at,s) .np_iv_glp_stage(x,at,.11,0L,s,1L,opts,NULL,dense=TRUE)
    D <- row(e,1L)
    eps <- 1e-6
    fd <- (row(e+eps,0L)-row(e-eps,0L))/(2*eps)
    expect_lt(max(abs(D-fd)),1e-8)
    expect_lt(max(abs(rowSums(D))),1e-12)
  })
})

test_that("fixed IV kernel bounds preserve shared vectors and map different supports", {
  z <- data.frame(z=0, x=-1)
  w <- data.frame(w=2, x=-1)
  select <- function(lo,hi) .np_iv_bound_map(
    list(ckerbound="fixed",ckerlb=lo,ckerub=hi),z,w)
  expect_null(select(0,1))
  expect_null(select(c(a=1,b=0),c(a=2,b=1)))
  map <- select(c(w=2,x=-2,z=0),c(z=1,w=4,x=-1))
  expect_identical(map$z,list(ckerlb=c(0,-2),ckerub=c(1,-1)))
  expect_identical(map$w,list(ckerlb=c(2,-2),ckerub=c(4,-1)))
  expect_error(select(c(z=0,z=2,x=-2),1),"Name each continuous")
  expect_error(select(c(z=0,y=2,x=-2),1),"Name each continuous")
  stage <- .np_iv_bound_calibration(list,"xdat",map,names(z),names(w))
  expect_identical(stage(xdat=z)$ckerlb,c(0,-2))
  expect_identical(stage(xdat=w)$ckerlb,c(2,-2))
  expect_error(stage(xdat=data.frame(v=2)),"Unrecognized IV")
})

test_that("exhausted IV searches widen only automatic continuous starts", {
  calls <- list()
  penalty <- sqrt(.Machine$double.xmax)
  objective <- function(par) {
    calls[[length(calls)+1L]] <<- par
    if (par[1L] < 1) penalty else sum((par-c(1.1,.2))^2)
  }
  recover <- function(user=FALSE, attempts=8L)
    .np_iv_recover_bw(c(.25,.2),c(TRUE,FALSE),user,objective,attempts,
                      penalty,"Nelder-Mead",list(),"test")
  expect_error(recover(TRUE),"supplied start")
  expect_error(recover(attempts=0L),"No wider")
  expect_length(calls,0L)
  fit <- recover()
  expect_identical(calls[1:2],list(c(.5,.2),c(1,.2)))
  expect_equal(fit$feasible,c(1,.2))
  expect_lte(fit$criterion,objective(fit$feasible))
  calls <- list()
  expect_error(recover(attempts=1L),"no valid objective")
  expect_length(calls,1L)
})

test_that("fixed IV reverse weights center the requested integrated kernel", {
  z <- seq(-1,1,length.out=24L)
  at <- z[c(2L,10L,2L)]
  opts <- list(ckertype="epanechnikov",ckerorder=2L)
  .np_iv_ad_local({
    prior <- .np_iv_ad_marginal(z,at,.31,opts)
    now <- .np_iv_ad_marginal(z,at,.31,opts,center.kernel=TRUE)
    A <- prior$rows(1:3)
    B <- now$rows(1:3)
    expect_gt(max(abs(rowSums(A))),1e-4)
    expect_lt(max(abs(rowSums(B))),1e-12)
    expect_equal(B,A-rowMeans(A),tolerance=1e-10)
    expect_lt(max(abs(now$panel(1:4)(rep(1,length(z))))),1e-12)
    for (k in list(list(ckertype="gaussian",ckerorder=4L),
                   list(ckertype="uniform"),
                   list(ckertype="beta",ckerbound="fixed",ckerlb=-1.1,ckerub=1.1))) {
      h <- .np_iv_ad_marginal(z,at,.31,k,center.kernel=TRUE)
      expect_lt(max(abs(rowSums(h$rows(1:3)))),1e-12)
      expect_lt(max(abs(h$panel(1:4)(rep(1,length(z))))),1e-12)
    }
  })
})

test_that("a concentrated IV polynomial row keeps the original support and ties", {
  z <- c(0,1,-1,0,0,2)
  x <- c(0,0,0,1,1,2)
  X <- cbind(1,z,z^2,x)
  a <- c(1,1e-4,1e-18,1e-26,2e-26,0)
  h <- .np_iv_local_weighted_qr(X,a)
  expect_equal(h$target(c(0,0,0,1)),c(-1,0,0,1/3,2/3,0),tolerance=1e-10)
  expect_equal(h$target(c(0,0,2,0)),c(-2,1,1,0,0,0),tolerance=1e-10)
  expect_equal(h$row(4L),h$row(5L),tolerance=1e-10)
  v <- seq_along(x)
  expect_equal(h$residual(v,v),c(0,0,0,-2/3,1/3,0),tolerance=1e-10)
  expect_error(.np_iv_local_weighted_qr(cbind(X,z),a),"resolved|deficient")
  expect_error(.np_iv_local_weighted_qr(X,-a),"signed")
})

test_that("IV polynomial effects reproduce the requested space", {
  i <- seq_len(36L)
  x <- data.frame(z=sin(i*.7),r=cos(i*1.9))
  e <- x[c(5L,12L,4L),]
  expect_identical(.np_iv_degree_map(c(z=2,w=1),x$z,x$r,NULL)$w,1L)
  expect_error(.np_iv_check_terms(c(2L,2L),"tensor",8L),"rank")
  expect_equal(.np_iv_check_terms(c(2L,2L),"additive",8L),5)
  for (b in c("glp","tensor","additive")) for (bern in c(TRUE,FALSE)) {
    opts <- list(basis=b,bernstein.basis=bern)
    monomial <- function(x) with(x,cbind(1,z,z^2,r,z*r,z^2*r))
    X <- monomial(x)
    D <- with(e,cbind(0,1,2*z,0,r,2*z*r))
    active <- seq_len(switch(b,glp=5L,tensor=6L,additive=4L))
    for (j in 0:1) {
      H <- .np_iv_ad_local(.np_iv_glp_stage(x,e,c(.8,.6),c(2L,1L),j,1L,opts,
                                            NULL,dense=TRUE))
      E <- if (j) D else monomial(e)
      expect_equal(unname(H%*%X[,active]),unname(E[,active]),tolerance=1e-9)
      if (!j && length(active)<6L)
        expect_gt(max(abs(H%*%X[,6L]-E[,6L])),1e-4)
    }
  }
})

test_that("direct IV differences share an anchored conditional surface", {
  skip_on_cran()
  i <- seq_len(60L)
  d <- data.frame(y=cos(.5*i)+i%%7, z=ordered(i%%3), w=factor(i%%5),x=factor(i%%2))
  for (solver in c("landweber-fridman","tikhonov")) {
    fit <- npregivderiv(y~z|w|x, data=d, method=solver, nmulti=1L, se=TRUE)
    bw <- npregivderivbw(fit)
    for (h in split(i,d$x)) {
      at <- h[match(levels(d$z),d$z[h])]
      expect_equal(mean(fit$phi[h]),mean(d$y[h]),tolerance=1e-10)
      expect_equal(fit$phi.prime[at[-1L]],diff(fit$phi[at]),tolerance=1e-10)
      expect_equal(fit$phi.prime.se[at[1]],fit$phi.prime.se[at[2]])
    }
    j <- c(1L,6L,6L,12L)
    op <- npregivderivhat(bw,zeval=d[j,"z",drop=FALSE],xeval=d[j,"x",drop=FALSE],
                          output="operator")
    expect_null(dim(op$offset()))
    expect_equal(drop(op$apply(d$y))+op$offset(),fit$phi.prime[j],tolerance=1e-9)
    expect_equal(sum(op$apply(d$y)*j),sum(d$y*op$transpose(j)),tolerance=1e-9)
  }
})

test_that("a constant X preserves the scalar direct inverse", {
  skip_on_cran()
  w <- seq(-1,1,length.out=28L)
  z <- .7*w+.23*sin(seq_along(w))
  y <- cos(1.4*z)+.2*sin(seq_along(w))
  x <- factor(rep("A",length(y)),levels=c("A","B"))
  f <- npregivderiv(y,z,w,nmulti=1L,se=TRUE)
  g <- npregivderiv(y,z,w,x=x,nmulti=1L,se=TRUE)
  expect_equal(f$phi,g$phi,tolerance=1e-9)
  expect_equal(f$phi.prime.se,g$phi.prime.se,tolerance=1e-9)
  expect_identical(f$selection,npregivderivbw(g)$selection$strata[[1L]])
  expect_error(npregivderivhat(g,zeval=z[1L],xeval=factor('B',levels=levels(x))),"xeval|factor|structural|profile")
})
