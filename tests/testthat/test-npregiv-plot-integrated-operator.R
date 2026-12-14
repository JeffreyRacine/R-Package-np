test_that("off-grid direct IV level weights integrate training slopes and preserve the adjoint", {
  ns <- asNamespace(if ("npRmpi" %in% loadedNamespaces()) "npRmpi" else "np")
  set.seed(5291)
  n <- 32L
  z <- sample(rep(seq(-1.5, 1.5, length.out=16L), each=2L))
  w <- .8*z + rnorm(n, sd=.25)
  y <- cos(z) + rnorm(n, sd=.12)
  at <- c(.47, min(z)-.2, z[7], .47, max(z)+.32, -.61, max(z))
  bw <- function(x) npregbw(xdat=data.frame(x), ydat=y, bws=.6,
                            regtype="ll", bandwidth.compute=FALSE)
  path <- list(E.y.w=bw(w), E.y.z=bw(z), residual.w=bw(w), marginal=.6, num.iterations=2L)
  # A separate quadrature oracle integrates the interpolant directly from
  # the smallest knot. Repeated training coordinates keep their multiplicity.
  integral <- function(sl, grid) {
    sel <- order(z)[!duplicated(sort(z))]
    x <- z[sel]
    v <- sl[sel]
    primitive <- function(s) {
      breaks <- sort(unique(c(min(x), x[x>min(x) & x<s], s)))
      if (length(breaks)<2L) return(0)
      ev <- approx(x, v, xout=breaks, rule=2)$y
      sign(s-min(x))*sum(diff(breaks)*(head(ev,-1L)+tail(ev,-1L))/2)
    }
    vapply(grid,primitive,0) - mean(vapply(z,primitive,0))
  }
  Y <- cbind(y, sin(1.5*z)+.2*w, rep(1,n))
  V <- matrix(rnorm(length(at)*3L),length(at))
  run <- function() for (fixed in c(FALSE,TRUE)) {
    start <- if(fixed) sin(z) else NULL
    fit <- ns$.np_iv_original_direct(y,z,w,regtype="ll",starting.values=start,.iv.path=path)
    H <- npregivderivhat(fit, zeval=at, s=0L, output="operator")
    M <- npregivderivhat(fit, zeval=at, s=0L, output="matrix")
    expect_equal(H$apply(Y), M %*% Y, tolerance=1e-9)
    expect_equal(H$transpose(V), crossprod(M,V), tolerance=1e-9)
    expect_equal(sum(H$apply(Y)*V),sum(Y*H$transpose(V)),tolerance=1e-9)
    expect_equal(npregivderivhat(fit,zeval=at,s=0L,y=y,output="constraint"),t(M)*y,tolerance=1e-9)
    reference <- vapply(seq_len(ncol(Y)),function(j) {
      fresh <- npregivderiv(bws=npregivderivbw(fit),y=Y[,j])
      integral(fresh$phi.prime,at) + mean(Y[,j])
    },numeric(length(at)))
    expect_equal(unname(sweep(H$apply(Y),1L,H$offset(),"+")),unname(reference),tolerance=1e-8)
    expect_equal(drop(H$apply(y))+H$offset(), integral(fit$phi.prime,at)+mean(y), tolerance=1e-8)
    at.one <- .47
    cap <- integral(fit$phi.prime, at.one) + mean(y) - .02
    shp <- npshape(fit, at="grid", grid=at.one, target="level", upper=cap)
    literal <- integral(shp$fit$phi.prime, at.one) + mean(shp$weights * y)
    expect_equal(unname(shp$values), unname(literal), tolerance=1e-8)
    expect_equal(as.numeric(shp$values), as.numeric(cap), tolerance=1e-7)
    expect_equal(sum(shp$weights), n, tolerance=1e-9)
    expect_equal(as.numeric(plot(shp, output="data")$panels[[1]]$values$estimate),
                 as.numeric(cap), tolerance=1e-7)
    if (fixed)
      expect_error(npshape(fit, at="grid", grid=at.one, target="derivative", upper=1),
                   "fixed starting slopes")
    expect_equal(npregivderivhat(fit, zeval=z, s=0L, y=y, output="apply"),
                 npregivderivhat(fit, s=0L, y=y, output="apply"), tolerance=1e-8)
  }
  if(identical(getNamespaceName(ns),"npRmpi")) ns$.np_plot_with_local_compiled_eval(run()) else run()
})

test_that("direct level quadrature preserves multiplicities, grid order and singleton grids", {
  ns <- asNamespace(if ("npRmpi" %in% loadedNamespaces()) "npRmpi" else "np")
  z <- c(3, 0, 1, 1, 0)
  slopes <- matrix(c(-1, 1, 3, 3, 1))
  grid <- c(4, .5, 1, -1, .5, 2)
  full <- ns$.np_iv_grid_integrator(z, grid)
  expected <- c(3.4, 1.15, 2.4, -.6, 1.15, 4.4)
  expect_equal(drop(full(slopes)) + 2, expected)
  one <- ns$.np_iv_grid_integrator(z, .5)
  expect_equal(one(slopes) + 2, matrix(1.15))
  weights <- matrix(c(1, 2, 0, -1, 3, 1))
  expect_equal(sum(full(weights, transpose=TRUE) * slopes), 2.15)
  expect_equal(sum(one(matrix(3), transpose=TRUE) * slopes), 3*(1.15-2))
  slopes[4, 1] <- 5
  expect_error(full(slopes), "conflicting quadrature ordinates")
  expect_error(ns$.np_iv_grid_integrator(z, Inf), "finite evaluation")
  expect_error(ns$.np_iv_grid_integrator(rep(1, 4), 2), "distinct training")
})
