test_that("the concavity intersection computes coordinate extrema and recognizes empty sets", {
  cone <- .np_shape_concave_box
  edge <- cone(0:2, c(-2,-8,-2), c(2,-1,2))
  expect_equal(edge$lower, rep(-2,3))
  expect_equal(edge$upper, c(0,-1,0))
  expect_identical(cone(0:2,c(1,-2,1),c(2,0,2))$status, "empty")
  x <- c(-1, -.75, 0, .5, 1)
  affine <- -1 + 2*x
  expect_equal(cone(x,affine,affine), list(lower=affine,upper=affine,status="available"))
})

test_that("the concave level band retains ordinary inference and uses its own plot grid", {
  x <- rep(seq(-1,1,by=.25), each=8L)
  y <- 2 + .5*x - .04*x^2 + rep(c(-.3,.1,-.1,.4,.2,.12,-.18,.06),9L)
  fit <- npreg(npregbw(xdat=data.frame(x=x), ydat=y, bws=.22, regtype="ll", bandwidth.compute=FALSE))
  sc <- npshape(fit,"concave",at="grid",grid=unique(x))
  a <- plot(sc,band.target="constrained",neval=9L,B=99L,output="data")
  b <- plot(fit,shape=sc,band.target="constrained",errors="bootstrap",center="bias-corrected",
            band="simultaneous",neval=9L,B=99L,output="data")
  u <- plot(fit,errors="bootstrap",center="bias-corrected",band="simultaneous",neval=9L,B=99L,output="data")
  expect_false(any(c("errors","center","band") %in% a$request$supplied))
  expect_true(all(c("errors","center","band","band.target") %in% b$request$supplied))
  b$request$supplied <- a$request$supplied
  expect_identical(a,b)
  expect_identical(a$diagnostics$shape$band$unrestricted_intervals,u$panels[[1L]]$intervals)
  z <- as.data.frame(a)
  expect_true(all(z$lower>=as.data.frame(u)$lower-1e-12 & z$upper<=as.data.frame(u)$upper+1e-12))
  expect_true(all(is.finite(z$constrained_bias_corrected)))
  expect_identical(a$panels[[1L]]$display$shape$band_label, "95% simultaneous band for the concave mean")
  expect_error(plot(fit,band.target="constrained"),"requires a shape-constrained npreg")
  g <- plot(sc, band.target="constrained", errors="asymptotic", band="all",
            gradients=TRUE, gaussian.draws=199L, neval=9L, output="data")
  u <- plot(fit, errors="asymptotic", center="bias-corrected", band="all",
            gradients=TRUE, gaussian.draws=199L, neval=9L, output="data")
  expect_identical(g$diagnostics$shape$band$unrestricted_intervals, u$panels[[1L]]$intervals)
  for (scope in c("pointwise", "simultaneous", "bonferroni")) {
    observed <- as.data.frame(g, band=scope)
    ordinary <- as.data.frame(u, band=scope)
    expect_equal(observed$lower, if (scope == "pointwise") ordinary$lower else rev(cummax(rev(ordinary$lower))))
    expect_equal(observed$upper, if (scope == "pointwise") ordinary$upper else cummin(ordinary$upper))
  }
})
