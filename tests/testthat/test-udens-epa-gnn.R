test_that("the compact tilt intercept matches its density integral and first moment", {
  slopes <- c(0,.19,.75,1.3,4,12)
  mass <- vapply(slopes,function(s) integrate(function(u) .75*(1-u^2)*exp(s*u),-1,1)$value,0)
  moment <- vapply(slopes,function(s) integrate(function(u) .75*u*(1-u^2)*exp(s*u),-1,1)$value,0)/mass
  expect_equal(.np_udens_epa_intercept(moment,rep(1,length(slopes))),1/mass,tolerance=2e-12)
  expect_equal(.np_udens_epa_intercept(-moment,rep(1,length(slopes))),1/mass,tolerance=2e-12)
  expect_error(.np_udens_epa_intercept(1,1),"finite interior")
})

test_that("a count-weighted compact window retains literal data and its strict face", {
  x <- c(-1.9,-1.1,-.48,-.2,.25,.6,1.14,1.9);counts<-c(1L,0L,2L,1L,1L,2L,0L,1L)
  plan <- list(sorted=x,order=seq_along(x),rank=4L,grid=c(-1,.3,.8))
  a <- .np_udens_epa_gnn_moments(plan,counts)
  xx <- rep(x,counts)
  for (i in seq_along(plan$grid)) {
    t <- plan$grid[i];rr <- sort(abs(xx-t))[4L]
    u <- (xx-t)/rr/sqrt(5);k <- .75/sqrt(5)*pmax(0,1-u*u)
    expect_equal(a[i,],c(weighted.mean(u,k),mean(k)/rr),ignore_attr=TRUE,tolerance=2e-13)
  }
  plan$grid <- x[1];expect_error(.np_udens_epa_gnn_moments(plan,c(4,1,0,1,1,0,0,1)),"positive physical radii")
})

