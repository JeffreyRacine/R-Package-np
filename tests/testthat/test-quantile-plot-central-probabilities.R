test_that("local-constant CDF inversion honors its central probability range", {
  skip_on_cran()
  if (!spawn_mpi_slaves(1L)) skip("MPI unavailable")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  local <- options(np.messages=FALSE, np.plot.progress=FALSE)
  on.exit(options(local), add=TRUE)
  x <- seq(-1, 1, length.out=40L)
  d <- data.frame(x=x, y=sin(3*x) + .5*cos(29*x))
  fit <- function(order=2L, type="fixed") {
    h <- if (type=="fixed") c(.3, .4) else c(10, 12)
    bw <- npcdistbw(xdat=d["x"], ydat=d["y"], bws=h, bwtype=type,
                    bwscaling=FALSE, bandwidth.compute=FALSE, regtype="lc",
                    cxkertype="gaussian", cxkerorder=order)
    npqreg(bws=bw, txdat=d["x"], tydat=d["y"], tau=.5)
  }
  band <- function(f, tau) suppressWarnings(plot(f, tau=tau, center="bias-corrected",
    errors="bootstrap", interval="cdf-inversion", bootstrap="inid", band="simultaneous",
    B=39L, random.seed=395L, neval=3L, xtrim=.25, output="data"))
  f <- fit()
  two <- band(f, c(.4,.6))
  first <- as.data.frame(two, panel=1L, target=1L)
  alone <- as.data.frame(band(f,.4), panel=1L, target=1L)
  expect_identical(first$lower, alone$lower)
  expect_identical(first$upper, alone$upper)
  expect_true(all(first$lower <= first$upper))
  expect_error(band(f, c(.4,.751)), "central quantile")
  gnn <- fit(4L, "generalized_nn")
  mixed <- band(gnn, c(.25,.4,.57,.6,.75))
  value <- as.data.frame(mixed, panel=1L, target=3L)
  single <- as.data.frame(band(gnn,.57), panel=1L, target=1L)
  expect_identical(value$lower, single$lower)
  expect_identical(value$upper, single$upper)
  expect_error(band(gnn, c(.4,.61)), "central quantile")
})
