test_that("joint density profile windows preserve physical units and coordinate order", {
  x <- seq_len(80L)/7
  f <- ordered(rep(1:4, each=20L))
  d <- data.frame(x=x,z=f)
  window <- function(d, g) {
    b <- npudensbw(dat=d,bws=ifelse(vapply(d,is.numeric,TRUE),.27,.18),bandwidth.compute=FALSE)
    s <- .np_udens_plot_prepare(np_udens_bias_control("pilot-range"),b,d,"bias-corrected",
      "bootstrap","inid","all","pairs-percentile")
    expect_identical(s$plot.control.version,3L)
    .np_udens_profile_window(s,g,.05)
  }
  g <- d[c(7L,32L,59L,70L),,drop=FALSE]
  original <- window(d,g)
  expect_true(all(is.finite(original) & original>0))
  expect_true(all(original[,1L]<original[,2L]))
  expect_equal(window(d[2:1],g[2:1]),original,tolerance=1e-12)
  d$x <- 11 + 3*d$x
  g$x <- 11 + 3*g$x
  expect_equal(window(d,g),original/3,tolerance=1e-12)
  bad <- d
  bad$z <- ordered(c(rep(1L,79L),2L))
  expect_error(window(bad,bad[1,,drop=FALSE]),"six observations")
  d$z <- as.factor(as.character(d$z))
  b <- npudensbw(dat=d,bws=c(.27, .749),bandwidth.compute=FALSE)
  pooled <- .np_udens_plot_prepare(np_udens_bias_control("pilot-range"),b,d,
    "bias-corrected","bootstrap","inid","all","pairs-percentile")
  expect_true(pooled$profile.density)
})

test_that("joint percentile density uses the physical rectangle in each factor level", {
  u <- seq_len(90L)/23
  d <- data.frame(u=u, g=ordered(rep(1:3,30)), v=sin(u*2.5))
  evaluate <- function(d, g, interval="pairs-percentile") {
    b <- npudensbw(dat=d,bws=ifelse(vapply(d,is.numeric,logical(1)),.31,.16),
                   bandwidth.compute=FALSE)
    state <- .np_udens_plot_prepare(np_udens_bias_control("pilot-range"),b,d,
      "bias-corrected","bootstrap","inid","all",interval)
    .np_udens_profile_window(state,g,.05)
  }
  g <- d[c(16L,38L,74L),,drop=FALSE]
  ref <- evaluate(d,g)
  expect_true(all(is.finite(ref)) && all(ref[,1L]<ref[,2L]))
  expect_equal(evaluate(d[c(2L,3L,1L)],g[c(2L,3L,1L)]),ref,tolerance=1e-12)
  d$v <- 4+3*d$v; g$v <- 4+3*g$v
  expect_equal(evaluate(d,g),ref/3,tolerance=1e-12)
  for (calibration in c("symmetric-sd", "asymmetric-sd"))
    expect_equal(evaluate(d, g, calibration), ref / 3, tolerance = 1e-12)
  expect_error(evaluate(d, g, "tail-envelope"), "pilot-range")
})
