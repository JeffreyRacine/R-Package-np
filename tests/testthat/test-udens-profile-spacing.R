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

test_that("beta factor-profile SD bands retain the raw joint maximum", {
  i <- seq_len(120L)
  d <- data.frame(u=plogis(sin(i)), g=factor(i %% 3L), v=plogis(cos(i/3)))
  b <- npudensbw(dat=d, bws=c(.14,.22,.16), ckertype="beta",
                 ckerbound="fixed", ckerlb=c(0,0), ckerub=c(1,1),
                 bandwidth.compute=FALSE)
  g <- d[c(3L,18L,43L,76L,115L),,drop=FALSE]
  for (law in c("symmetric-sd","asymmetric-sd")) {
    s <- .np_udens_plot_prepare(np_udens_bias_control("pilot-range"),b,d,
                                "bias-corrected","bootstrap","inid","all",law)
    at <- function(k) .np_udens_profile_donor(s$kernels[[k]],d,g,rep("normal",3L))
    signed <- 2*at(2L)-at(1L)
    mu <- rowMeans(signed)
    pilot <- rowMeans(2*at(3L)-at(2L))
    boots <- .np_with_seed(761L,rmultinom(199L,nrow(d),rep(1/nrow(d),nrow(d))))
    critical <- unname(quantile(apply(abs((signed-mu)%*%boots/nrow(d)),2L,max),.95,type=1))
    out <- .np_with_seed(761L,.np_udens_profile_inference(s,g,.05,199L,
                                      c("pointwise","simultaneous","bonferroni")))
    sci <- out$bands$simultaneous[,,1L]
    expect_true(all(sci[,1L]<=pmin(mu,pilot)-critical+1e-12))
    expect_true(all(sci[,2L]>=pmax(mu,pilot)+critical-1e-12))
    expect_match(out$settings$endpoint.construction,"joint raw and standardized")
  }
})

test_that("a Gaussian factor profile uses deterministic pointwise intervals", {
  i <- seq_len(120L)
  d <- data.frame(g=ordered(i %% 3L), u=sin(i/5), v=cos(i/7))
  b <- npudensbw(dat=d, bws=c(.22,.32,.36), bandwidth.compute=FALSE)
  s <- .np_udens_plot_prepare(np_udens_bias_control("pilot-range"),b,d,
                              "bias-corrected","asymptotic",NULL,"pointwise")
  grid <- d[c(14L,39L,67L,82L),,drop=FALSE]
  one <- .np_udens_profile_inference(s,grid,.05,99L,"pointwise")
  other <- .np_udens_profile_inference(s,grid,.05,199L,"pointwise")
  expect_identical(one$bands,other$bands)
  expect_identical(one$settings$draws,0L)
  for (draws in c(99L,199L)) {
    both <- .np_with_seed(763L,.np_udens_profile_inference(s,grid,.05,draws,
                                                c("pointwise","simultaneous")))
    expect_identical(both$bands$pointwise,one$bands$pointwise)
    expect_identical(both$settings$draws,draws)
  }
})
