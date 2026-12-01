test_that("CDF inversion keeps strict lower brackets, weak upper brackets and known support", {
  y <- seq(0, 1, by=.25)
  mu <- cbind(y, y)
  lo <- mu - .1
  hi <- mu + .2
  hi[, 2L] <- 1
  lo[, 2L] <- 0
  ans <- .np_plot_quantile_parent_rows(y, mu, lo, hi, .45, c(-Inf, Inf))
  expect_equal(unname(ans[,1]), c(.45, .75-.45, .45))
  expect_identical(unname(ans[1:2,2]), c(Inf,Inf))
  bounded <- .np_plot_quantile_parent_rows(y, mu, lo, hi, .45, c(0,1))
  expect_equal(unname(bounded[,2]), c(.45,.55,.45))
  expect_error(.np_plot_quantile_parent_rows(y, cbind(c(0,.6,.2,.8,1)),lo[,1,drop=FALSE],
    hi[,1,drop=FALSE],.45,c(0,1)), "unique interior")
  plateau <- cbind(c(0, .45, .45, .8, 1))
  expect_error(.np_plot_quantile_parent_rows(y, plateau, plateau-.1, plateau+.1,
    .45, c(0,1)), "unique interior")
})

test_that("refitted rank bands retain paired direct and reflected endpoints", {
  process <- rbind(c(-4,-.5,.2,.6,2), c(-2,-.3,.4,1.5,3))
  map <- data.frame(row=1:2,target="quantile")
  got <- .np_plot_quantile_rank_hull(process,map,.1)
  expect_equal(as.vector(got$limits$simultaneous[,1,1]),c(-4,-3))
  expect_equal(as.vector(got$limits$simultaneous[,2,1]),c(4,3))
})

test_that("refitted compact-kernel slopes agree with implicit differentiation", {
  j <- list(x=seq(-1,1,length.out=23),y=sin(seq(-1,1,length.out=23)),
            tau=.5,grid=.21,predictor="epanechnikov",response="uniform",level=TRUE)
  h <- c(.62,.45)
  counts <- cbind(rep(1,23),c(2,0,rep(1,21)))
  roots <- function(value) {
    local <- j
    local$grid <- value
    as.numeric(.np_plot_quantile_slope_rows(counts,local,h))
  }
  step <- 1e-5
  expected <- (roots(j$grid+step)-roots(j$grid-step))/(2*step)
  j$level <- FALSE
  expect_equal(as.numeric(.np_plot_quantile_slope_rows(counts,j,h)),expected,tolerance=1e-6)
})

test_that("a resampled quantile cannot bracket on a donor with zero count", {
  job <- list(x=rep(0,4),y=c(-5,-1,1,5),grid=0,predictor="gaussian",
              response="gaussian",tau=.25,level=TRUE)
  counts <- matrix(c(0,2,2,0),ncol=1)
  expect_error(.np_plot_quantile_slope_rows(counts,job,c(1,4)), "occupied response range")
})

test_that("quantile root refits honor the supplied iteration limit", {
  y <- seq(-2, 2, length.out=37)
  job <- list(x=cos(y), y=y^3/4, grid=c(.2,.63), predictor="gaussian",
              response="gaussian", tau=.67, level=TRUE,
              controls=list(tol=1e-10, small=1e-12, itmax=1L))
  counts <- matrix(1L, length(y), 1L)
  expect_error(.np_plot_quantile_slope_rows(counts,job,c(.5,.3)), "did not converge")
  job$controls$itmax <- 150L
  roots <- .np_plot_quantile_slope_rows(counts,job,c(.5,.3))
  observed <- vapply(seq_along(job$grid),function(i)
    weighted.mean(pnorm((roots[i,1L]-job$y)/.3),dnorm((job$x-job$grid[i])/.5)),numeric(1L))
  expect_equal(observed,rep(job$tau,2L),tolerance=1e-9)
})

test_that("rank differences enclose both quantile endpoints and preserve the reference level", {
  B <- 99L
  two <- data.frame(x=c(0,0),g=factor(c("a","b")))
  mu <- c(1,2)
  process <- rbind(sin(seq_len(B)),cos(seq_len(B)))
  pad <- c(.1,.2)
  band <- suppressWarnings(.np_plot_quantile_difference_band(two,2L,mu,process,pad,B,.05,"all"))
  expect_identical(unname(band$err[1,]),c(0,0,0))
  map <- data.frame(row=1:2,target="endpoint quantile")
  tails <- .np_plot_quantile_rank_hull(process,map,.05)
  joint <- .np_band_rank_invert(mu,c(1,1),tails$limits)$simultaneous
  expect_equal(band$err[2,"center"]-band$err[2,"lower"],
               joint[2,1,1]-pad[2]-joint[1,2,1]-pad[1],ignore_attr=TRUE)
  expect_equal(band$err[2,"center"]+band$err[2,"upper"],
               joint[2,2,1]+pad[2]-joint[1,1,1]+pad[1],ignore_attr=TRUE)
})

test_that("compact nearest-neighbour CDF inversion uses the qualified quantiles", {
  for (degree in 1:2) {
    expect_true(.np_plot_quantile_compact_nn("generalized_nn", "epanechnikov", degree, 0.5))
    expect_false(.np_plot_quantile_compact_nn("generalized_nn", "epanechnikov", degree, c(0.25, 0.5)))
    expect_true(.np_plot_quantile_compact_nn("adaptive_nn", "epanechnikov", degree, c(0.25, 0.5, 0.75)))
    expect_true(.np_plot_quantile_compact_nn("generalized_nn", "uniform", degree, c(0.25, 0.5)))
    expect_false(.np_plot_quantile_compact_nn("generalized_nn", "uniform", degree, 0.75))
    expect_identical(.np_plot_quantile_compact_nn("adaptive_nn", "uniform", degree, 0.75), degree == 1L)
    expect_false(.np_plot_quantile_compact_nn("adaptive_nn", "epanechnikov", degree, 0.45))
  }
})
