test_that("corrected donor intervals declare the empirical measure used at each scope", {
  set.seed(719L)
  x <- seq(-2, 2, length.out=32L) + runif(32L,-.015,.015)
  for (density in c(FALSE,TRUE)) {
    bw <- if (density) npudensbw(dat=x, bws=.55, bandwidth.compute=FALSE) else
      npudistbw(dat=x, bws=.55, bandwidth.compute=FALSE)
    expect_true(.np_marginal_draw_eligible(bw))
    state <- .np_marginal_draw_prepare(bw, data.frame(x=x), "bootstrap", "inid",
                                       "donor-percentile", NULL, FALSE, density)
    grid <- data.frame(x=c(1.4,-.3,-.3,0,.9))
    names(grid) <- names(state$x)
    set.seed(182L)
    out <- .np_marginal_draw_inference(state, grid, .1, 199L, "all", density)
    set.seed(182L)
    counts <- rmultinom(199L,length(x),rep(1/length(x),length(x)))
    u <- outer(grid[[1L]], x, "-")/state$h
    score <- if(density) dnorm(u)*(3-u^2)/(2*state$h) else pnorm(u)+u*dnorm(u)/2
    direct <- score %*% counts / length(x)
    expect_equal(out$center, rowMeans(score),tolerance=1e-12)
    expect_equal(out$se, apply(direct,1L,sd),tolerance=1e-12)
    ordered <- t(apply(direct,1L,sort))
    expect_equal(unname(out$bands$pointwise[,,1L]),unname(ordered[,c(10L,190L)]),tolerance=1e-12)
    expect_equal(out$bands$simultaneous[2L,,1L],out$bands$simultaneous[3L,,1L])
    expect_identical(out$construction,"donor-percentile")
  }
})
