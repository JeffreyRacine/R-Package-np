test_that("univariate nearest-neighbour distances match the literal order statistic", {
  sorted <- c(-1, -.5, -.5, 0, .25, .25, 1, 1, 3)
  at <- c(0, -3, .25, .5, 1.5, 4, 0)
  for (k in seq_along(sorted)) {
    exact <- vapply(at, function(t) sort(abs(sorted-t))[k], 0.0)
    expect_identical(.np_marginal_nn_radius(sorted, at, k), exact)
  }
  expect_error(.np_marginal_nn_radius(sorted, at, 10L), "outside")
})

test_that("empirical nearest-neighbour CDFs preserve structural endpoints and ties", {
  d <- data.frame(x = c(.12,.18,.27,.34,.53,.76,.82,.96))
  counts <- c(0L, 3L, 1L, 1L, 1L, 0L, 1L, 1L)
  perm <- c(8L,2L,5L,6L,4L,3L,1L,7L)
  d <- d[perm, , drop = FALSE]; counts <- counts[perm]
  for (type in c("generalized_nn", "adaptive_nn")) {
    b <- npudistbw(dat=d, bws=2, bwtype=type, bandwidth.compute=FALSE,
                   ckertype="beta", ckerbound="fixed", ckerlb=0, ckerub=1)
    prep <- .np_udist_nn_percentile_prepare(b, d)
    plan <- list(sorted=d$x[prep$order],order=prep$order,grid=c(0,.18,.32,1),
                 ann=prep$ann,rank=prep$rank,bounds=prep$bounds,kernel=prep$kernel)
    val <- .np_udist_nn_pairs_value(plan, counts)
    xx <- rep(d$x,counts)
    literal <- vapply(plan$grid,function(g) {
      r <- if(prep$ann) vapply(seq_along(xx),function(j) sort(abs(xx[-j]-xx[j]))[2],0.0)
           else rep(sort(abs(xx-g))[2],length(xx))
      mean(vapply(seq_along(xx),function(j) {
        if(r[j]==0) return((g>xx[j])+.5*(g==xx[j]))
        u <- xx[j]/r[j]^2; v <- (1-xx[j])/r[j]^2
        2*pbeta(g,1+u,1+v)-pbeta(g,1+u/2,1+v/2)
      },0.0))
    },0.0)
    expect_equal(val,literal,tolerance=1e-13)
    set.seed(171); before <- .Random.seed
    a <- .np_udist_nn_percentile(prep,data.frame(x=c(0,1)),.05,99L,
                                 c("pointwise","simultaneous","bonferroni"))
    expect_identical(before,.Random.seed)
    expect_identical(a$settings$draws,0L)
    for (v in a$intervals) expect_equal(unname(v[,,1L]),cbind(c(0,1),c(0,1)))
    mixed <- .np_udist_nn_percentile(prep,data.frame(x=c(0,.43,1)),.05,99L,
                                     c("pointwise","simultaneous","bonferroni"))
    for(v in mixed$intervals)
      expect_equal(unname(v[c(1,3),,1L]),cbind(c(0,1),c(0,1)))
    expect_error(.np_udist_nn_percentile(prep,data.frame(x=c(-.1,1)),.05,99L,"pointwise"),
                 "invalid univariate")
  }
})

test_that("new NN CDF percentiles enforce the selected bootstrap and support", {
  d <- data.frame(x=seq(-1,1,length.out=30L))
  b <- npudistbw(dat=d,bws=7,bwtype="adaptive_nn",bandwidth.compute=FALSE,ckertype="epanechnikov")
  args <- list(x=b,xdat=d,center="bias-corrected",errors="bootstrap",interval="reference-pairs",
               bootstrap="inid",band="all",output="data",random.seed=43L,B=99L,neval=5L)
  set.seed(44); before <- .Random.seed
  a <- suppressWarnings(do.call(plot,args))
  expect_identical(.Random.seed,before)
  expect_identical(a$inference[[1L]]$resampling_law,"inid")
  p <- as.data.frame(a,panel=1L,target=1L,band="pointwise")
  j <- as.data.frame(a,panel=1L,target=1L,band="simultaneous")
  b2 <- as.data.frame(a,panel=1L,target=1L,band="bonferroni")
  expect_true(all(b2$lower <= j$lower & j$lower <= p$lower & p$upper <= j$upper & j$upper <= b2$upper))
  args$boot.control <- np_boot_control(nonfixed="frozen")
  expect_error(do.call(plot,args),"exact resampled radii")
  args$boot.control <- NULL;args$bootstrap <- "geom"
  expect_error(do.call(plot,args),"unqualified|parked|requires|unavailable")
})

test_that("duplicated CDF coordinates count once in nearest-neighbour percentile bands", {
  d <- data.frame(x = seq(.01, .99, length.out = 60L))
  b <- npudistbw(dat = d, bws = 7L, bwtype = "generalized_nn", bandwidth.compute = FALSE,
                 ckertype = "epanechnikov", ckerbound = "fixed", ckerlb = 0, ckerub = 1)
  scopes <- c("pointwise", "bonferroni", "simultaneous")
  grid <- data.frame(x = c(0, .15, .4, .8, 1))
  ix <- c(5L, 3L, 2L, 4L, 2L, 1L, 2L, 4L, 2L, 5L, 2L, 2L)
  orthant <- .np_udist_orthant_prepare(b, d, "bias-corrected", "bootstrap",
                                       "inid", "pairs-percentile", "all")
  beta <- npudistbw(dat = d, bws = 7L, bwtype = "generalized_nn", bandwidth.compute = FALSE,
                    ckertype = "beta", ckerbound = "fixed", ckerlb = 0, ckerub = 1)
  ordinary <- .np_udist_nn_percentile_prepare(beta, d)
  for (compute in list(function(g) .np_udist_nn_percentile(ordinary, g, .2, 199L, scopes),
                       function(g) .np_udist_nn_empirical_envelope(orthant, g, .2, 199L, scopes))) {
    unique.grid <- .np_with_seed(511L, compute(grid))
    repeated <- .np_with_seed(511L, compute(grid[ix, , drop = FALSE]))
    expect_true(all(repeated$resolution$m == 3L))
    expect_identical(repeated$resolution, unique.grid$resolution)
    for (scope in scopes) {
      expect_equal(unname(repeated$intervals[[scope]][, , 1L]),
                   unname(unique.grid$intervals[[scope]][ix, , 1L]), tolerance = 1e-12)
    }
  }
})
