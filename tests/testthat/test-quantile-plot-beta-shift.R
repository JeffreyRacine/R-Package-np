test_that("beta fitted-shift admissions distinguish level, slope and scale policy", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  x <- data.frame(x = seq(.05, .95, length.out = 32L))
  y <- sin(4 * x$x) + .25 * cos(seq_len(nrow(x)))
  for (type in c("generalized_nn", "adaptive_nn")) {
    one <- nplsqregbw(xdat = x, ydat = y, tau = .5, bwtype = type,
      ckertype = "beta", ckerbound = "fixed", ckerlb = 0, ckerub = 1,
      regtype = "lp", degree = 1L, bernstein.basis = TRUE)
    for (tau in c(.25, .4, .5, .75)) for (slope in c(FALSE, TRUE)) {
      one$tau <- tau
      screened <- tau %in% c(.25, .5, .75)
      expect_identical(.np_plot_lsq_beta_eligible(one, slope), screened)
      supplied <- one
      supplied$scale.type <- "supplied"
      expect_identical(.np_plot_lsq_beta_eligible(supplied, slope), screened)
    }
  }
})

test_that("fixed beta fitted-shift levels respect the quantile, scale policy and simultaneous scope", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  x <- data.frame(x=seq(.08,.92,length.out=38L))
  y <- cos(3*x$x) + .2*sin(seq_len(nrow(x)))
  b <- nplsqregbw(xdat=x,ydat=y,tau=.5,regtype="lp",degree=1L,bernstein.basis=TRUE,
                  ckertype="beta",ckerbound="fixed",ckerlb=0,ckerub=1)
  expect_true(.np_plot_lsq_beta_eligible(b,FALSE,"simultaneous"))
  expect_false(.np_plot_lsq_beta_eligible(b,TRUE,"simultaneous"))
  for (scope in c("all","pointwise","bonferroni"))
    expect_false(.np_plot_lsq_beta_eligible(b,FALSE,scope))
  for (tau in c(.25, .75)) {
    b$tau <- tau
    expect_true(.np_plot_lsq_beta_eligible(b, FALSE, "simultaneous"))
    expect_false(.np_plot_lsq_beta_eligible(b, TRUE, "simultaneous"))
    expect_false(.np_plot_lsq_beta_eligible(b, FALSE, "pointwise"))
    supplied <- b
    supplied$scale.type <- "supplied"
    expect_false(.np_plot_lsq_beta_eligible(supplied, FALSE, "simultaneous"))
  }
  b$tau <- .4
  expect_false(.np_plot_lsq_beta_eligible(b, FALSE, "simultaneous"))
})

test_that("fixed beta median profiles use the fitted deleted row on repeated donors", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  xx <- data.frame(x = c(.08,.17,.29,.40,.61,.72,.84,.95))
  y <- cos(4 * xx$x)
  b <- npregbw(xdat=xx, ydat=y, bws=.16, regtype="lp", degree=1L, bernstein.basis=TRUE,
               ckertype="beta", ckerbound="fixed", ckerlb=0, ckerub=1, bandwidth.compute=FALSE)
  idx <- c(1L,1L,3L,4L,6L,6L,7L,8L)
  response <- cbind(y[idx],rep(.65,length(idx)))
  xx <- xx[idx,,drop=FALSE]
  owner <- .np_plot_lsq_fixed_beta_bw(b,.16)
  ref <- npreghat(bws=b,txdat=xx,y=response,output="apply",leave.one.out=TRUE)
  expect_identical(unname(.np_plot_lsq_fixed_beta_leave(owner,xx,response)),unname(ref))
})

test_that("vector fixed beta quartiles describe separate simultaneous families", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.plot.progress = FALSE)
  on.exit(options(old), add = TRUE)
  sample <- .np_with_seed(82L, {
    x <- runif(100L, .05, .95)
    data.frame(x = x, y = sin(5 * x) + rnorm(length(x), sd = .45))
  })
  fit <- .np_with_seed(67L, nplsqreg(y ~ x, data = sample, tau = c(.5, .25, .75),
    regtype = "lp", degree = 1L, bernstein.basis = TRUE, ckertype = "beta",
    ckerbound = "fixed", ckerlb = 0, ckerub = 1))
  out <- plot(fit, errors = "bootstrap", center = "bias-corrected", bootstrap = "inid",
    interval = "smoothing-envelope", band = "simultaneous", xtrim = .1,
    B = 39L, neval = 5L, random.seed = 43L, output = "data")
  expect_equal(sort(out$targets$tau), c(.25, .5, .75))
  expect_length(unique(out$targets$inference_id), 3L)
  for (meta in out$inference) {
    expect_identical(meta$target, "location-scale quantile curve")
    expect_identical(meta$scope, "displayed interior predictor grid at each fitted probability separately")
  }
})
