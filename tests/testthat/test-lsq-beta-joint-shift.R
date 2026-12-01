test_that("joint beta count and shift minimize deleted check loss with supplied scale", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = FALSE)
  on.exit(options(old), add = TRUE)
  x <- seq(0.03, 0.97, length.out = 28)
  y <- sin(6*x) + 0.45*cos(2*seq_along(x))
  scale <- 0.08 + x^2
  tau <- 0.71
  d <- data.frame(x, y)
  for (type in c("generalized_nn", "adaptive_nn")) {
    cfg <- list(xdat = d["x"], ydat = y, tau = tau, scale = scale, regtype = "lp",
                degree = 1L, basis = "glp", bernstein.basis = TRUE, ckertype = "beta",
                ckerbound = "fixed", ckerlb = 0, ckerub = 1, bwtype = type)
    b <- do.call(nplsqregbw, cfg)
    expect_false(.np_plot_lsq_fixed_target(b))
    expect_identical(b[["scale"]], scale)
    expect_gt(b[["delta"]], 1e-4)
    expect_lt(b[["delta"]], 1-1e-4)
    expect_equal(b[["optim"]][["num.feval"]], length(x)-2)
    supplied <- function(k, delta) {
      do.call(nplsqregbw, c(cfg, list(bws = k, delta = delta, bandwidth.compute = FALSE)))[["objective"]]
    }
    expect_equal(supplied(b[["bw"]], b[["delta"]]), b[["objective"]], tolerance = 1e-12)
    # Independent deleted weighted QR, minimizing over the response breakpoints.
    reference <- switch(type,
      generalized_nn = c(9, 0.7574675460351487, 0.16594343462043865),
      adaptive_nn = c(10, 0.7144941181484392, 0.16704539493577791))
    expect_equal(as.numeric(b[["bw"]]), reference[1L])
    expect_lt(abs(b[["delta"]] - reference[2L]), 1e-8)
    expect_lt(abs(b[["objective"]] - reference[3L]), 1e-10)
    automatic <- do.call(nplsqregbw, cfg[names(cfg) != "scale"])
    expect_identical(automatic[["scale.type"]], "pilot-ll")
    expect_false(.np_plot_lsq_fixed_target(automatic))
    replay <- cfg
    replay$scale <- automatic[["scale"]]
    given <- do.call(nplsqregbw, replay)
    expect_identical(automatic[["bw"]], given[["bw"]])
    expect_identical(automatic[["delta"]], given[["delta"]])
    expect_identical(automatic[["objective"]], given[["objective"]])
    constrained <- do.call(nplsqregbw, c(cfg, list(delta.bounds = c(0.81, 0.86))))
    expect_gt(constrained[["delta"]], 0.81)
    expect_lt(constrained[["delta"]], 0.86)
    expect_gte(constrained[["objective"]], b[["objective"]] - 1e-12)
    expect_error(do.call(nplsqregbw, c(cfg, list(nmulti = 2L))), "optimizer controls")
  }
})

test_that("full beta searches retain each probability's scalar count and score", {
  skip_on_cran()
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(list(np.messages=FALSE))
  x <- data.frame(x=seq(.05,.95,length.out=32L))
  y <- sin(4*x$x) + .25*cos(seq_len(nrow(x)))
  run <- function(tau, ...) nplsqregbw(xdat=x, ydat=y, tau=tau,
    regtype="lp", degree=1L, bernstein.basis=TRUE, ckertype="beta",
    ckerbound="fixed", ckerlb=0, ckerub=1, bwtype="generalized_nn",
    scale=rep(.25,nrow(x)), ...)
  tau <- c(.75,.5)
  result <- run(tau)
  for (j in seq_along(tau))
    expect_identical(result$tau.bws[[j]][c("bw","delta","objective")],
                     run(tau[j])[c("bw","delta","objective")])
  expect_error(run(tau,tau.search="refined"), "tau.search='full'", fixed=TRUE)
  expect_error(run(tau,optim.control=list()), "optimizer controls")
})
