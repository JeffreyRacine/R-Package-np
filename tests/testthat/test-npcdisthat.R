test_that("npcdisthat matches npcdist and preserves matrix/apply parity across supported bwtype/regtype cells", {
  skip_if_not(spawn_mpi_slaves(1), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)

  npcdisthat <- getFromNamespace("npcdisthat", "npRmpi")

  set.seed(20260313)
  n <- 18
  x <- data.frame(x = sort(runif(n)))
  y <- data.frame(y = rnorm(n))
  ex <- data.frame(x = seq(0.1, 0.9, length.out = 8))
  ey <- data.frame(y = seq(min(y$y), max(y$y), length.out = 8))
  iota <- rep.int(1, n)

  cfgs <- expand.grid(
    bwtype = c("fixed", "generalized_nn", "adaptive_nn"),
    regtype = c("lc", "ll", "lp"),
    stringsAsFactors = FALSE
  )

  for (ii in seq_len(nrow(cfgs))) {
    cfg <- cfgs[ii, ]
    bw.args <- list(
      xdat = x,
      ydat = y,
      regtype = cfg$regtype,
      bwtype = cfg$bwtype,
      bws = if (identical(cfg$bwtype, "fixed")) c(0.24, 0.28) else c(7, 7),
      bandwidth.compute = FALSE
    )
    if (identical(cfg$regtype, "lp")) {
      bw.args$basis <- "glp"
      bw.args$degree <- 2L
    }

    bw <- do.call(npcdistbw, bw.args)
    fit <- npcdist(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey)
    H <- npcdisthat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey, output = "matrix")
    hy <- npcdisthat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey, y = iota, output = "apply")

    expect_s3_class(H, "npcdisthat")
    expect_equal(
      as.vector(H %*% iota),
      as.vector(fit$condist),
      tolerance = 1e-10,
      info = paste(cfg$bwtype, cfg$regtype)
    )
    expect_equal(
      as.vector(hy),
      as.vector(H %*% iota),
      tolerance = 1e-12,
      info = paste(cfg$bwtype, cfg$regtype)
    )
  }
})

test_that("npcdisthat preserves generalized-NN training identity", {
  npcdisthat <- getFromNamespace("npcdisthat", "npRmpi")

  set.seed(20260817)
  n <- 24L
  x <- data.frame(x = sort(runif(n)))
  y <- data.frame(y = sin(3 * x$x) + rnorm(n, sd = 0.1))
  iota <- rep.int(1.0, n)

  for (regtype in c("lc", "ll", "lp")) {
    args <- list(
      xdat = x,
      ydat = y,
      regtype = regtype,
      bwtype = "generalized_nn",
      bws = c(7, 7),
      bandwidth.compute = FALSE
    )
    if (identical(regtype, "lp")) {
      args$basis <- "glp"
      args$degree <- 2L
    }
    bw <- do.call(npcdistbw, args)
    fit <- npcdist(bws = bw, txdat = x, tydat = y)
    H <- npcdisthat(bws = bw, txdat = x, tydat = y)

    expect_equal(drop(H %*% iota), fit$condist, tolerance = 1e-11,
                 info = regtype)
  }
})

test_that("npcdisthat apply mode matches matrix RHS multiplication", {
  skip_if_not(spawn_mpi_slaves(1), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)

  npcdisthat <- getFromNamespace("npcdisthat", "npRmpi")

  set.seed(20260314)
  n <- 14
  x <- data.frame(x = sort(runif(n)))
  y <- data.frame(y = rnorm(n))
  ex <- data.frame(x = seq(0.15, 0.85, length.out = 6))
  ey <- data.frame(y = seq(min(y$y), max(y$y), length.out = 6))

  bw <- npcdistbw(
    xdat = x,
    ydat = y,
    regtype = "lp",
    basis = "glp",
    degree = 2L,
    bwtype = "generalized_nn",
    bws = c(7, 7),
    bandwidth.compute = FALSE
  )

  H <- npcdisthat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey, output = "matrix")
  rhs <- cbind(rep.int(1, n), seq_len(n) / n)
  hy <- npcdisthat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey, y = rhs, output = "apply")

  expect_equal(hy, H %*% rhs, tolerance = 1e-12)
})

test_that("npcdisthat matches npcdist on multivariate and mixed common-use evaluation cells", {
  skip_if_not(spawn_mpi_slaves(1), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)

  npcdisthat <- getFromNamespace("npcdisthat", "npRmpi")

  set.seed(20260316)
  n <- 20
  x.cont <- data.frame(
    x1 = sort(runif(n)),
    x2 = sort(runif(n))
  )
  y.cont <- data.frame(y = rnorm(n))
  ex.cont <- data.frame(
    x1 = seq(0.1, 0.9, length.out = 7),
    x2 = seq(0.2, 0.8, length.out = 7)
  )
  ey.cont <- data.frame(y = seq(min(y.cont$y), max(y.cont$y), length.out = 7))

  x.mixed <- data.frame(
    x1 = runif(n),
    x2 = runif(n),
    uf = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
    of = ordered(sample(c("low", "mid", "high"), n, replace = TRUE),
      levels = c("low", "mid", "high")
    )
  )
  y.mixed <- data.frame(y = rnorm(n))
  ex.mixed <- data.frame(
    x1 = seq(0.1, 0.9, length.out = 7),
    x2 = seq(0.15, 0.85, length.out = 7),
    uf = factor(rep(c("a", "b"), length.out = 7), levels = levels(x.mixed$uf)),
    of = ordered(rep(c("low", "high"), length.out = 7), levels = levels(x.mixed$of))
  )
  ey.mixed <- data.frame(y = seq(min(y.mixed$y), max(y.mixed$y), length.out = 7))

  cases <- list(
    list(
      label = "cont2 generalized ll",
      bw = npcdistbw(
        xdat = x.cont,
        ydat = y.cont,
        regtype = "ll",
        bwtype = "generalized_nn",
        bws = c(6, 7, 7),
        bandwidth.compute = FALSE
      ),
      txdat = x.cont,
      tydat = y.cont,
      exdat = ex.cont,
      eydat = ey.cont
    ),
    list(
      label = "mixed generalized lp2",
      bw = npcdistbw(
        xdat = x.mixed,
        ydat = y.mixed,
        regtype = "lp",
        basis = "glp",
        degree = c(2L, 2L),
        bwtype = "generalized_nn",
        bws = c(6, 7, 7, 0.45, 0.55),
        bandwidth.compute = FALSE
      ),
      txdat = x.mixed,
      tydat = y.mixed,
      exdat = ex.mixed,
      eydat = ey.mixed
    )
  )

  for (case in cases) {
    fit <- npcdist(
      bws = case$bw,
      txdat = case$txdat,
      tydat = case$tydat,
      exdat = case$exdat,
      eydat = case$eydat
    )
    H <- npcdisthat(
      bws = case$bw,
      txdat = case$txdat,
      tydat = case$tydat,
      exdat = case$exdat,
      eydat = case$eydat,
      output = "matrix"
    )
    rhs <- cbind(rep.int(1, nrow(case$txdat)), seq_len(nrow(case$txdat)) / nrow(case$txdat))
    hy <- npcdisthat(
      bws = case$bw,
      txdat = case$txdat,
      tydat = case$tydat,
      exdat = case$exdat,
      eydat = case$eydat,
      y = rhs,
      output = "apply"
    )

    expect_equal(
      as.vector(H %*% rhs[, 1L]),
      as.vector(fit$condist),
      tolerance = 1e-10,
      info = case$label
    )
    expect_equal(hy, H %*% rhs, tolerance = 1e-12, info = case$label)
  }
})

test_that("npcdisthat preserves bounded gaussian manual-bandwidth semantics", {
  skip_if_not(spawn_mpi_slaves(1), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)

  npcdisthat <- getFromNamespace("npcdisthat", "npRmpi")

  x <- data.frame(x = sort(c(5, 11, 21, 31, 46, 75, 98, 122, 145, 165, 195, 224)))
  y <- data.frame(y = sort(c(7, 15, 22, 35, 48, 59, 77, 95, 121, 141, 166, 188)))
  iota <- rep.int(1, nrow(x))

  bw <- npcdistbw(
    xdat = x,
    ydat = y,
    regtype = "lc",
    bws = c(100, 100),
    bandwidth.compute = FALSE,
    cxkertype = "gaussian",
    cykertype = "gaussian",
    cxkerbound = "range",
    cykerbound = "range"
  )

  fit <- npcdist(bws = bw, txdat = x, tydat = y)
  H <- npcdisthat(bws = bw, txdat = x, tydat = y, output = "matrix")
  hy <- npcdisthat(bws = bw, txdat = x, tydat = y, y = iota, output = "apply")

  expect_equal(as.vector(H %*% iota), as.vector(fit$condist), tolerance = 1e-8)
  expect_equal(as.vector(hy), as.vector(fit$condist), tolerance = 1e-8)
})

test_that("quadratic conditional density and CDF hats reuse the fitted row at sparse targets", {
  skip_if_not(spawn_mpi_slaves(1), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)

  # Rounded subset of the saved positive-ridge case. Repeated targets exercise
  # the conditioning row at two different response thresholds.
  x <- data.frame(x = c(-2.2428, -1.5472, -1.4870, 2.1341, 1.7818, -1.0366,
                        1.1557, 0.2535, -1.4211, -0.9287, -0.6213, 1.4021,
                        -0.4525, -1.0407, 1.1062, -1.2861, -1.0096, -0.4163,
                        1.3681, -0.6528))
  y <- data.frame(y = c(-0.1428, -0.3047, -0.8531, 0.9129, 0.4199, -0.3699,
                        1.0029, 0.0186, -1.0188, -0.8383, -0.3170, 1.3760,
                        -0.9366, -1.4449, 1.5450, -0.6387, -0.6510, -0.6578,
                        1.6465, -0.3312))
  ex <- data.frame(x = c(-2.7502, 0.25, -2.7502))
  ey <- data.frame(y = c(-0.62, -0.62, 0))
  bw <- npcdistbw(xdat = x, ydat = y, bws = c(0.2592, 0.1585), regtype = "lp",
                  degree = 2L, bernstein.basis = TRUE, bandwidth.compute = FALSE)
  rhs <- cbind(ones = 1, ramp = seq_len(nrow(x)) / nrow(x))
  fit <- npcdist(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey, se = FALSE)
  H <- npcdisthat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey)
  applied <- npcdisthat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey,
                        y = rhs, output = "apply")
  expect_equal(as.numeric(rowSums(H)), as.numeric(fitted(fit)), tolerance = 1e-10)
  expect_equal(as.numeric(applied), as.numeric(H %*% rhs), tolerance = 1e-12)

  density <- function(y, ey, hy) {
    bw <- npcdensbw(xdat = x, ydat = y, bws = c(hy, 0.1585), regtype = "lp",
                    degree = 2L, bernstein.basis = TRUE, bandwidth.compute = FALSE)
    H <- npcdenshat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey)
    fit <- npcdens(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey, se = FALSE)
    applied <- npcdenshat(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey,
                          y = rhs, output = "apply")
    expect_equal(as.numeric(rowSums(H)), as.numeric(fitted(fit)), tolerance = 1e-10)
    expect_equal(as.numeric(applied), as.numeric(H %*% rhs), tolerance = 1e-12)
    as.numeric(H)
  }
  original <- density(y, ey, 0.2592)
  rescaled <- density(3 * y + 2, 3 * ey + 2, 3 * 0.2592)
  expect_equal(3 * rescaled, original, tolerance = 1e-10)
})
