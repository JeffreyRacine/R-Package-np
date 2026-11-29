test_that("conditional CV recovers an automatic uniform half-line start", {
  expect_true(spawn_mpi_slaves(1L))
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(81573202L)
  n <- 150L
  x <- rnorm(n)
  z <- .35 * x + sqrt(1 - .35^2) * rnorm(n)
  y <- .6 * sin(1.4 * x) + .22 * x + .38 * sin(1.3 * z) +
    (.60 + .09 * plogis(z)) * rnorm(n)
  predictors <- data.frame(x = -2 + exp(x / 2), z = 14 - exp(-z / 2))
  args <- list(xdat = predictors, ydat = y, cxkertype = "uniform",
               cxkerbound = "fixed", cxkerlb = c(-2, -Inf), cxkerub = c(Inf, 14),
               cykertype = "epanechnikov", bwtype = "fixed", bwmethod = "cv.ls",
               regtype = "lc")
  for (family in c("npcdens", "npcdist")) {
    search <- getFromNamespace(paste0(family, "bw"), "npRmpi")
    evaluate <- getFromNamespace(paste0(".", family, "bw_eval_only"), "npRmpi")
    rng <- .Random.seed
    bw <- do.call(search, args)
    expect_identical(.Random.seed, rng)
    donors <- abs(outer(predictors$x, predictors$x, "-")) < bw$xbw[1L] &
      abs(outer(predictors$z, predictors$z, "-")) < bw$xbw[2L]
    diag(donors) <- FALSE
    expect_true(all(rowSums(donors) > 0L))
    raw <- evaluate(xdat = predictors, ydat = y, bws = bw,
                    invalid.penalty = "dbmax")$objective
    expect_true(is.finite(raw) && abs(raw) < .Machine$double.xmax)
    expect_equal(bw$fval, raw, tolerance = 1e-10)
    expect_error(do.call(search, c(args, list(bws = rep(.1, 3L)))),
                 "invalid raw objective")
  }
})
