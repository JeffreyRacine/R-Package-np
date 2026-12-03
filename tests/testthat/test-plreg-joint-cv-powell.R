test_that("joint Powell polishes real coordinates and certifies the raw profile", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(7128)
  n <- 80L
  d <- data.frame(x = rnorm(n), a = runif(n), u = factor(sample.int(2, n, TRUE)))
  d$y <- 1.4*d$x + sin(6*d$a) + 1.4*(d$u == "1") + rnorm(n, sd = .25)
  for (type in c("fixed", "generalized_nn", "adaptive_nn")) {
    start <- c(if (type == "fixed") .45 else 19, .45)
    args <- list(formula = y ~ x | a + u, data = d, plmethod = "joint.cv",
                 regtype = "ll", bwtype = type, ukertype = "liracine",
                 bws = start, nmulti = 1L, nomad.opts = list(MAX_BB_EVAL = 1L))
    incumbent <- do.call(npplregbw, args)
    expect_identical(incumbent$search$engine, "nomad")
    expect_null(incumbent$search$polish)
    args$search.engine <- "nomad+powell"
    b <- do.call(npplregbw, args)
    expect_true(b$search$polish$accepted)
    expect_lt(b$search$objective, incumbent$search$objective)
    expect_identical(b$search$polish$nomad.objective, incumbent$search$objective)
    expect_identical(b$search$polish$nomad.bandwidth, incumbent$smoother$bw)
    expect_equal(b$search$objective, npplreg(b)$fval, tolerance = 1e-12)
    if (type != "fixed") expect_equal(unname(b$smoother$bw[1]), 19)
    args$powell.maxeval <- 1L
    limited <- do.call(npplregbw, args)
    expect_true(limited$search$polish$budget.exhausted)
    expect_false(limited$search$polish$accepted)
    expect_identical(limited$search$objective, incumbent$search$objective)
  }
  integer.only <- npplregbw(y ~ x | a, data = d, plmethod = "joint.cv",
                            bwtype = "adaptive_nn", regtype = "ll",
                            search.engine = "nomad+powell", nomad.opts = list(MAX_BB_EVAL = 2L))
  expect_identical(integer.only$search$polish$calls, 0L)
  expect_identical(integer.only$search$polish$reason, "no continuous coordinates")
  expect_error(npplregbw(y ~ x | a, data=d, powell.maxeval=1L), "unused argument")
  expect_error(npplregbw(y ~ x | a, data=d, plmethod="robinson", powell.maxeval=1L), "unused argument")
  expect_error(npplreg(y ~ x | a, data=d, plmethod="robinson", powell.maxeval=1L), "unused argument")
  args$powell.maxeval <- 2^31
  expect_error(do.call(npplregbw, args), "integer range")
  args$powell.maxeval <- 0L
  expect_error(do.call(npplregbw, args), "powell.maxeval")
  args$search.engine <- "nomad"
  expect_error(do.call(npplregbw, args), "powell.maxeval requires")
})

test_that("Powell returns the incumbent on a refused certificate and propagates other failures", {
  point <- c(11, .4, 2)
  roles <- c("continuous_nn_index", "categorical_lambda", "degree")
  fun <- function(x) {
    stopifnot(identical(x[c(1, 3)], point[c(1, 3)]), x[2] >= 0, x[2] <= 1)
    list(objective = (x[2]-.1)^2 + .1, smoother = list(bw=x))
  }
  direct <- fun(point)
  run <- function(evaluate, certify, start = direct) {
    .np_pljoint_polish(point, roles, c(2,0,0), c(40,1,4), start, evaluate, certify, 100L)
  }
  refuse <- function(x, score) .np_pljoint_invalid("weak slope witness")
  failed <- run(fun, refuse)
  expect_identical(failed$fit, direct)
  expect_false(failed$record$accepted)
  expect_match(failed$record$reason, "weak slope witness")
  error <- function(x) stop("unexpected callback failure")
  expect_error(run(error, refuse), "unexpected callback failure")
  ok <- run(fun, function(x, score) fun(x))
  expect_true(ok$record$accepted)
  expect_equal(ok$fit$smoother$bw, c(11,.1,2), tolerance=1e-7)
  zero <- direct
  zero$objective <- 0
  expect_identical(run(error, refuse, zero)$record$calls, 0L)
})

test_that("joint Powell honors solver controls within one evaluation budget", {
  set.seed(438)
  d <- data.frame(y = rnorm(49), x = rnorm(49), z = runif(49))
  b <- npplregbw(y ~ x | z, data = d, plmethod = "joint.cv",
                 nomad.opts = list(MAX_BB_EVAL = 2L), search.engine = "nomad+powell",
                 ftol = .001, tol = .002, small = .0003, itmax = 3L, powell.remin = TRUE,
                 powell.maxeval = 29L)
  expect_identical(b$search$polish$controls,
                   list(ftol = .001, tol = .002, small = .0003, itmax = 3L, remin = TRUE))
  expect_lte(b$search$polish$calls, 29L)
  expect_lte(b$search$objective, b$search$polish$nomad.objective)
  expect_error(npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", ftol = .01),
               "Powell controls")
})
