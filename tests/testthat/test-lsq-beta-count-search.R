test_that("beta count selection minimizes deleted check loss at the exact supplied shift", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = FALSE)
  on.exit(options(old), add = TRUE)
  x <- c(rep(-0.8, 4L), seq(-0.73, 1.87, length.out = 24L))
  d <- data.frame(x = x, y = sin(4*x) + cos(9*x)/4)
  scale <- 0.15 + (1+x)/8
  controls <- list(ckertype = "beta", ckerorder = 2L, ckerbound = "fixed",
                   ckerlb = -1, ckerub = 2, regtype = "lp", degree = 1L,
                   bernstein.basis = TRUE, delta = 0.7, scale = scale, tau = 0.35)
  for (type in c("generalized_nn", "adaptive_nn")) {
    args <- c(controls, list(bwtype = type))
    select <- function(data = d, ...) do.call(nplsqregbw, c(list(bws = y ~ x, data = data,
      delta.bounds = c(0.7, 0.7)), args, list(...)))
    chosen <- select()
    # Four coincident x values exclude low counts. An undefined candidate cannot win.
    counts <- 2:(length(x) - 2L)
    scores <- vapply(counts, function(k) {
      tryCatch(do.call(nplsqregbw, c(list(bws = k, xdat = d["x"], ydat = d$y,
        bandwidth.compute = FALSE), args))[["objective"]], error = function(e) {
          if (!grepl("undefined at the supplied tuning|zero radi", conditionMessage(e)))
            stop(e)
          Inf
        })
    }, numeric(1))
    expect_true(any(is.infinite(scores)))
    expect_equal(as.numeric(chosen[["bw"]]), as.numeric(counts[which.min(scores)]))
    expect_equal(chosen[["objective"]], min(scores), tolerance = 1e-12)
    expect_identical(chosen[["delta"]], 0.7)
    expect_true(.np_plot_lsq_fixed_target(chosen))
    unmarked <- chosen
    unmarked[["optim"]][["fixed.delta"]] <- NULL
    expect_false(.np_plot_lsq_fixed_target(unmarked))
    expect_identical(chosen[["scale"]], scale)
    expect_equal(chosen[["optim"]][["invalid.history"]], sum(is.infinite(scores)))
    expect_equal(chosen[["optim"]][["num.feval"]], length(counts) + 1L)
    expect_error(select(nmulti = 2L), "optimizer controls")
    expect_error(select(bw = 6L), "no starting bandwidth")
  }
})

test_that("a zero-loss tie picks the smallest count and an all-invalid search fails", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = FALSE)
  on.exit(options(old), add = TRUE)
  data <- data.frame(x = seq(0.01, 0.99, length.out = 12L), y = 0)
  for (type in c("generalized_nn", "adaptive_nn")) {
    select <- function(data) nplsqregbw(y ~ x, data = data, tau = 0.35, delta = 0.5,
      delta.bounds = c(0.5, 0.5), scale = rep(1, nrow(data)), regtype = "lp", degree = 1L,
      bernstein.basis = TRUE, bwtype = type, ckertype = "beta", ckerbound = "fixed",
      ckerlb = 0, ckerub = 1)
    bad <- data
    bad$x <- c(rep(0.1, 11L), 0.9)
    expect_error(select(bad), "no beta nearest-neighbour count")
    chosen <- select(data)
    expect_equal(as.numeric(chosen[["bw"]]), 2)
    expect_equal(chosen[["objective"]], 0)
  }
})
