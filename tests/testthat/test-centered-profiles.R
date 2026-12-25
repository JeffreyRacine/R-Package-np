test_that("enabled BH reuse preserves physical keys and independent IV selection", {
  saved <- options(np.profile.compress = FALSE)
  on.exit(options(saved), add = TRUE)
  for (g in 17:19) {
    j <- ((seq_len(36L)*7L) %% g)
    dat <- data.frame(x = c(1, 1+.Machine$double.eps, 2, 3, 4)[j%%5+1L],
                      f = ordered(j%/%5))
    expect_equal(nrow(unique(dat)), g)
    run <- function(on) {
      options(np.profile.compress = on)
      list(bh = .np_bh_profiles(unclass(dat), 36L),
           iv = .np_iv_site_map(dat, 57000L))
    }
    a <- run(FALSE)
    enabled <- run(TRUE)
    expect_identical(enabled$iv, a$iv)
    expect_identical(enabled$bh$at, which(!duplicated(dat)))
    expect_identical(enabled$bh$key, match(j, unique(j)))
    expect_identical(is.null(a$bh), g > 18L)
    expect_identical(a$iv$index, match(j, unique(j)))
    if (g <= 18L) {
      expect_identical(a$bh$at, which(!duplicated(dat)))
      expect_identical(a$bh$key, match(j, unique(j)))
    }
  }
})

test_that("loss changes and repeated rows retain the observation count", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  saved <- options(np.profile.compress = FALSE, np.tree = FALSE, np.messages = FALSE)
  on.exit(options(saved), add = TRUE)
  i <- seq_len(192L)
  dat <- data.frame(y = sin(i*.37)+i%%13, x = i%%7L)
  losses <- c(cv.ls = "CVLS", cv.aic = "AICc", cv.mae = "MAE")
  for (m in c(names(losses), "cv.ls")) {
    dat$y <- dat$y + cos(i/10)/8
    options(np.profile.compress = TRUE)
    b <- npregbw(y ~ x, data = dat, bwmethod = m, nmulti = 1L)
    rec <- b[["profile.counts", exact = TRUE]][[1L]]
    expect_equal(c(rec$rows, rec$distinct), c(192L, 7L))
    expect_true(isTRUE(rec$used) && rec$evaluations > 0 && rec$evaluations <= b$num.feval)
    expect_identical(rec$loss, losses[[m]])
    options(np.profile.compress = FALSE)
    old <- npregbw(y ~ x, data = dat, bwmethod = m, nmulti = 1L)
    expect_null(old[["profile.counts", exact = TRUE]])
    expect_equal(b$fval, old$fval, tolerance = 1e-10)
  }
  at <- rep(c(7, 4, 3, 1), length.out = 35L)
  q <- function(on) {
    options(np.profile.compress = on)
    npksum(txdat = dat["x"], exdat = dat[at,"x",drop = FALSE], bws = .7,
           tydat = cbind(i, sin(i)), weights = cbind(cos(i), 1, i),
           return.kernel.weights = TRUE, return.derivative.kernel.weights = TRUE,
           permutation.operator = "derivative")
  }
  ref <- q(FALSE)
  obj <- q(TRUE)
  expect_true(isTRUE(obj[["profile.counts"]][[1L]]$used))
  for (field in c("ksum", "p.ksum", "kw", "p.kw")) {
    expect_gt(length(ref[[field]]), 0L)
    expect_equal(obj[[field]], ref[[field]], tolerance = 1e-11)
  }
})
