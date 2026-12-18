test_that("grouped polynomial CV deletes one response at a time", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.profile.compress = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(232)
  x <- data.frame(z = (i %% 29)/14 - 1)
  y <- cos(i*.4) + i %% 7
  for (ctrl in list(list(regtype = "ll"),
                    list(regtype = "lp", degree = 2, degree.select = "manual",
                         bernstein.basis = TRUE))) {
    for (loss in c("cv.ls", "cv.mae", "cv.aic")) {
      fit <- function(on) {
        options(np.profile.compress = on)
        npseed(72L)
        do.call(npregbw, c(list(xdat = x, ydat = y,
                              bwmethod = loss, nmulti = 1L), ctrl))
      }
      base <- fit(FALSE)
      obj <- fit(TRUE)
      rec <- obj[["profile.counts", exact = TRUE]][[1L]]
      expect_gt(rec[["evaluations"]], 0)
      expect_equal(base$fval, obj$fval, tolerance = 1e-10)
      expect_equal(fitted(npreg(bws = base, txdat = x, tydat = y)),
                   fitted(npreg(bws = obj, txdat = x, tydat = y)), tolerance = 1e-8)
    }
  }
})

test_that("repeated pairs preserve marginal and conditional density and CDF scores", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.profile.compress = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(224)
  i <- i[i %% 28 != 0 & i %% 17 != 0 & !(i %% 28 == 1 & i > 28)]
  x <- data.frame(x = (i %% 7)/4)
  y <- data.frame(y = (i %% 4)/3)
  g <- data.frame(y = c(-.1, 0, 1/3, 1/3, .5, 2/3, .9, 1, 1.1))
  # Repeated quantiles can give a very flat objective. Exercise the
  # fitted CDF and its uncertainty away from the observed coordinates.
  for (conditional in c(FALSE, TRUE)) {
    evaluate <- function(on) {
      options(np.profile.compress = on)
      npseed(72L)
      at <- data.frame(y = c(-.03, .125, .22, .65, 1))
      if (conditional) {
        bw <- npcdistbw(xdat = x, ydat = y, regtype = "lc", nmulti = 1L)
        fit <- npcdist(bws = bw, txdat = x, tydat = y, eydat = at,
                       exdat = data.frame(x = c(.02, .18, .5, 1.1, 1.4)), se = TRUE)
      } else {
        bw <- npudistbw(dat = y, nmulti = 1L)
        fit <- npudist(bws = bw, tdat = y, edat = at, se = TRUE)
      }
      c(fitted(fit), se(fit))
    }
    base <- evaluate(FALSE)
    result <- evaluate(TRUE)
    expect_length(base, 10L)
    expect_true(all(is.finite(base)))
    expect_equal(result, base, tolerance = 1e-8)
  }
  for (tree in c(FALSE, TRUE)) {
    options(np.tree = tree)
    for (conditional in c(FALSE, TRUE)) {
      for (kind in c("cv.ml", "cv.ls", "cdf")) {
        fun <- if (conditional) {
          if (kind == "cdf") npcdistbw else npcdensbw
        } else if (kind == "cdf") npudistbw else npudensbw
        args <- if (conditional) list(xdat = x, ydat = y, regtype = "lc") else list(dat = y)
        if (kind == "cdf") args[[if (conditional) "gydat" else "gdat"]] <- g
        else args$bwmethod <- kind
        score <- function(on) {
          options(np.profile.compress = on)
          npseed(72L)
          do.call(fun, c(args, list(nmulti = 1L)))$fval
        }
        ref <- score(FALSE)
        expect_true(is.finite(ref))
        expect_equal(score(TRUE), ref, tolerance = 1e-10)
      }
    }
  }
})
