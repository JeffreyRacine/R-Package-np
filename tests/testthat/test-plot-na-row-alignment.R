test_that("single-band render call sites preserve row identity with missing limits", {
  # Execute the actual argument expressions, then compare each retained point to
  # its finite-data counterpart at the same coordinate. This distinguishes a
  # common mask from independently dropping NAs without relying on source text.
  engines <- list(.np_plot_rbandwidth_engine, .np_plot_plbandwidth_engine,
                  .np_plot_scbandwidth_engine, .np_plot_dbandwidth_engine,
                  .np_plot_sibandwidth_engine)
  sites <- list()
  walk <- function(node) {
    if (!is.call(node) && !is.expression(node)) return(invisible(NULL))
    parts <- as.list(node)
    if (all(c("ex", "ely", "ehy") %in% names(parts)))
      sites[[length(sites) + 1L]] <<- parts[c("ex", "ely", "ehy")]
    for (i in seq_along(parts)) {
      if (identical(parts[[i]], quote(expr = ))) next
      walk(parts[[i]])
    }
  }
  for (engine in engines) walk(body(engine))
  expect_length(sites, 14L)
  fixture <- function(missing, corrected, negative) {
    e <- new.env(parent = environment())
    e$ei <- c(2, 5, 9, 14, 20, 27)
    e$temp.mean <- e$temp.dens <- e$ei^2
    e$temp.err <- cbind(seq_len(6)/10, seq_len(6)/5, e$ei^2 + 3)
    e$temp.err[missing, 1] <- NA_real_
    if (length(missing)) e$temp.err[3, 2] <- NA_real_
    e$allei <- matrix(e$ei, ncol = 1L)
    e$data.eval <- matrix(e$temp.mean, ncol = 1L)
    e$data.err <- e$temp.err
    e$tobj <- list(index = e$ei)
    e$i <- e$plot.index <- 1L
    e$i.sort <- 6:1
    e$plotOnEstimate <- !corrected
    ctr <- if (corrected) e$temp.err[, 3] else e$temp.mean
    beta <- if (negative) -2 else 2
    e$lo.i <- beta * (ctr[e$i.sort] - e$temp.err[e$i.sort, 1])
    e$hi.i <- beta * (ctr[e$i.sort] + e$temp.err[e$i.sort, 2])
    e
  }
  for (corrected in c(FALSE, TRUE)) for (negative in c(FALSE, TRUE)) {
    for (site in sites) {
      full <- lapply(site, eval, envir = fixture(integer(), corrected, negative))
      for (missing in list(2L, c(1L, 4L), 6L)) {
        partial <- lapply(site, eval, envir = fixture(missing, corrected, negative))
        expect_equal(lengths(partial), rep(6L, 3L), ignore_attr = TRUE)
        keep <- Reduce(`&`, lapply(partial, is.finite))
        expect_true(any(keep) && any(!keep))
        pos <- match(partial$ex[keep], full$ex)
        expect_equal(partial$ely[keep], full$ely[pos])
        expect_equal(partial$ehy[keep], full$ehy[pos])
      }
    }
  }
})

test_that("sparse regression intervals retain their grid coordinates when drawn", {
  withr::local_options(np.messages = FALSE, np.plot.progress = FALSE)
  withr::local_seed(817L)
  x <- c(seq(.01, .15, length.out = 35), seq(.85, .99, length.out = 35))
  d <- data.frame(x = x, z = runif(length(x)), y = sin(3*x) + rnorm(length(x), sd = .2))
  bw <- npregbw(y ~ x, data = d, bws = .047, ckertype = "uniform", bandwidth.compute = FALSE)
  pl <- npplregbw(y ~ z | x, data = d, bws = matrix(.047, 2, 1),
                  ckertype = "uniform", bandwidth.compute = FALSE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  grDevices::dev.control(displaylist = "enable")
  for (method in c("asymptotic", "bootstrap")) {
    for (common in c(FALSE, TRUE)) {
      args <- list(bw, errors = method, band = "all", neval = 19L, xtrim = 0,
                   data.overlay = FALSE, perspective = FALSE, common.scale = common)
      args[[if (method == "bootstrap") "B" else "gaussian.draws"]] <- 99L
      if (method == "bootstrap") args$random.seed <- 43L
      get.panels <- function(args, output)
        suppressWarnings(do.call(plot, c(args, list(output = output))))$panels
      data <- get.panels(args, "data")
      drawn <- get.panels(args, "plot-data")
      expect_identical(drawn[[1L]]$values, data[[1L]]$values)
      expect_identical(drawn[[1L]]$intervals, data[[1L]]$intervals)
      unavailable <- !is.finite(data[[1L]]$values$estimate)
      expect_true(any(unavailable) && !unavailable[1L] && !tail(unavailable, 1L))
      # Every rendered blue pointwise line must break at the unsupported grid rows.
      ops <- grDevices::recordPlot()[[1L]]
      lines <- lapply(ops, function(op) {
        a <- op[[2L]]
        if (identical(tryCatch(a[[1L]]$name, error = function(e) ""), "C_plotXY") &&
            identical(a[[3L]], "l") && identical(a[[6L]], .np_plot_all_band_colors()[["pointwise"]]))
          a[[2L]]
      })
      lines <- Filter(Negate(is.null), lines)
      endpoints <- data[[1L]]$intervals
      endpoints <- endpoints[endpoints$band == "pointwise", ]
      expect_length(lines, 2L)
      for (j in 1:2) {
        target <- endpoints[[c("lower", "upper")[j]]]
        expect_equal(lines[[j]]$y, target)
        expect_true(all(is.na(lines[[j]]$x[unavailable])))
      }
      if (method == "asymptotic") {
        args[[1L]] <- pl
        source <- get.panels(args, "data")
        replay <- get.panels(args, "plot-data")
        expect_true(all(is.na(source[[1L]]$values$estimate)))
        for (k in seq_along(source)) {
          expect_identical(replay[[k]]$values, source[[k]]$values)
          expect_identical(replay[[k]]$intervals, source[[k]]$intervals)
        }
      }
    }
  }
})
