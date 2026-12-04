test_that("saved panels preserve the caller's device and identify stored intervals", {
  mkpanel <- function(id,offset) {
    .np_plot_data_panel(data.frame(x=1:3), "X",
      .np_plot_data_values(c(0,1,2) + offset,id),
      .np_plot_data_intervals(list(pointwise=cbind(c(-1,0,1),c(1,2,3))+offset),id,.05,"f"),
      list(kind="curve", coordinates="eval_1"))
  }
  ids <- c("first","second")
  targets <- do.call(rbind,lapply(ids,.np_plot_data_target,quantity="mean",label="shared label",inference_id="i"))
  object <- .np_plot_data("npreg",list(errors="asymptotic",center="estimate",
    bootstrap="wild",B=9999L,band="pointwise"),list(a=mkpanel(ids[1],0),b=mkpanel(ids[2],1)),targets,
    list(i=list(errors="asymptotic",center="estimate",components=list(pointwise=list(interval="normal-sd")))),
    list(f=list(scope="within panel")))
  snapshot <- serialize(object,NULL)
  s <- summary(object)
  expect_identical(s$bands$target,ids)
  expect_identical(s$bands$interval,rep("normal-sd",2))
  expect_true(all(is.na(s$bands$resampling)))
  expect_true(all(is.na(s$bands$requested_draws)))
  expect_identical(s$bands$interval_argument,rep("unrecorded",2))
  simulated <- object
  simulated$request$gaussian_draws <- 199L
  simulated$request$random_seed <- 17L
  simulated$inference$i$draws <- 199L
  expect_true(all(is.na(summary(simulated)$bands$reported_draws)))
  simulated$inference$i$construction <- "iterated"
  simulated$inference$i$components$pointwise$resolution <-
    data.frame(computed = TRUE, order_index = 190L, B = 199L)
  expect_identical(summary(simulated)$bands$reported_draws, rep("199", 2))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  withr::local_options(list(plot.par.mfrow=FALSE))
  par(mfrow=c(2,2)); plot.new()
  plot(object)
  expect_identical(par("mfg"),c(2L,1L,2L,2L))
  plot.new()
  expect_identical(par("mfg"),c(2L,2L,2L,2L))
  expect_no_warning(plot(object, B = NULL, interval = NULL))
  wrapped <- function(B = NULL) plot(object, B = B)
  expect_no_warning(wrapped())
  expect_error(plot(object, B = stop("forced")), "create new plot data")
  expect_error(plot(object, interval = stop("forced")), "stored intervals")
  expect_identical(serialize(object,NULL),snapshot)
})

test_that("an invalid later surface leaves the current graphics cell untouched", {
  curve <- .np_plot_data_panel(data.frame(x=1:3), "X",
    .np_plot_data_values(1:3, "t"), .np_plot_data_empty_intervals(), display=list(kind="curve"))
  grid <- expand.grid(x=1:2, z=1:2)[-4L, ]
  surface <- .np_plot_data_panel(grid, c("X","X"), .np_plot_data_values(1:3, "t"),
    .np_plot_data_empty_intervals(), display=list(kind="surface", coordinates=c("eval_1","eval_2")))
  object <- .np_plot_data("npreg", list(errors="none"), list(curve=curve, surface=surface),
    .np_plot_data_target("t", "mean"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  withr::local_options(list(plot.par.mfrow=FALSE))
  par(mfrow=c(2,2))
  plot.new()
  cursor <- par("mfg")
  expect_error(plot(object), "not rectangular")
  expect_identical(par("mfg"), cursor)
})

test_that("saved common scales include the response overlay across profile families", {
  if (!spawn_mpi_slaves(n=1L)) skip("MPI pool unavailable in this test context")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  withr::local_options(list(np.messages = FALSE))
  d <- data.frame(x = seq(.05, .95, length.out = 30L), z = cos(seq(.1, 5, length.out = 30L)))
  d$y <- sin(3 * d$x) + rep(c(-3, 3), 15L)
  fits <- list(npreg(y ~ x, data = d, bws = .3, bandwidth.compute = FALSE),
    npplreg(y ~ x | z, data = d, bws = matrix(c(.4, .4), 2L, 1L), bandwidth.compute = FALSE),
    npscoef(y ~ x | z, data = d, bws = .4, bandwidth.compute = FALSE))
  for (fit in fits) {
    saved <- plot(fit, perspective = FALSE, data.overlay = TRUE, common.scale = TRUE,
                  neval = 5L, output = "data")
    for (panel in saved$panels) {
      lim <- panel$display$graphics$ylim
      expect_length(lim, 2L)
      expect_lte(lim[1L], min(d$y))
      expect_gte(lim[2L], max(d$y))
    }
  }
})

test_that("saved surface height limits respect response overlays and explicit limits", {
  owned <- !.mpi_pool_active()
  if (!spawn_mpi_slaves()) skip("Could not spawn MPI slaves")
  if (owned) on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  withr::local_options(list(np.messages = FALSE))
  d <- data.frame(x = seq(.05, .95, length.out = 30L), z = cos(seq(.1, 5, length.out = 30L)))
  d$y <- sin(3 * d$x) + rep(c(-3, 3), 15L)
  fits <- list(npreg(y ~ x + z, data = d, bws = c(.3, .4), bandwidth.compute = FALSE),
    npplreg(y ~ x | z, data = d, bws = matrix(c(.4, .4), 2L, 1L), bandwidth.compute = FALSE),
    npscoef(y ~ x | z, data = d, bws = .4, bandwidth.compute = FALSE))
  for (fit in fits) {
    panel <- function(...) plot(fit, perspective = TRUE, neval = 5L, output = "data", ...)$panels[[1L]]
    with.points <- panel(data.overlay = TRUE)
    without.points <- panel(data.overlay = FALSE)
    explicit <- panel(data.overlay = TRUE, zlim = c(-1, 1))
    expect_equal(with.points$display$graphics$zlim,
                 range(without.points$values$estimate, d$y, finite = TRUE))
    expect_equal(without.points$display$graphics$zlim,
                 range(without.points$values$estimate, finite = TRUE))
    expect_equal(explicit$display$graphics$zlim, c(-1, 1))
    expect_identical(with.points$values, without.points$values)
  }
})

test_that("absolute CDF Bonferroni shares the Gaussian joint calibration", {
  if (!spawn_mpi_slaves(n=1L)) skip("MPI pool unavailable in this test context")
  on.exit(close_mpi_slaves(force=TRUE), add=TRUE)
  withr::local_options(list(np.messages = FALSE))
  set.seed(180)
  d <- data.frame(z = rnorm(80))
  fit <- npudist(npudistbw(dat = d, bws = .15, bandwidth.compute = FALSE))
  saved <- function(band, seed) plot(fit, center = "bias-corrected",
    errors = "asymptotic", band = band, neval = 25L, random.seed = seed, output = "data")
  first <- saved("bonferroni", 1L)
  second <- saved("bonferroni", 2L)
  expect_false(identical(first$panels[[1L]]$intervals$lower, second$panels[[1L]]$intervals$lower) &&
               identical(first$panels[[1L]]$intervals$upper, second$panels[[1L]]$intervals$upper))
  info <- summary(first)$bands
  expect_identical(info$seed_setting, "1")
  expect_identical(info$reported_draws, info$gaussian_budget)
  expect_true(is.na(summary(saved("pointwise", 1L))$bands$reported_draws))
})
