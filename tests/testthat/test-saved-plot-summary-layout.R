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
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  withr::local_options(list(plot.par.mfrow=FALSE))
  par(mfrow=c(2,2)); plot.new()
  plot(object)
  expect_identical(par("mfg"),c(2L,1L,2L,2L))
  plot.new()
  expect_identical(par("mfg"),c(2L,2L,2L,2L))
  expect_no_warning(plot(object, B = NULL, interval = NULL))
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
