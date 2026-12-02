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
  expect_error(plot(object,B=stop("forced")), "create new plot data")
  expect_identical(serialize(object,NULL),snapshot)
})
