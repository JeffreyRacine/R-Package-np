test_that("corrected adapters join each planned target exactly once", {
  old <- options(np.messages=TRUE, np.plot.progress=TRUE)
  on.exit(options(old), add=TRUE)
  now <- 0
  z <- capture_progress_shadow_trace({
    npRmpi:::.np_plot_progress_run({
      npRmpi:::.np_plot_progress_plan(2L)
      for (i in 1:2) {
        now <- now + 3
        value <- npRmpi:::.np_plot_corrected_activity_run("Corrected intervals", {
          expect_identical(npRmpi:::.np_plot_progress_runtime$context$target, i)
          now <- now + 3
          npRmpi:::.np_plot_progress_notify(force=TRUE)
          19L
        })
        expect_identical(value, 19L)
      }
    }, enabled=TRUE)
  }, force_renderer="single_line", now=function() now)
  lines <- vapply(z$trace, `[[`, "", "line")
  expect_true(any(grepl("target 1/2", lines)))
  expect_true(any(grepl("target 2/2", lines)))
  expect_false(any(grepl("target 3/2", lines)))
  expect_length(unique(vapply(z$trace, `[[`, "", "id")), 1L)
  expect_null(npRmpi:::.np_plot_progress_runtime$context)
})

test_that("corrected target errors abort the parent rather than announce success", {
  old <- options(np.messages=TRUE,np.plot.progress=TRUE)
  on.exit(options(old), add=TRUE)
  z <- capture_progress_shadow_trace({
    expect_error(npRmpi:::.np_plot_progress_run({
      npRmpi:::.np_plot_progress_plan(1L)
      npRmpi:::.np_plot_corrected_activity_run("Corrected intervals", stop("sentinel"))
    }, enabled=TRUE), "sentinel")
  }, force_renderer="single_line")
  expect_false(any(vapply(z$trace,function(x)x$event=="finish",TRUE)))
  expect_null(npRmpi:::.np_plot_progress_runtime$context)
})


test_that("outer ETA uses completed samples and ignores inner counter resets", {
  old <- options(np.messages=TRUE,np.plot.progress=TRUE)
  on.exit(options(old), add=TRUE)
  now <- 0
  z <- capture_progress_shadow_trace({
    npRmpi:::.np_plot_progress_run({
      npRmpi:::.np_plot_progress_plan(1L)
      npRmpi:::.np_plot_corrected_activity_run("Corrected intervals", {
        now <- 10
        npRmpi:::.np_plot_progress_outer_run({
          now <- 12
          npRmpi:::.np_plot_progress_notify(done=1L,total=39L,unit="samples",force=TRUE)
          now <- 14
          npRmpi:::.np_plot_progress_notify(done=2L,total=39L,unit="samples",force=TRUE)
          npRmpi:::.np_plot_progress_notify(done=99L,total=99L,unit="rep",force=TRUE)
          npRmpi:::.np_plot_progress_notify(done=1L,total=39L,unit="samples",force=TRUE)
          expect_equal(npRmpi:::.np_plot_progress_runtime$context$phase$done,2)
          now <- 88
          npRmpi:::.np_plot_progress_notify(done=39L,total=39L,unit="samples",force=TRUE)
        })
        expect_null(npRmpi:::.np_plot_progress_runtime$context$phase)
        npRmpi:::.np_plot_progress_notify(force=TRUE)
      })
    }, enabled=TRUE)
  }, force_renderer="single_line", now=function() now)
  lines <- vapply(z$trace,`[[`,"","line")
  expect_true(any(grepl("samples 1/39.*elapsed 12.0s, outer eta 76.0s", lines)))
  expect_true(any(grepl("samples 2/39.*elapsed 14.0s, outer eta 74.0s", lines)))
  expect_false(any(grepl("rep 99/99",lines)))
  expect_true(any(grepl("samples 39/39.*outer eta finishing",lines)))
  expect_true(any(grepl("detail constructing intervals",lines)))
  expect_null(npRmpi:::.np_plot_progress_runtime$context)
})

test_that("second bootstrap uses the same target and its own rate", {
  old <- options(np.messages = TRUE, np.plot.progress = TRUE)
  on.exit(options(old), add = TRUE)
  now <- 0
  z <- capture_progress_shadow_trace(npRmpi:::.np_plot_progress_run({
    npRmpi:::.np_plot_progress_plan(1L)
    target <- npRmpi:::.np_plot_progress_target_begin()
    now <- 10
    npRmpi:::.np_plot_progress_notify(done = 100L, total = 100L, force = TRUE)
    now <- 12
    pass <- npRmpi:::.np_plot_bias_pass_begin(100L)
    local <- npRmpi:::.np_plot_bootstrap_progress_begin(100L, "Plot bootstrap")
    now <- 18
    local <- npRmpi:::.np_plot_progress_tick(local, 50L, force = TRUE)
    npRmpi:::.np_plot_progress_end(local)
    npRmpi:::.np_plot_bias_pass_end(pass)
    expect_null(target$phase)
    expect_identical(target$target, 1L)
    npRmpi:::.np_plot_progress_target_end(target)
  }, enabled = TRUE), force_renderer = "single_line", now = function() now)
  lines <- vapply(z$trace, `[[`, "", "line")
  expect_true(any(grepl("rep 50/100, elapsed 18.0s, pass eta 6.0s", lines, fixed = TRUE)))
  visible <- vapply(z$trace, `[[`, "", "render_line")
  expect_true(any(grepl("Bias bootstrap.*rep 50/100", visible)))
  expect_length(unique(vapply(z$trace, `[[`, "", "id")), 1L)
})

test_that("plot stages remain visible without exposing the resampling law", {
  activity <- npRmpi:::.np_plot_activity_label
  expect_identical(activity("Preparing plot bootstrap geom (grad wild 1/2)"),
                   "Preparing bootstrap (grad wild 1/2)")
  expect_identical(activity("Refitting fixed-path IV pairs"), "Bootstrap")
  expect_identical(activity("Unrecognized stage"), "Unrecognized stage")
  old <- options(np.messages = TRUE, np.plot.progress = TRUE)
  on.exit(options(old), add = TRUE)
  now <- 0
  for (width in c(76L, 80L, 120L, 40L, 20L)) {
    z <- with_nprmpi_progress_bindings(list(.np_progress_output_width = function() width),
      capture_progress_shadow_trace(npRmpi:::.np_plot_corrected_activity_run(
        "Constructing Q6 density marginal intervals", {
          now <- now + 5
          npRmpi:::.np_plot_progress_notify(stage = "Calibrating density inid process",
            done = 51L, total = 199L, unit = "draws", force = TRUE)
        }), force_renderer = "single_line", now = function() now))
    lines <- vapply(z$trace, `[[`, "", "render_line")
    expect_true(all(nchar(lines, type = "width") <= width))
    expect_false(any(grepl("inid|Q6|detail ", lines)))
    if (width >= 76L) {
      expect_true(any(grepl("Preparing plot .*elapsed 0.0s", lines)))
      expect_true(any(grepl("Calibration .*draws 51/199, elapsed 5.0s", lines)))
    }
  }
})
