test_that("a suppressed surface caption can retain the old target qualification", {
  withr::local_seed(145L)
  n <- 80L
  d <- data.frame(z=runif(n), y=rnorm(n))
  f <- npcdens(y~z, data=d, regtype="lp", degree=1L, nmulti=1L)
  obj <- suppressWarnings(plot(f, errors="bootstrap", center="bias-corrected",
              band="all", interval="percentile", bootstrap="inid", view="fixed",
              sub="User subtitle", neval=5L, B=199L, random.seed=319L, output="data"))
  owner <- obj$targets$inference_id[[1L]]
  expect_identical(obj$inference[[owner]]$correction_uncertainty, .np_plot_ordinary_note("npcdens"))
  obj$panels[[1L]]$display$caption <- NULL
  seen <- list()
  local_mocked_bindings(
    .np_plot_rotate_defaults = function() list(dtheta=360L, sleep=0),
    .np_plot_draw_all_band_legend = function(..., construction=NULL) {
      seen <<- c(seen,list(construction))
      invisible(NULL)
    })
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(),add=TRUE)
  plot(obj, view="rotate")
  expect_identical(seen, list("ordinary-spread-rotation"))
  seen <- list()
  obj$inference[[owner]]$correction_uncertainty <- NULL
  plot(obj, view="rotate")
  expect_identical(seen, list(NULL))
})
