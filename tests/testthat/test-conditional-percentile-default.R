test_that("ordinary conditional percentiles use the qualified scalar LC construction", {
  d <- data.frame(x = seq(-1, 1, length.out = 60))
  d$y <- sin(2*d$x) + .2*cos(seq_len(nrow(d)))
  base <- list(center = "bias-corrected", errors = "bootstrap", band = "simultaneous",
               neval = 3L, B = 79L, random.seed = 419L, output = "data")
  for (cdf in c(FALSE, TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    bw <- make(y ~ x, data = d, bws = c(.3, .4), regtype = "lc", bandwidth.compute = FALSE)
    fit <- if (cdf) npcdist(bw) else npcdens(bw)
    construction <- if (cdf) "pairs-score" else "density-spacing"
    control <- np_conditional_bias_control(construction)
    for (object in list(bw, fit)) {
      opts <- c(list(x = object), base)
      chosen <- suppressWarnings(do.call(plot, opts))
      explicit <- suppressWarnings(do.call(plot, c(opts, list(bias.control = control))))
      expect_identical(chosen$panels, explicit$panels)
      expect_identical(chosen$inference, explicit$inference)
      expect_identical(chosen$inference[[1L]]$correction, construction)
    }
    percentile <- list(center="bias-corrected",errors="bootstrap",interval="percentile")
    expect_identical(.np_conditional_percentile_default(bw, percentile)$bias.control, control)
    for (change in list(list(center="estimate"),list(errors="asymptotic"),
                        list(bootstrap="fixed"),list(bootstrap="geom"),list(interval="normal-sd"),
                        list(interval="symmetric-sd"),list(interval="asymmetric-sd"),
                        list(boot.control=np_boot_control(nonfixed="frozen")),
                        list(boot.control=np_boot_control(blocklen=3L)),
                        list(gradients=TRUE),list(quantreg=TRUE),list(bias.control=np_conditional_bias_control("analytic")))) {
      a <- modifyList(percentile,change)
      expect_identical(.np_conditional_percentile_default(bw,a),a)
    }
    for (change in list(list(type="adaptive_nn"),list(type="generalized_nn"),list(regtype="lp"),
                        list(regtype="ll"),list(cxkerorder=4L),list(cykerorder=4L),
                        list(cxkertype="uniform"),list(cykertype="epanechnikov"),
                        list(cykerbound="fixed"),list(cxkerbound="range"),
                        list(xndim=2L),list(yncon=0L))) {
      copy <- bw
      for (k in names(change)) copy[[k]] <- change[[k]]
      expect_identical(.np_conditional_percentile_default(copy,percentile),percentile)
    }
    neither <- percentile[c("center","errors")]
    expect_identical(.np_conditional_percentile_default(bw,neither),neither)
  }
})

test_that("conditional density MPI batches preserve logical blocks and the workspace allowance", {
  expect_identical(.np_conditional_density_dispatch_size(120L,128L,0),128L)
  expect_identical(.np_conditional_density_dispatch_size(120L,128L,Inf),4096L)
  per.draw <- 16*120 + 64*128 + 1024
  for (blocks in c(1L,2L,13L,31L)) {
    extra <- blocks*128L*per.draw
    expect_equal(.np_conditional_density_dispatch_size(120L,128L,extra-1),128L*blocks)
    expect_equal(.np_conditional_density_dispatch_size(120L,128L,extra),128L*(blocks+1L))
  }
})

test_that("grouped density dispatch preserves original multinomial tasks and offsets", {
  local_mocked_bindings(.np_conditional_dispatch=function(tasks,plan,family,m) tasks,
                        .package="npRmpi")
  n <- 7L
  sizes <- c(128L,128L,128L,128L,1L)
  set.seed(752L)
  reference <- list()
  base <- 0L
  for (size in sizes) {
    part <- .np_conditional_pairs_wave(NULL,n,size,"pairs-score",1L)
    for (task in part) {
      task$start <- task$start + base
      reference[[length(reference)+1L]] <- task
    }
    base <- base + size
  }
  end <- .Random.seed
  set.seed(752L)
  combined <- .np_conditional_pairs_wave(NULL,n,513L,"pairs-score",1L,logical.wave=128L)
  expect_identical(.Random.seed,end)
  expect_identical(attr(combined,"rng_final_state"),end)
  attr(combined,"rng_final_state") <- NULL
  expect_identical(combined,reference)
  from <- function(first,last) matrix(rep(seq.int(first,last),each=n),n)
  tasks <- .np_conditional_pairs_wave(NULL,n,513L,"pairs-score",1L,draw=from,offset=12L,
                                      logical.wave=128L)
  expect_equal(unname(unlist(lapply(tasks,function(t) t$value[1,]))),13:525)
})
