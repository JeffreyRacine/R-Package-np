test_that("a selected location-scale quantile uses its scalar bootstrap calculation", {
  withr::local_seed(31L)
  d <- data.frame(x=runif(70L), y=rnorm(70L))
  fit <- nplsqreg(y~x, data=d, tau=c(.25,.5,.75), regtype="lc", nmulti=1L)
  child <- nplsqreg(bws=fit$bws$tau.bws[[1L]])
  plot.args <- list(output="data", neval=7L, errors="bootstrap", bootstrap="inid",
                    band="all", center="bias-corrected",
                    B=199L, random.seed=17L)
  for (gradient in c(FALSE, TRUE)) {
    plot.args$gradients <- gradient
    before <- .Random.seed
    selected <- suppressWarnings(do.call(plot, c(list(x=fit, tau=.25), plot.args)))
    independent <- suppressWarnings(do.call(plot, c(list(x=child, tau=.25), plot.args)))
    for (object in list(fit, child)) {
      expect_error(suppressWarnings(do.call(plot, c(list(x=object, tau=.25, interval="percentile"), plot.args))),
                   "estimated correction to vary across bootstrap draws", fixed=TRUE)
    }
    expect_identical(.Random.seed, before)
    for (field in c("grid", "values", "intervals"))
      expect_equal(selected$panels[[1L]][[field]], independent$panels[[1L]][[field]],
                   tolerance=1e-12)
    bands <- summary(selected)$bands
    expect_true(all(grepl("ordinary bootstrap", bands$endpoint, fixed=TRUE)))
    expect_true(all(grepl("bootstrap mean", bands$endpoint, fixed=TRUE)))
  }
})
