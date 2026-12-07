test_that("ordinary location-scale plots use and report the requested wild weights", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  withr::local_seed(42L)
  z <- runif(100L)
  d <- data.frame(z=z, y=z+rnorm(100L))
  for (tau in list(.5, c(.25,.5,.75))) {
    fit <- nplsqreg(y~z, data=d, tau=tau, regtype="lc", nmulti=1L)
    run <- function(...) suppressWarnings(plot(fit, errors="bootstrap", bootstrap="wild",
      band="all", B=199L, random.seed=17L, neval=7L, output="data", ...))
    before <- .Random.seed
    default <- run()
    m <- run(boot.control=np_boot_control(wild="mammen"))
    r <- run(boot.control=np_boot_control(wild="rademacher"))
    expect_identical(.Random.seed, before)
    expect_identical(lapply(default$panels, `[[`, "intervals"), lapply(m$panels, `[[`, "intervals"))
    expect_false(identical(m$panels[[1L]]$intervals, r$panels[[1L]]$intervals))
    expect_true(identical(unique(summary(default)$bands$wild_multiplier), "mammen"))
    expect_true(identical(unique(summary(r)$bands$wild_multiplier), "rademacher"))
  }
})
