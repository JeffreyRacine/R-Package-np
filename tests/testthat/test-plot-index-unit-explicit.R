test_that("only a known unit direction adds automatic corrected pairs refits for explicit intervals", {
  unit <- structure(list(beta=1, ckertype="gaussian", ckerorder=2L, ckerbound="none",
                         type="fixed", pmethod="Ichimura"), class="sibandwidth")
  request <- list(center="bias-corrected", errors="bootstrap", bootstrap="inid")
  for (law in c("inid","fixed","geom")) {
    request$bootstrap <- law
    expect_false(.np_plot_index_default(unit, request))
    for (interval in c("sd","percentile")) {
      selected <- c(request,list(interval=interval))
      expect_true(.np_plot_index_default(unit, selected))
      free <- unit
      free$beta <- c(1,.5)
      free$fval <- .2
      free$num.feval <- 12L
      expect_false(.np_plot_index_default(free, selected))
      manual <- unit
      manual$pmethod <- "Manual"
      expect_false(.np_plot_index_default(manual, selected))
    }
  }
})
