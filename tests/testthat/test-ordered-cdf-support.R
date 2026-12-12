test_that("ordered CDF intervals retain declared thresholds in one simultaneous family", {
  lev <- c("Z", "A", "none", "last")
  g <- ordered(rep(c("G12", "3", "1"), c(7, 1, 11)), levels = c("3","1","G12"))
  y <- ordered(rep_len(lev[c(1,2,4)], length(g)), levels = lev)
  d <- data.frame(g, y)
  ub <- npudistbw(~y, data = d, bws = .12, bandwidth.compute = FALSE)
  cb <- npcdistbw(y ~ g, data = d, bws = c(.17, .19), regtype = "lc",
                  bwscaling = FALSE, bandwidth.compute = FALSE)
  for (fit in list(npudist(ub), npcdist(cb))) {
    conditional <- inherits(fit,"condistribution")
    out <- plot(fit, errors = "exact-binomial", support = lev, band = "all", output = "data")
    named <- plot(fit, errors="exact-binomial", support=lev, band="all",
                  alpha=c(size=.05), output="data")
    expect_identical(named$panels, out$panels)
    expect_true(all(nzchar(summary(named)$bands$conditioning)))
    expect_error(plot(fit, errors="exact-binomial", support=lev, alpha=matrix(.05)), "alpha")
    ncell <- if (conditional) 12L else 4L
    expect_identical(out$request$support, lev)
    expect_equal(sort(unname(vapply(out$coverage_families, function(z) nrow(z$members), 0L))),
                 c(rep(1L, ncell), ncell, ncell))
    expect_true(all(summary(out)$bands$interval == "exact-binomial"))
    obs <- unlist(lapply(out$panels, function(z) z$values$bias_corrected), use.names = FALSE)
    want <- if (conditional) as.numeric(t(vapply(split(y,g), function(z)
        cumsum(tabulate(z,length(lev))) / length(z), numeric(length(lev))))) else
      cumsum(tabulate(y,length(lev))) / length(y)
    expect_equal(obs, want)
    for (sc in c("simultaneous","pointwise","bonferroni")) {
      one <- plot(fit, errors = "exact-binomial", support = lev, band = sc, output = "data")
      z <- do.call(rbind,lapply(out$panels,function(p) p$intervals[p$intervals$band==sc,]))
      w <- do.call(rbind,lapply(one$panels,function(p) p$intervals))
      expect_identical(z$lower,w$lower)
      expect_identical(z$upper,w$upper)
      last <- if (conditional) 10:12 else 4L
      expect_true(all(z$lower[last]==1 & z$upper[last]==1))
      expect_true(all(z$lower<=obs & z$upper>=obs))
    }
    expect_error(plot(fit,errors="exact-binomial",support=lev[-3]),"prespecified")
    expect_error(plot(fit,errors="exact-binomial",support=rev(lev)),"prespecified")
    expect_error(plot(fit,errors="exact-binomial",support=lev,center="estimate"),"center")
    expect_error(plot(fit,errors="exact-binomial",support=lev,bootstrap="inid"),"bootstrap")
  }
  expect_error(plot(npcdist(cb),errors="exact-binomial",support=lev,thresholds=0),"thresholds")
})
