test_that("exact adjacent differences use all joint cells and protect both pointwise endpoints", {
  support <- c("B", "C", "empty")
  d <- data.frame(g = ordered(rep(c("low","high","mid"),c(4,9,3)), levels=c("low","mid","high")),
    y = ordered(rep_len(c("C","B","B"),16L), levels=support), z = -5:10)
  fits <- list(
    npcdens(npcdensbw(y ~ g, data=d, regtype="lc", bwscaling=FALSE,
      bandwidth.compute=FALSE, bws=c(.15,.12))),
    npcdist(npcdistbw(y ~ g, data=d, regtype="lc", bwscaling=FALSE,
      bandwidth.compute=FALSE, bws=c(.15,.12))),
    npcdist(npcdistbw(z ~ g, data=d, regtype="lc", bwscaling=FALSE,
      bandwidth.compute=FALSE, bws=c(.15,.12))))
  for (i in seq_along(fits)) {
    call <- c(list(x=fits[[i]], errors="exact-binomial", output="data"),
      if (i==3L) list(thresholds=c(0,2)) else list(support=support))
    parent <- do.call(plot, c(call,list(band="all")))
    p2 <- do.call(plot, c(call,list(band="pointwise", alpha=-expm1(log1p(-.05)/2))))
    change <- do.call(plot, c(call,list(band="all", contrast="adjacent")))
    expect_true("contrast" %in% change$request$argument_origin$supplied)
    expect_false(anyNA(summary(change)$bands$conditioning))
    broken <- parent
    broken$panels[[2L]]$intervals <- broken$panels[[2L]]$intervals[
      rev(seq_len(nrow(broken$panels[[2L]]$intervals))), ]
    expect_error(.np_plot_adjacent_counts(fits[[i]], list(contrast="adjacent"),
      function(...) broken), "inconsistent joint count limits")
    expect_equal(nrow(summary(change)$bands), 3L * length(parent$panels))
    for (j in seq_along(parent$panels)) {
      p <- parent$panels[[j]]
      q <- change$panels[[j]]
      expect_equal(q$values$estimate, diff(p$values$estimate))
      expect_equal(q$values$bias_corrected, diff(p$values$bias_corrected))
      expect_identical(as.character(q$grid[[1L]]), c("low to mid","mid to high"))
      for (s in c("pointwise","simultaneous","bonferroni")) {
        r <- if(s=="pointwise") p2$panels[[j]]$intervals else p$intervals[p$intervals$band==s,]
        z <- q$intervals[q$intervals$band==s,]
        expect_equal(z$lower, r$lower[2:3]-r$upper[1:2])
        expect_equal(z$upper, r$upper[2:3]-r$lower[1:2])
      }
    }
    m <- length(parent$panels)*2L
    expect_equal(sort(unname(vapply(change$coverage_families,function(f)nrow(f$members),0L))),
      c(rep(1L,m),m,m))
    expect_error(do.call(plot,c(call,list(contrast="other"))),"adjacent")
    expect_error(do.call(plot,c(call,list(contrast="adjacent",gradients=TRUE))))
    expect_error(do.call(plot,c(call,list(contrast="adjacent",bootstrap="wild"))))
  }
})
