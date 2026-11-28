test_that("Gaussian adaptive conditional pairs bands retain both predictor coordinates", {
  n <- 105L
  t <- seq_len(n)
  d <- data.frame(x = (t + sin(t)/3)/n, z = ((t*19L) %% 107L)/107)
  d$y <- sin(3*d$x) + d$z + cos(t)
  g <- data.frame(x = c(.4,.4,.61,.4), y = c(.3,.3,.2,.3), x2 = c(.33,.67,.42,.33))
  for (cdf in c(TRUE, FALSE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    b <- make(y ~ x + z, data = d, bwtype = "adaptive_nn", regtype = "lc",
              bws = c(24,20,29), bandwidth.compute = FALSE)
    expect_true(.np_conditional_ann_admit(b, "bootstrap", "inid", "default", FALSE, FALSE, FALSE, cdf = cdf))
    run <- function(grid)
      .np_with_seed(431L, .np_conditional_ann_inference(b, d$x, d$y, grid, 49L, .05, cdf, other.x = d$z))
    a <- run(g)
    v <- run(g[1:3, ])
    expect_equal(a$physical.bandwidth, c(.npcdhat_physical_bandwidth(b, "x"), .npcdhat_physical_bandwidth(b, "y")))
    expect_equal(a$center[c(1L,4L)], rep(a$center[1L], 2L))
    expect_gt(abs(a$center[1L]-a$center[2L]), 1e-4)
    for (scope in names(a$bands)) expect_equal(a$bands[[scope]][1:3,,drop=FALSE], v$bands[[scope]])
    native <- if (cdf) npcdist else npcdens
    raw <- fitted(native(bws=b, txdat=d[c("x","z")], tydat=d["y"],
                         exdat=data.frame(x=g$x,z=g$x2), eydat=g["y"]))
    expect_equal(as.numeric(raw), a$original, tolerance=1e-10)
    out <- g
    out$x2[1L] <- max(d$z)
    expect_error(run(out), "within their sample deciles")
    expect_error(.np_conditional_ann_admit(b, "bootstrap", "inid", "symmetric-sd", FALSE, FALSE, FALSE), "two-predictor")
    expect_error(.np_conditional_ann_admit(b, "bootstrap", "fixed", "default", FALSE, FALSE, FALSE), "two-predictor")
    expect_error(.np_conditional_ann_admit(b, "bootstrap", "inid", "default", TRUE, FALSE, FALSE), "two-predictor")
  }
})
