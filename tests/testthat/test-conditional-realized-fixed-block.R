test_that("realized fixed-block checks preserve the full-law default and the requested draws", {
  original <- np_conditional_bias_control("block-reference")
  realized <- np_conditional_bias_control("block-reference", block.check = "realized")
  expect_identical(original, np_conditional_bias_control("block-reference", block.check = "full-law"))
  expect_error(np_conditional_bias_control("analytic", block.check = "realized"), "block.check")
  expect_error(np_conditional_bias_control("block-reference", block.check = "other"), "block.check")

  i <- seq_len(80L)
  d <- data.frame(x = i/81, z = sin(i), y = cos(i/3))
  for (cdf in c(FALSE, TRUE)) {
    make <- if (cdf) npcdistbw else npcdensbw
    bw <- make(xdat = d[1:2], ydat = d[3], regtype = "lc", bwtype = "adaptive_nn",
               bws = c(32L, 32L, 32L), bandwidth.compute = FALSE,
               cxkerbound = "fixed", cxkerlb = c(0, -1), cxkerub = c(1, 1),
               cykertype = "beta", cykerbound = "fixed", cykerlb = -2, cykerub = 2)
    draw <- function(control, length, law = "fixed", interval = "reference-pairs") {
      suppressWarnings(plot(bw, xdat = d[1:2], ydat = d[3], errors = "bootstrap",
            bootstrap = law, interval = interval, band = "all", center = "bias-corrected",
            bias.control = control, boot.control = np_boot_control(blocklen = length),
            B = 99L, random.seed = 138L, neval = 5L, xtrim = .2, ytrim = .1, output = "data"))
    }
    expect_error(draw(original, 1L), "fitted (ranks|predictor counts)")
    expect_error(draw(realized, 4L, "geom"), "realized block checks")
    expect_error(draw(realized, 4L, interval = "symmetric-sd"), "realized block checks")
    set.seed(519L)
    before <- .Random.seed
    held <- draw(original, 4L)
    explicit <- draw(realized, 4L)
    expect_identical(.Random.seed, before)
    for (j in seq_len(3L)) for (scope in c("pointwise", "simultaneous", "bonferroni")) {
      expect_identical(as.data.frame(explicit, panel = j, band = scope),
                       as.data.frame(held, panel = j, band = scope))
    }
    expect_length(draw(realized, 1L)$panels, 3L)
    expect_identical(.Random.seed, before)
  }
})
