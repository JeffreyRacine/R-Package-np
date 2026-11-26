test_that("ordered conditional density uses the bounded response in each bootstrap draw", {
  x <- seq(.08, .93, length.out = 113L)
  y <- 2 + 2.5*x + .25*sin(12*x)
  d <- data.frame(x, y)
  grid <- expand.grid(x = c(.18,.72), y = c(2.05,3.1,4.98))
  for (type in c("adaptive_nn", "generalized_nn")) {
    b <- npcdensbw(y~x, data=d, bws=c(18L,23L), bandwidth.compute=FALSE,
      regtype="lc", bwtype=type, cykertype="epanechnikov",
      cykerbound="fixed", cykerlb=2, cykerub=5)
    original <- fitted(npcdens(bws=b, txdat=d["x"], tydat=d["y"],
      exdat=grid["x"], eydat=grid["y"]))
    selection <- .np_udist_bc_block_request(d["x"], "fixed", 3L)
    z <- .np_with_seed(797L, .np_conditional_ann_inference(b, x, y, grid, 79L, .05,
      FALSE, band="all", block.selection=selection))
    expect_equal(z$original, as.numeric(original), tolerance=1e-8)
    expect_true(all(z$bands$pointwise[c(1L,2L,5L,6L),1L] <= 0))
    expect_true(all(z$bands$simultaneous[,2L] >= z$bands$pointwise[,2L]))
    expect_identical(z$law, "fixed")
    expect_error(.np_conditional_ann_inference(b,x,y,data.frame(x=.18,y=1.99),
      79L,.05,FALSE,block.selection=selection), "fitted support")
  }
})

