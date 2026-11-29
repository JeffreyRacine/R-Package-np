test_that("adaptive deletion follows each remaining donor across ties and target tiles", {
  x <- seq_len(31L) / 8
  y <- ((seq_along(x) * 13L) %% 31L) / 8
  grid <- as.matrix(expand.grid(ix = 1:3, iy = 1:3))
  targets <- c(8L, 2L, 6L, 4L)
  n <- length(x)
  for (cdf in c(FALSE, TRUE)) for (kernel in c("gaussian", "epanechnikov")) {
    plan <- list(x = x, y = y, ox = order(x), oy = order(y),
                 gx = c(.5, 1.75, 3), gy = c(0, 1, 3.5), index = grid,
                 rank = c(7L, 8L), conditioning.kernel = kernel,
                 kernel = "gaussian", cdf = cdf)
    original <- .np_conditional_ann_donors(plan, rep.int(1L, n))
    cached <- .np_conditional_ann_delete_layers(plan, original)
    factor <- .np_conditional_ann_delete_factor(plan, cached, targets)
    literal <- vapply(seq_len(n), function(omit) {
      count <- rep.int(1L, n)
      count[omit] <- 0L
      d <- .np_conditional_ann_donors(plan, count)
      (2 * .np_conditional_ann_layer(plan, d, 1) -
         .np_conditional_ann_layer(plan, d, sqrt(2)))[targets]
    }, numeric(length(targets)))
    expect_equal(factor, -sqrt((n-1)/n) * (literal - rowMeans(literal)),
                 tolerance = 1e-12)
  }
  plan$rank[1L] <- n - 1L
  expect_error(.np_conditional_ann_delete_layers(plan, original), "remaining neighbour count")
})

