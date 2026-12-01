test_that("beta joint scalar rows preserve literal deletion and NN occurrence errors", {
  set.seed(42301)
  d <- data.frame(z = c(0, sort(runif(26)), 1), x = rnorm(28), y = rnorm(28))
  d$u <- factor(rep(0:1, 14))
  for (bt in c("fixed", "generalized_nn", "adaptive_nn")) {
    w <- c(if (bt == "fixed") .16 else 9, .2)
    a <- list(bws = w, ckertype = "beta", ckerbound = "fixed", ckerlb = 0,
              ckerub = 1, bwtype = bt, bandwidth.compute = FALSE)
    bw <- do.call(npplregbw, c(list(formula = y ~ x | z + u, data = d, plmethod = "joint.cv"), a))
    h <- npplreghat(bw, output = "matrix")
    expect_equal(drop(h %*% d$y), fitted(npplreg(bw)), tolerance = 1e-10)
    folds <- c(1L, 9L, 28L)
    obs <- .np_pljoint_apply(bw$smoother, d[c("z","u")], cbind(d$y), folds = folds)
    for (i in seq_along(folds)) {
      j <- folds[i]
      sm <- do.call(npregbw, c(list(xdat = d[-j, c("z","u")], ydat = d$y[-j]), a))
      expect_equal(as.numeric(obs[i, ]), as.numeric(npreg(sm, exdat = d[j, c("z","u")])$mean),
                   tolerance = 1e-11)
    }
  }
  d$z[1:5] <- 0
  expect_error(npplreg(npplregbw(y ~ x | z, data = d, plmethod = "joint.cv", ckertype = "beta",
                         ckerbound = "fixed", ckerlb = 0, ckerub = 1, bwtype = "generalized_nn",
                         bws = 2, bandwidth.compute = FALSE)), class = "np_nn_zero_radius")
})
