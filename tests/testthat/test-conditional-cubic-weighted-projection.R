test_that("zero-ridge cubic CDF levels, slopes and SEs use the accepted weighted design", {
  previous <- options(np.messages = FALSE, np.tree = FALSE)
  on.exit(options(previous))
  dat <- .np_with_seed(612L, {
    x <- sort(runif(120L))
    data.frame(x = x, y = sin(7*x) + rnorm(length(x), sd = .3))
  })
  check <- function(tx, regularized = FALSE) {
    ty <- dat["y"]
    ex <- data.frame(x = if (regularized) .2 else -.07)
    ey <- data.frame(y = .44)
    bw <- npcdistbw(xdat = tx, ydat = ty, bws = c(.2, if (regularized) .25 else .04),
                    bandwidth.compute = FALSE, regtype = "lp",
                    degree = 3L, basis = "glp", bernstein.basis = TRUE)
    obj <- .np_conditional_eval_selected(bw, tx, ty, ex, ey, cdf = TRUE,
      gradients = TRUE, categorical.effects = FALSE, gradient.order = 1L,
      se = TRUE, allow.external = TRUE, projection.request = 4L)
    projection <- attr(obj, ".np.conditional.projection", exact = TRUE)
    policy <- attr(projection, ".np.fit.precision", exact = TRUE)
    expect_equal(dim(policy), c(1L, 2L))
    expect_true(policy[1, 2] > 0)
    expect_identical(policy[1, 1] > 0, regularized)
    w <- projection$weights[, 1L]
    z <- projection$responses[, 1L] * exp(projection$response.logscale[1L])
    variance <- sum(w * (z - weighted.mean(z, w))^2) / sum(w)
    dec <- if (!regularized) svd(projection$basis * sqrt(w))
    for (direction in 0:1) {
      j <- direction + 1L
      h <- if (regularized) {
        drop(projection$basis %*% projection$adjoints[, j]) * w
      } else {
        v <- crossprod(dec$v, projection$directions[, j])
        drop(dec$u %*% (v / dec$d)) * sqrt(w)
      }
      oracle <- sum(h * z)
      actual <- .np_plot_four_conditional_factor(bw, tx, ty, ex, ey, cdf = TRUE,
                   gradient = if (direction == 1L) 1L else NULL)
      expect_lt(abs(actual$estimate - oracle), 2e-8)
      expect_lt(abs(actual$reconstructed - oracle), 2e-8)
      expect_lt(abs(actual$marginal - sqrt(variance * sum(h*h))), 2e-8)
    }
  }
  check(dat["x"])
  check(data.frame(x = rep(c(0, .5, 1), length.out = nrow(dat))), TRUE)
})

test_that("repeated conditioning coordinates keep their response-specific cubic fits", {
  previous <- options(np.messages = FALSE, np.tree = FALSE)
  on.exit(options(previous))
  x <- seq(-1, 1, length.out = 80L)
  tx <- data.frame(x = x)
  ty <- data.frame(y = sin(3*x) + x/4)
  b <- npcdistbw(xdat = tx, ydat = ty, bws = c(.23, .19),
                 regtype = "lp", degree = 3L, bernstein.basis = TRUE,
                 bandwidth.compute = FALSE)
  grid <- expand.grid(x = c(-.6, .23, .23 + 1e-12), y = c(-.5, .17, .72))
  grid <- grid[c(2L, 1L, 5L, 9L, 3L, 4L, 7L, 6L, 8L), ]
  evaluate <- function(g) {
    obj <- .np_conditional_eval_selected(b, tx, ty, g["x"], g["y"], cdf = TRUE,
      gradients = TRUE, categorical.effects = FALSE, gradient.order = 1L,
      se = TRUE, allow.external = TRUE, projection.request = 4L)
    pr <- attr(obj, ".np.conditional.projection", exact = TRUE)
    cbind(as.numeric(fitted(obj)), as.numeric(gradients(obj)),
          as.numeric(se(obj)), as.numeric(gradients(obj, se = TRUE)),
          unname(attr(pr, ".np.fit.precision", exact = TRUE)))
  }
  for (tree in c(FALSE, TRUE)) {
    options(np.tree = tree)
    batch <- evaluate(grid)
    singles <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i)
      evaluate(grid[i, , drop = FALSE])))
    expect_identical(batch, singles)
    expect_true(all(is.finite(batch)) && all(batch[, 5L] == 0))
  }
})
