test_that("narrow local linear derivatives reproduce constants and slopes", {
  x <- data.frame(x = (seq_len(232L) %% 7L)/6)
  y <- cos(4*x$x) + x$x
  e <- x[7L,,drop = FALSE]
  h <- 0.011238872086251689
  w <- dnorm(x$x/h)
  u <- x$x - sum(w*x$x)/sum(w)
  v <- w*u/sum(w*u^2)
  b <- npregbw(xdat = x, ydat = y, regtype = "ll", bws = h,
               bandwidth.compute = FALSE)
  H <- npreghat(bws = b, txdat = x, exdat = e, output = "matrix", s = 1L)
  f <- npreg(bws = b, txdat = x, tydat = y, exdat = e, gradients = TRUE)
  expect_lt(max(abs(as.numeric(H) - v)), 1e-10)
  expect_lt(abs(sum(H)), 1e-10)
  expect_lt(abs(sum(H*x$x) - 1), 1e-10)
  expect_lt(abs(as.numeric(gradients(f)) - sum(v*y)), 1e-10)
  dyadic <- round(4096*y)/4096
  near <- 0.020675640674776296
  wn <- dnorm(x$x/near)
  un <- x$x - sum(wn*x$x)/sum(wn)
  slope <- sum(wn*un*(dyadic - dyadic[7L]))/sum(wn*un^2)
  bn <- npregbw(xdat = x, ydat = dyadic, regtype = "ll", bws = near,
                bandwidth.compute = FALSE)
  shifted <- npreg(bws = bn, txdat = x, tydat = dyadic + 2^23, exdat = e,
                   gradients = TRUE, se = FALSE)
  expect_lt(abs(as.numeric(gradients(shifted)) - slope), 1e-8)
})

test_that("local polynomial derivatives respect the weights of repeated sites", {
  old <- options(np.tree = FALSE, np.messages = FALSE, np.profile.compress = TRUE)
  on.exit(options(old), add = TRUE)
  i <- seq_len(232L)
  site <- i %% 7L
  y <- cos(.4 * i) + site
  # For these two bandwidths the full Gaussian derivative rows agree
  # with the nearest line or one-sided quadratic to within 1e-12.
  for (degree in 1:2) {
    at <- if (degree == 1L) 11L else c(0L, 49L)
    h <- c(.011239433143396475, .04144579959820657)[degree]
    x <- data.frame(x = site / 6)
    e <- data.frame(x = at / 49)
    x$f <- factor(i %% 3L)
    e$f <- factor((at + 1L) %% 3L, levels = levels(x$f))
    b <- if (degree == 1L)
      npregbw(xdat = x, ydat = y, bws = c(h, .17), regtype = "ll",
              ukertype = "aitchisonaitken", bandwidth.compute = FALSE) else
      npregbw(xdat = x, ydat = y, bws = c(h, .17), regtype = "lp",
              degree = degree, degree.select = "manual", bernstein.basis = TRUE,
              ukertype = "aitchisonaitken", bandwidth.compute = FALSE)
    expected <- t(vapply(seq_along(at), function(k) {
      weight <- ifelse(x$f == e$f[k], 1 - .17, .17 / 2)
      # Grid spacing is 1/6. Split each derivative coefficient among donors.
      coef <- if (degree == 1L) c(0, -6, 6, 0, 0, 0, 0) else
        c(-9, 12, -3, 0, 0, 0, 0)
      if (at[k] == 49L) coef <- -rev(coef)
      coef[site + 1L] * weight / stats::ave(weight, site, FUN = sum)
    }, numeric(length(i))))
    H <- npreghat(bws = b, txdat = x, exdat = e, output = "matrix", s = 1L)
    applied <- npreghat(bws = b, txdat = x, exdat = e, output = "apply", y = y, s = 1L)
    fit <- npreg(bws = b, txdat = x, tydat = y, exdat = e, gradients = TRUE, se = TRUE)
    target <- drop(expected %*% y)
    expect_identical(dim(H), dim(expected))
    expect_lt(max(abs(H - expected)), 1e-8)
    expect_lt(max(abs(drop(applied) - target)), 1e-8)
    expect_lt(max(abs(fit$grad[, 1L] - target)), 1e-8)
    if (degree == 2L) {
      # Independent HC0 check by centered weighted QR. All training
      # fits at this quadratic bandwidth have full numerical rank.
      residual <- vapply(i, function(k) {
        z <- site - site[k]
        w <- exp(-.5 * (z / (6 * h))^2) * ifelse(x$f == x$f[k], 1 - .17, .17 / 2)
        Q <- qr(cbind(1, z, z^2) * sqrt(w), LAPACK = TRUE)
        a <- backsolve(qr.R(Q), c(1, 0, 0)[Q$pivot], transpose = TRUE)
        row <- drop(qr.Q(Q) %*% a) * sqrt(w)
        (y[k] - sum(row * y)) / sqrt(sum(((i == k) - row)^2))
      }, numeric(1L))
      slope.se <- sqrt(drop(expected^2 %*% residual^2))
      expect_lt(max(abs(fit$gerr[, 1L] - slope.se)), 1e-8)
    }
  }
})
