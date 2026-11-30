test_that("adaptive joint rows preserve donor-specific ordered normalization", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.tree = FALSE, np.extendednn = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(61831)
  n <- 48L
  z <- runif(n)
  o <- ordered(rep(1:4, length.out = n))
  u <- factor(sample.int(2, n, replace = TRUE))
  x <- rnorm(n) + z
  y <- sin(4*z) + .7*x + as.integer(o)/3 + rnorm(n, sd = .2)
  d <- data.frame(y, x, z, o, u)
  k <- 10L
  bw <- npplregbw(y ~ x | z+o+u, data = d, plmethod = "joint.cv",
                  bwtype = "adaptive_nn", bws = c(k, .58, .31),
                  regtype = "lp", degree = 2L, bernstein.basis = FALSE,
                  okertype = "racineliyan", ukertype = "liracine",
                  bandwidth.compute = FALSE)
  rhs <- .np_pljoint_rhs(bw$training)
  level <- as.integer(o)
  normalizer <- rowSums(.58^abs(outer(level, 1:4, "-")))
  expected <- t(vapply(seq_len(n), function(i) {
    donors <- seq_len(n)[-i]
    h <- vapply(donors, function(j)
      sort(abs(z[donors[donors != j]] - z[j]))[k], 0.0)
    delta <- z[donors] - z[i]
    w <- dnorm(delta/h)/h * .58^abs(level[donors]-level[i])/normalizer[donors] *
      ifelse(u[donors] == u[i], 1, .31)
    qr.coef(qr(cbind(1, delta, delta^2)*sqrt(w)), rhs[donors,,drop=FALSE]*sqrt(w))[1L,]
  }, numeric(ncol(rhs))))
  actual <- .np_pljoint_apply(bw$smoother, bw$training$z, rhs, folds = seq_len(n))
  expect_equal(as.numeric(actual), as.numeric(expected), tolerance = 1e-11)
  partial <- rhs - expected
  slope <- sum(partial[,1L]*partial[,2L])/sum(partial[,2L]^2)
  fit <- npplreg(bw)
  expect_equal(as.numeric(coef(fit)), slope, tolerance = 1e-11)
  expect_equal(fit$fval, mean((partial[,1L]-slope*partial[,2L])^2), tolerance = 1e-11)
})
