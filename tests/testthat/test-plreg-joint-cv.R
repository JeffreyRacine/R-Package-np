test_that("joint CV retains the common delete-one slope through fitting and selection", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(76829)
  n <- 72L
  d <- data.frame(a = runif(n), b = runif(n),
                  u = factor(sample.int(3, n, TRUE)), o = ordered(sample.int(3, n, TRUE)))
  d$x <- d$a + rnorm(n, sd = .25)
  d$y <- .7*d$x + sin(4*d$a) + d$b^2 + as.integer(d$u)/3 + rnorm(n, sd = .3)
  rhs <- cbind(d$y, d$x)
  oracle <- function(h, degree, basis, kernel, delete) {
    t(vapply(seq_len(n), function(i) {
      j <- if (delete) seq_len(n)[-i] else seq_len(n)
      a <- d$a[j] - d$a[i]
      b <- d$b[j] - d$b[i]
      K <- switch(kernel, gaussian = dnorm, uniform = function(t) as.double(abs(t) < 1),
                  epanechnikov = function(t) pmax(0, 1-t^2/5))
      w <- K(a/h[1])*K(b/h[2])*ifelse(d$u[j]==d$u[i], 1, h[3])*
        h[4]^abs(as.integer(d$o[j])-as.integer(d$o[i]))
      W <- cbind(1, b)
      if (degree >= 1L) W <- cbind(W, a)
      if (degree >= 2L) W <- cbind(W, a^2)
      if (basis != "additive" && degree >= 2L) W <- cbind(W, a*b)
      if (basis == "tensor" && degree >= 2L) W <- cbind(W, a^2*b)
      qr.coef(qr(W*sqrt(w)), rhs[j,,drop=FALSE]*sqrt(w))[1L,]
    }, numeric(2L)))
  }
  h <- c(.48,.57,.35,.42)
  opts <- list(formula = y ~ x | a+b+u+o, data = d, plmethod = "joint.cv",
               regtype = "lp", ukertype = "liracine", okertype = "liracine")
  compare <- function(bw, basis, kernel) {
    fit <- npplreg(bw)
    widths <- bw$smoother$bw
    degree <- bw$smoother$degree[1L]
    DY <- rhs - oracle(widths, degree, basis, kernel, TRUE)
    beta <- unname(qr.coef(qr(DY[,2L,drop=FALSE]), DY[,1L]))
    full <- oracle(widths, degree, basis, kernel, FALSE)
    expected <- d$x*beta + full[,1L] - full[,2L]*beta
    expect_equal(unname(coef(fit)), beta, tolerance = 1e-9)
    expect_equal(fitted(fit), expected, tolerance = 1e-9)
    expect_equal(fit$fval, mean((DY[,1L]-DY[,2L]*beta)^2), tolerance = 1e-10)
    fit
  }
  for (basis in c("additive","glp","tensor")) for (bern in c(FALSE,TRUE)) {
    cases <- if (basis == "additive" && !bern) c("gaussian","uniform","epanechnikov") else "gaussian"
    for (kernel in cases) {
      args <- c(opts, list(bws = h, bandwidth.compute = FALSE, degree = c(2L,1L),
                           basis = basis, bernstein.basis = bern, ckertype = kernel))
      bw <- do.call(npplregbw, args)
      fit <- compare(bw, basis, kernel)
    }
  }
  expect_equal(predict(fit, newdata = d[c(8,3,8),]), fitted(fit)[c(8,3,8)], tolerance=1e-10)
  expect_error(vcov(fit), "inference")
  expect_error(npplreg(bw, plmethod="robinson"), "conflicts")
  shifted <- d
  shifted$y <- shifted$y + 2*d$x
  expect_equal(unname(coef(npplreg(bw, data=shifted))), unname(coef(fit))+2, tolerance=1e-10)
  args <- c(opts, list(nomad = TRUE, degree.min = c(0L,1L), degree.max = c(2L,1L),
                        basis = "additive", bernstein.basis = FALSE,
                        nomad.opts = list(MAX_BB_EVAL = 15L)))
  selected <- do.call(npplregbw, args)
  certified <- compare(selected, "additive", "gaussian")
  expect_true(selected$search$evaluations > 1L)
  expect_equal(selected$search$objective, certified$fval, tolerance=1e-12)
})
