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

test_that("joint CV distinguishes a reproduced regressor from nearby identified variation", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(40)
  n <- 100L
  z <- sort(runif(n))
  u <- factor(rep(letters[1:2], n/2L))
  noise <- rnorm(n)
  y <- rnorm(n)
  fit <- function(x, degree, lambda)
    npplreg(txdat = x, tydat = y, tzdat = data.frame(z, u),
            plmethod = "joint.cv", bws = c(.16, lambda), regtype = "lp",
            degree = degree, basis = "additive")
  expect_error(fit(z, 1L, .35), class = "np_pljoint_invalid")
  cell <- z^2 * as.integer(u)
  expect_error(fit(cell, 2L, 0), class = "np_pljoint_invalid")
  expect_true(is.finite(coef(fit(cell, 2L, .35))))
  # An alias can involve several slope columns even when each column
  # individually has substantial variation outside the nuisance space.
  x <- data.frame(a = noise, b = .3*noise - 1.5*z)
  expect_error(fit(x, 1L, .35), class = "np_pljoint_invalid")
  x$b <- x$b + 1e-7*rnorm(n)
  expect_true(all(is.finite(coef(fit(x, 1L, .35)))))
  x$a <- 1e-12*x$a
  expect_true(all(is.finite(coef(fit(x, 1L, .35)))))
})

test_that("joint CV checks local support and weakly identified search winners", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(1)
  m <- 80L
  d <- data.frame(a = c(runif(m), runif(m, 3, 4)), b = rnorm(2L*m))
  d$x1 <- rnorm(2L*m) + d$b
  d$x2 <- as.double(d$a > 2)
  d$y <- d$x1 + .5*d$x2 + sin(d$a) + rnorm(2L*m, sd = .3)
  f <- y ~ x1 + x2 | a + b
  fixed <- function(h, kernel, data = d)
    npplreg(f, data = data, bws = h, plmethod = "joint.cv", ckertype = kernel)
  expect_error(fixed(c(.9, 3), "uniform"), class = "np_pljoint_invalid")
  expect_error(npplregbw(f, data = d, plmethod = "joint.cv"),
               "weakly identified slopes", class = "np_pljoint_invalid")
  d$x2 <- d$x2 + 1e-5*rnorm(2L*m)
  control <- fixed(c(.9, 3), "uniform")
  expect_gt(control$diagnostics$identification.ratio, sqrt(.Machine$double.eps))
  expect_identical(control$diagnostics$ridge.rows, 0L)
  expect_true(all(is.finite(coef(control))))
})

test_that("the final slope reports rank lost on ridged delete-one rows", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(1)
  m <- 80L
  d <- data.frame(a = c(runif(m), runif(m, 3, 4)), b = rnorm(2L*m))
  d$x1 <- rnorm(2L*m) + d$b
  d$y <- d$x1 + sin(d$a) + rnorm(2L*m, sd = .3)
  # Each column varies on clean rows. Only their difference is reproduced.
  d$x2 <- d$x1 + ifelse(d$a < 2, 2*(d$a - .5), -3*(d$a - 3.5))
  tuning <- function(data, search) {
    args <- list(formula = y ~ x1+x2 | a+b, data = data, bws = c(.25, .9),
                 ckertype = "uniform", regtype = "ll", plmethod = "joint.cv",
                 bandwidth.compute = search)
    if (search) {
      args$nmulti <- 1L
      args$nomad.opts <- list(MAX_BB_EVAL = 1L)
    }
    do.call(npplregbw, args)
  }
  for (offset in c(0, 1e9)) {
    moved <- d
    moved$x2 <- moved$x2 + offset
    expect_warning(fit <- npplreg(tuning(moved, FALSE)), "only by ridged delete-one rows")
    expect_identical(fit$diagnostics$rank.without.ridge, 1L)
    expect_identical(fit$diagnostics$ridge.rows, 1L)
    expect_true(all(is.finite(coef(fit))))
    expect_error(tuning(moved, TRUE), "only by ridged delete-one rows", class = "np_pljoint_invalid")
  }
  d$x2 <- d$x2 + rnorm(2L*m, sd = .01)
  expect_no_warning(control <- npplreg(tuning(d, FALSE)))
  selected <- tuning(d, TRUE)
  expect_identical(control$diagnostics$ridge.rows, 1L)
  expect_identical(control$diagnostics$rank.without.ridge, 2L)
  expect_equal(selected$search$diagnostics, control$diagnostics)
  expect_equal(selected$search$objective, control$fval, tolerance = 1e-12)
})

test_that("joint NN CV uses the deleted sample for radii and keeps integer counts", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.extendednn = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(76831)
  n <- 52L
  d <- data.frame(z = runif(n), u = factor(sample.int(2, n, TRUE)), x = rnorm(n))
  d$z[2:4] <- d$z[1L]
  d$y <- d$x + sin(5*d$z) + rnorm(n, sd = .25)
  rhs <- as.matrix(d[c("y", "x")])
  external <- d[c(8L, 2L, 8L), ]
  k <- 12L
  for (kind in c("generalized_nn", "adaptive_nn")) {
    # Physical deletion and an independently solved local quadratic.
    row <- function(i, frame, mode) {
      donors <- if (mode == "delete") seq_len(n)[-i] else seq_len(n)
      center <- frame$z[i]
      if (kind == "generalized_nn") {
        support <- if (mode == "training") donors[-i] else donors
        h <- sort(abs(d$z[support] - center))[k]
      } else {
        h <- vapply(donors, function(j)
          sort(abs(d$z[donors[donors != j]] - d$z[j]))[k], 0.0)
      }
      delta <- d$z[donors] - center
      w <- dnorm(delta/h) * ifelse(d$u[donors] == frame$u[i], 1, .4)
      if (kind == "adaptive_nn") w <- w/h
      qr.coef(qr(cbind(1, delta, delta^2)*sqrt(w)), rhs[donors, , drop = FALSE]*sqrt(w))[1L, ]
    }
    rows <- function(frame, mode)
      t(vapply(seq_len(nrow(frame)), row, numeric(2L), frame = frame, mode = mode))
    D <- rhs - rows(d, "delete")
    beta <- sum(D[, 1L]*D[, 2L])/sum(D[, 2L]^2)
    args <- list(formula = y ~ x | z+u, data = d, plmethod = "joint.cv", regtype = "lp",
                 degree = 2L, ukertype = "liracine", bwtype = kind, bws = c(k, .4))
    bw <- do.call(npplregbw, c(args, list(bandwidth.compute = FALSE)))
    fit <- npplreg(bw)
    expect_equal(unname(coef(fit)), beta, tolerance = 1e-10)
    expect_equal(fit$fval, mean((D[, 1L] - beta*D[, 2L])^2), tolerance = 1e-10)
    expect_equal(fit$g, drop(rows(d, "training") %*% c(1, -beta)), tolerance = 1e-9)
    pred <- external$x*beta + drop(rows(external, "external") %*% c(1, -beta))
    expect_equal(unname(predict(fit, newdata = external)), unname(pred), tolerance = 1e-9)
    selected <- do.call(npplregbw, c(args, list(nmulti = 1L, nomad.opts = list(MAX_BB_EVAL = 1L))))
    expect_equal(unname(selected$smoother$bw), c(k, .4))
    expect_equal(unname(selected$search$bandwidth.bounds$upper[1L]), as.double(n - 2L))
    expect_equal(selected$search$objective, fit$fval, tolerance = 1e-12)
    d2 <- d
    d2$y <- d$y + 2*d$x
    refit <- npplreg(selected, data = d2)
    expect_identical(refit$bws$smoother$type, kind)
    expect_equal(unname(coef(refit)), beta + 2, tolerance = 1e-10)
    args$bws[1L] <- 2
    expect_error(npplreg(do.call(npplregbw, c(args, list(bandwidth.compute = FALSE)))),
                 class = "np_nn_zero_radius")
    args$bws[1L] <- 2.5
    expect_error(do.call(npplregbw, args), "integer neighbour counts")
  }
})

test_that("joint identification and predictions are invariant to the origin of X", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(41)
  d <- data.frame(z = runif(90), x = rnorm(90))
  d$y <- d$x + cos(2*d$z) + rnorm(90, sd = .2)
  f <- y ~ x | z
  fit <- function(data) npplreg(f, data = data, plmethod = "joint.cv", regtype = "ll")
  ref <- fit(d)
  aliased <- d
  aliased$x <- aliased$z + 1e9
  expect_error(npplreg(f, data = aliased, bws = .2, regtype = "ll", plmethod = "joint.cv"),
               class = "np_pljoint_invalid")
  expect_error(fit(aliased), "rank deficient")
  moved <- d
  moved$x <- moved$x + 1e9
  translated <- fit(moved)
  expect_equal(coef(translated), coef(ref), tolerance = 2e-6)
  expect_equal(translated$diagnostics$identification.ratio,
               ref$diagnostics$identification.ratio, tolerance = 1e-5)
  expect_equal(predict(translated, newdata = moved), fitted(ref), tolerance = 1e-5)
  expect_equal(translated$g + 1e9*unname(coef(translated)), ref$g, tolerance = 1e-5)
})

test_that("joint native prediction and residual extractors retain the training roles", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(211)
  price <- rnorm(50)
  area <- runif(50)
  y <- price + cos(area) + rnorm(50)
  bw <- npplregbw(xdat = price, ydat = y, zdat = area, bws = .22,
                  bandwidth.compute = FALSE, plmethod = "joint.cv")
  frame <- data.frame(price, area, y)
  form <- y ~ price | area
  positional <- npplreg(form, frame, bws = .22, plmethod = "joint.cv")
  expect_equal(unname(coef(positional)), unname(coef(npplreg(bw))))
  expect_identical(bw$xnames, "price")
  expect_identical(bw$znames, "area")
  fit <- npplreg(bw, residuals = FALSE)
  i <- c(7L, 3L, 7L)
  expect_equal(predict(fit, newdata = data.frame(area = area[i], price = price[i])),
               fitted(fit)[i])
  expect_equal(residuals(fit), y - fitted(fit))
  result <- nppltest(fit, bw.method = "object", integration = "exact",
                     B = 9L, random.seed = 291L)
  h <- npplreghat(bw, output = "matrix")
  design <- data.frame(price, area)
  A <- .pltest_angles(design, FALSE)
  e <- y - drop(h %*% y)
  expect_equal(result$statistic, drop(crossprod(e, A %*% e)), tolerance = 1e-10)
  expect_equal(unname(result$bandwidths), matrix(.22))
  expect_identical(rownames(result$bandwidths), "shared")
  sun <- nppltest(fit, bw.method = "sun", integration = "exact", B = 9L)
  expect_identical(sun$n, length(y))
  expect_length(sun$bootstrap, 9L)
})

test_that("a concentrated tensor polynomial agrees with literal weighted QR", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(20261129L)
  n <- 150L
  a <- runif(n, -1, 2)
  b <- rnorm(n)
  z <- data.frame(a, b)
  x <- rnorm(n)
  y <- x + sin(a) + rnorm(n)
  h <- c(1.1, 1.4)
  rhs <- cbind(y, x)
  at <- function(query, omit = NULL) {
    t(vapply(seq_len(nrow(query)), function(i) {
      u <- (a - query$a[i]) / h[1L]
      v <- (b - query$b[i]) / h[2L]
      keep <- abs(u) < 1 & abs(v) < 1
      if (length(omit)) keep[omit[i]] <- FALSE
      design <- do.call(cbind, lapply(0:2, function(k)
        cbind(1, u, u^2, u^3) * v^k))
      qr.coef(qr(design[keep, , drop = FALSE]), rhs[keep, , drop = FALSE])[1L, ]
    }, numeric(2L)))
  }
  deleted <- rhs - at(z, seq_len(n))
  beta <- drop(crossprod(deleted[, 2L], deleted[, 1L]) / crossprod(deleted[, 2L]))
  full <- at(z)
  for (bern in c(FALSE, TRUE)) {
    fit <- npplreg(txdat = x, tydat = y, tzdat = z, bws = h, plmethod = "joint.cv",
                   regtype = "lp", degree = c(3L, 2L), basis = "tensor",
                   bernstein.basis = bern, ckertype = "uniform")
    expect_equal(unname(coef(fit)), beta, tolerance = 1e-9)
    expect_equal(fit$fval, mean((deleted[, 1L] - beta*deleted[, 2L])^2), tolerance = 1e-9)
    expect_equal(fit$g, full[, 1L] - beta*full[, 2L], tolerance = 1e-9)
    ez <- z[c(15L, 40L, 15L), ]
    ez$a <- ez$a + .015
    expected <- at(ez)
    expect_equal(predict(fit, exdat = rep(1, 3L), ezdat = ez),
                 beta + expected[, 1L] - beta*expected[, 2L], tolerance = 1e-9)
  }
  z$a[1L] <- 100
  expect_error(npplreg(txdat = x, tydat = y, tzdat = z, bws = h, plmethod = "joint.cv",
                       regtype = "ll", ckertype = "uniform"), class = "np_pljoint_invalid")
})

test_that("joint NOMAD and supplied bandwidths use the same factor support", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(31)
  x <- rnorm(54)
  y <- 2*x + rnorm(54)
  z <- data.frame(group = factor(rep(1:3, 18L), levels = 1:4), value = runif(54))
  b <- npplregbw(xdat = x, ydat = y, zdat = z, plmethod = "joint.cv",
                 bwscaling = TRUE, nomad.opts = list(MAX_BB_EVAL = 10L))
  expect_equal(unname(b$search$bandwidth.bounds$upper["group"]), .75)
  i <- seq_len(45L)
  refit <- npplreg(b, txdat = x[i], tydat = y[i], tzdat = z[i, ])
  expect_null(refit$bws$search)
  expect_identical(refit$bws$selection.search, b$search)
})

test_that("explicit Robinson retains replayable formula and bandwidth calls", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(331)
  d <- data.frame(x = rnorm(40), z = runif(40), y = rnorm(40))
  f <- y ~ x | z
  b <- npplregbw(f, data = d, nmulti = 1)
  implicit <- npplreg(b)
  explicit <- npplreg(b, plmethod = "robinson")
  expect_identical(explicit$call[[2L]], quote(b))
  expect_equal(coef(explicit), coef(implicit))
  direct <- npplreg(f, data = d, nmulti = 1, plmethod = "robinson")
  expect_identical(direct$call[[2L]], quote(f))
  expect_identical(direct$bws$call$formula, quote(f))
})

test_that("sparse joint tensor fits apply the ridge in the requested coordinates", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(213)
  z <- expand.grid(a = 6 + (0:9)/9, b = 3 + (0:7)/7)
  x <- rnorm(nrow(z))
  y <- sin(z$a) + x + rnorm(nrow(z))
  h <- c(.13, .16)
  rhs <- cbind(y, x)
  for (bern in c(FALSE, TRUE)) {
    bw <- npplregbw(xdat = x, ydat = y, zdat = z, plmethod = "joint.cv",
                    bandwidth.compute = FALSE, bws = h, regtype = "lp",
                    ckertype = "uniform", degree = c(2L, 2L), basis = "tensor",
                    bernstein.basis = bern)
    smooth <- .np_pljoint_apply(bw$smoother, z, rhs, folds = seq_len(nrow(z)))
    penalty <- attr(smooth, "ridge.used")
    expect_true(all(penalty > 0))
    expect_warning(fit <- npplreg(bw), "only by ridged delete-one rows")
    expect_identical(fit$diagnostics$ridge.rows, sum(penalty > 0))
    expect_identical(fit$diagnostics$rank.without.ridge, 0L)
    design <- W.lp(z, degree = c(2L, 2L), basis = "tensor", bernstein.basis = bern)
    k <- ncol(design)
    for (i in c(1L, 15L, 40L)) {
      w <- .25 * (abs(z$a - z$a[i]) < h[1L]) * (abs(z$b - z$b[i]) < h[2L])
      w[i] <- 0
      expect_gt(penalty[i], 0)
      anchor <- matrix(0, k, ncol(rhs))
      anchor[1L, ] <- drop(crossprod(w, rhs)) / sum(w)
      a <- rbind(design * sqrt(w), sqrt(penalty[i]) * diag(k))
      b <- rbind(rhs * sqrt(w), sqrt(penalty[i]) * anchor)
      expected <- drop(design[i, , drop = FALSE] %*% qr.coef(qr(a, LAPACK = TRUE), b))
      expect_equal(unname(smooth[i, ]), unname(expected), tolerance = 1e-9)
    }
  }
})

test_that("joint gathers preserve public root and worker results under ordinary GC", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  result <- .npRmpi_bcast_cmd_expr(quote(local({
    rank <- mpi.comm.rank(1L)
    gather <- npRmpi:::.npRmpi_gather_object
    environment(gather) <- new.env(parent = environment(gather))
    environment(gather)$gc <- function(...) stop("joint gather forced garbage collection")
    payload <- list(rank = rank, missing = NULL, bytes = as.raw(0:10))
    got <- gather(payload, 0L, 1L, simplify = FALSE)
    reference <- npRmpi:::mpi.gather.Robj(payload, simplify = FALSE)
    stopifnot(identical(got, reference))
    if (!rank) stopifnot(identical(vapply(got, "[[", integer(1), "rank"), 0:1))
    TRUE
  })), comm = 1L, caller.execute = TRUE)
  expect_true(isTRUE(result))
})

test_that("joint CV enforces canonical LC and LL polynomial controls", {
  d <- data.frame(z = seq_len(40), x = rep(1:4, 10), y = rep(7:11, 8))
  f <- y ~ x | z
  fixed <- function(regtype, ...)
    npplregbw(f, data = d, bws = .28, bandwidth.compute = FALSE,
              plmethod = "joint.cv", regtype = regtype, ...)
  expect_error(fixed("lc", degree = 2L), "does not accept")
  expect_error(fixed("ll", degree = 2L), "canonical LP")
  expect_error(fixed("ll", basis = "tensor"), "canonical basis")
  expect_error(fixed("ll", bernstein.basis = TRUE), "canonical bernstein")
  expect_equal(fixed("ll", degree = 1L, basis = "glp")$smoother$bw,
               fixed("ll")$smoother$bw)
})

test_that("NOMAD recovers from empty supports and respects an explicit budget", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(963)
  z <- c(seq(0, 1, length.out = 48L), 60)
  x <- rnorm(length(z))
  y <- x + sin(z) + rnorm(length(z))
  select <- function(kernel, ...)
    npplregbw(xdat = x, ydat = y, zdat = z, plmethod = "joint.cv", ckertype = kernel, ...)
  for (kernel in c("uniform", "gaussian")) {
    b <- select(kernel)
    expect_true(b$search$recovery.used)
    expect_length(b$search$starts, 2L)
    expect_equal(b$search$objective, npplreg(b)$fval)
  }
  expect_error(select("uniform", nomad.opts = list(MAX_BB_EVAL = 5L)),
               "no admissible bandwidth.*zero effective mass")
})

test_that("a singleton joint NN search certifies the sole candidate", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.extendednn = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  d <- data.frame(x = c(1, .4, .7, -1), y = c(1.1, .2, 2, .4), z = c(0, .3, .7, 1))
  for (type in c("generalized_nn", "adaptive_nn")) {
    bw <- npplregbw(y ~ x | z, data = d, regtype = "ll", bwtype = type,
                    plmethod = "joint.cv", nmulti = 3L)
    fixed <- npplreg(y ~ x | z, data = d, regtype = "ll", bwtype = type,
                     plmethod = "joint.cv", bws = 2)
    expect_identical(bw$search$free.coordinates, integer())
    expect_length(bw$search$starts, 0L)
    expect_identical(bw$search$evaluations, 1L)
    expect_true(bw$search$certified)
    expect_equal(npplreg(bw)$coef, fixed$coef)
    expect_equal(bw$search$objective, fixed$fval)
  }
})

test_that("joint NN polynomial rows retain precision with strongly graded donor weights", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(6021)
  n <- 110L
  a <- runif(n, -1, 2)
  a[2:4] <- a[1]
  a[20:34] <- round(a[20:34], 1)
  a[60] <- a[61]
  b <- rnorm(n)
  b[7:8] <- b[6]
  b[40:47] <- round(b[40:47], 1)
  u <- factor(sample(c("red", "green", "blue"), n, TRUE, prob = c(.5, .3, .2)))
  o <- ordered(sample(1:3, n, TRUE))
  x1 <- .6*a - .4*b + .3*(u == "red") + rnorm(n, sd = .5)
  x2 <- as.double(runif(n) < plogis(a - .5*as.integer(o) + 1))
  y <- 1.2*x1 - .8*x2 + sin(2*a) + .5*b^2 + c(0, .4, -.3)[as.integer(u)] +
    .2*as.integer(o) + rnorm(n, sd = .3)
  z <- data.frame(a, b, u, o)
  d <- data.frame(y, x1, x2, z)
  rhs <- scale(cbind(y, x1, x2), center = TRUE, scale = FALSE)
  # Literal deletion and 85/110-digit WLS agree on these unpenalized rows.
  target <- rbind(c(-935.5319658690399, -523.4182710708199, 574.8577464952584),
                  c(.7516460709900583, 1.541328459628809, -.04228449129393014))
  for (tree in c(FALSE, TRUE)) {
    options(np.tree = tree)
    bw <- npplregbw(y ~ x1+x2 | a+b+u+o, data = d, plmethod = "joint.cv",
                    bws = c(6,7,.05,.1), bandwidth.compute = FALSE, bwtype = "generalized_nn",
                    regtype = "lp", degree = c(2,2), basis = "tensor", bernstein.basis = FALSE)
    rows <- .np_pljoint_apply(bw$smoother, z, rhs, folds = c(3L,30L))
    expect_true(max(abs(rows-target)) < 2e-8)
    fit <- npplreg(bw)
    expect_true(max(abs(coef(fit)-c(.746326684801861,-.940644424215533))) < 3e-10)
    expect_true(abs(fit$fval-12.52076621382913) < 3e-9)
  }
})

test_that("automatic joint NN starts recover from ties on the ordinary count domain", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.extendednn = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(9722)
  d <- data.frame(a = c(rep(0,44), seq(.1,1,length.out=36)), x = rnorm(80))
  d$y <- 1.2*d$x + sin(2*d$a) + rnorm(80, sd=.27)
  for (type in c("generalized_nn", "adaptive_nn")) {
    args <- list(formula=y~x|a, data=d, regtype="ll", bwtype=type, plmethod="joint.cv")
    bw <- do.call(npplregbw, args)
    expect_true(bw$search$certified && bw$search$recovery.used)
    expect_gt(bw$search$recovery.evaluations, 0L)
    expect_gte(bw$smoother$bw[1L], 44)
    expect_equal(npplreg(bw)$fval, bw$search$objective)
    expect_error(do.call(npplregbw, c(args, list(nomad.opts=list(MAX_BB_EVAL=1L)))),
                 "no admissible bandwidth")
    expect_error(do.call(npplregbw, c(args,list(bws=2))), "no admissible bandwidth")
  }
})

test_that("extra joint NN starts retain a supported recovery and saturated tuning is visible", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.extendednn=TRUE, np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  set.seed(12)
  n <- 36L
  a <- runif(n)
  b <- round(rnorm(n),1)
  x <- a+b+rnorm(n)
  v <- rnorm(n)+a
  d <- data.frame(y=x+v+cos(4*a)+b^2+rnorm(n,sd=.3),x,v,a,b)
  search <- function(starts)
    npplregbw(y~x+v|a+b,data=d,plmethod="joint.cv",
              bwtype="generalized_nn",regtype="ll",ckertype="uniform",nmulti=starts)
  single <- search(1L)$search
  multi <- search(5L)$search
  expect_true(single$recovery.used && multi$recovery.used)
  expect_lte(multi$objective, single$objective + 1e-14)
  bw <- npplregbw(y~x+v|a,data=d[1:4,],plmethod="joint.cv",regtype="ll",
                  bws=.4,bandwidth.compute=FALSE)
  expect_warning(fit <- npplreg(bw),"saturate the sample")
  expect_true(fit$diagnostics$saturated)
  expect_lt(fit$fval,1e-22)
  larger <- npplregbw(y~x+v|a,data=d,plmethod="joint.cv",regtype="ll",
                      bws=.4,bandwidth.compute=FALSE)
  expect_false(npplreg(larger)$diagnostics$saturated)
})

test_that("a vanishing external query preserves its supported neighbours", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  set.seed(4)
  n <- 30L
  a <- seq(0,1,length.out=n)
  x <- rnorm(n)+a
  d <- data.frame(y=x+sin(a)+rnorm(n,sd=.2), x,a)
  for (degree in c(0L,1L,3L)) {
    h <- .05
    fit <- npplreg(npplregbw(y~x|a, data=d, regtype="lp", degree=degree,
                bernstein.basis=FALSE, plmethod="joint.cv", bws=h, bandwidth.compute=FALSE))
    grid <- data.frame(x=.3,a=c(.4,1+h*sqrt(2*730),1+h*sqrt(2*700)))
    expect_warning(values <- predict(fit, newdata=grid),"1 row.*\\(2\\).*zero effective mass")
    expect_identical(is.na(as.numeric(values)),c(FALSE,TRUE,FALSE))
    expect_equal(as.numeric(values[-2L]),as.numeric(predict(fit,newdata=grid[-2L,])))
    if (degree == 3L) {
      A <- outer(a,0:degree,"^")
      w <- dnorm((a-grid$a[3])/h)
      w <- w/max(w)
      G <- crossprod(A,w*A)
      penalty <- max(diag(G))/n
      v <- solve(G+diag(penalty,degree+1L), grid$a[3]^(0:degree))
      v[1L] <- v[1L]*(1+penalty/G[1L,1L])
      expected <- grid$x[3]*unname(coef(fit))+sum(w*(A %*% v)*(d$y-d$x*unname(coef(fit))))
      expect_equal(unname(values[3L]),expected,tolerance=1e-9)
    }
  }
})

test_that("an isolated deleted polynomial row keeps a homogeneous ridge at tiny normal mass", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  set.seed(4)
  n <- 31L
  a <- c(seq(0, 1, length.out=30L), 3)
  x1 <- rnorm(n) + a
  x2 <- rnorm(n)
  d <- data.frame(y=x1+x2+sin(a)+rnorm(n,sd=.2), x1,x2,a)
  rhs <- scale(as.matrix(d[c("y","x1","x2")]), TRUE, FALSE)
  for (degree in 3:4) {
    bw <- npplregbw(y~x1+x2|a, data=d, regtype="lp", degree=degree, bernstein.basis=FALSE,
                    plmethod="joint.cv", bws=2/sqrt(2*700), bandwidth.compute=FALSE)
    row <- .np_pljoint_apply(bw$smoother,d["a"],rhs,folds=n)
    A <- outer(a,0:degree,"^")
    weights <- dnorm((a-a[n])/bw$smoother$bw[1])
    weights[n] <- 0
    weights <- weights/max(weights)
    gram <- crossprod(A, weights*A)
    penalty <- max(diag(gram))/n
    target <- solve(gram+diag(penalty,degree+1L),A[n,])
    target[1L] <- target[1L]*(1+penalty/gram[1L,1L])
    oracle <- drop(crossprod(as.vector(weights*(A %*% target)),rhs))
    expect_gt(attr(row,"ridge.used")[1L],0)
    expect_equal(as.numeric(row),unname(oracle),tolerance=1e-10)
    expect_true(is.finite(npplreg(bw)$fval))
  }
})

test_that("subnormal deleted mass rejects one candidate and permits a certified search", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.extendednn = FALSE, np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(1005)
  n <- 60L
  a <- runif(n)
  b <- rnorm(n)
  x1 <- a + .5*b + rnorm(n)
  x2 <- rnorm(n) + a
  d <- data.frame(y = x1 - x2 + sin(4*a) + .5*b^2 + rnorm(n, sd=.3), x1, x2, a, b)
  for (tree in c(FALSE, TRUE)) {
    options(np.tree = tree)
    bad <- npplregbw(y ~ x1+x2 | a+b, data=d, plmethod="joint.cv", bwtype="generalized_nn",
                     regtype="ll", bws=c(2,2), bandwidth.compute=FALSE)
    expect_error(npplreg(bad), class="np_pljoint_invalid")
    good <- npplregbw(y ~ x1+x2 | a+b, data=d, plmethod="joint.cv", bwtype="generalized_nn",
                      regtype="ll")
    expect_true(good$search$certified)
    expect_equal(good$search$objective, npplreg(good)$fval)
  }
  d$a <- c(seq(0, 1, length.out=n-1L), 3)
  for (type in c("lc","ll")) {
    fixed <- npplregbw(y ~ x1+x2 | a, data=d, plmethod="joint.cv", bws=2/sqrt(2*730),
                       regtype=type, bandwidth.compute=FALSE)
    expect_error(npplreg(fixed), class="np_pljoint_invalid")
  }
})

test_that("joint deleted rows cover the sample once across all MPI ranks", {
  for (size in 2:5) for (n in c(1L,3L,17L,60L)) {
    blocks <- lapply(seq_len(size)-1L, function(rank) .np_pljoint_folds(n, rank, size))
    expect_identical(unlist(blocks, use.names=FALSE), seq_len(n))
    expect_lte(diff(range(lengths(blocks))), 1L)
    if (n >= size) expect_true(all(lengths(blocks) > 0L))
  }
})

test_that("uniform joint NN starts recover under extended and ordinary bounds", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages=FALSE)
  on.exit(options(old), add=TRUE)
  old.extended <- getOption("np.extendednn")
  on.exit(options(np.extendednn=old.extended), add=TRUE)
  set.seed(1001)
  n <- 60L
  a <- runif(n)
  b <- rnorm(n)
  x1 <- a + .5*b + rnorm(n)
  x2 <- rnorm(n) + a
  d <- data.frame(y=x1-x2+sin(4*a)+.5*b^2+rnorm(n,sd=.3), x1,x2,a,b)
  for (extended in c(TRUE,FALSE)) {
    options(np.extendednn=extended)
    bw <- npplregbw(y ~ x1+x2 | a+b, data=d, plmethod="joint.cv", bwtype="adaptive_nn",
                    regtype="ll", ckertype="uniform")
    expect_true(bw$search$certified)
    expect_equal(npplreg(bw)$fval,bw$search$objective,tolerance=1e-12)
  }
  d$a <- d$a + 1e4
  bad <- npplregbw(y ~ x1+x2 | a, data=d, plmethod="joint.cv", regtype="lp", degree=2,
                   bernstein.basis=FALSE,bws=.35,bandwidth.compute=FALSE)
  expect_error(npplreg(bad),"centring/scaling continuous predictors")
})

test_that("joint NOMAD honors the regression start controls and outer count", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(76861)
  d <- data.frame(z = runif(48), u = factor(rep(1:3, 16)), x = rnorm(48), y = rnorm(48))
  args <- list(formula = y ~ x | z + u, data = d, plmethod = "joint.cv",
               regtype = "ll", scale.factor.init = .8, scale.factor.init.lower = .9,
               scale.factor.init.upper = 1, dfac.init = .25, lbd.init = .4, hbd.init = .45,
               nomad.opts = list(MAX_BB_EVAL = 2L))
  seed <- .Random.seed
  b <- do.call(npplregbw, args)
  expect_identical(.Random.seed, seed)
  expect_length(b$search$starts, 2L)
  expect_equal(b$search$starts[[1]], c(.8, 2500))
  second <- b$search$starts[[2]]
  expect_true(second[1] >= .9 && second[1] <= 1)
  expect_true(second[2] >= 4000 && second[2] <= 4500)
  expect_identical(b$search$starts, do.call(npplregbw, c(args, list(nmulti = 2L)))$search$starts)
  expect_equal(npplreg(b)$fval, b$search$objective, tolerance = 1e-12)
})

test_that("partially linear bandwidths share the method-aware print and summary report", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(8921)
  n <- 48L
  d <- data.frame(x = rnorm(n), u = rep(0:1, n / 2L),
                  v = rep(0:1, each = n / 2L), z = runif(n))
  d$y <- d$x + d$u + sin(5 * d$z) + rnorm(n)
  f <- y ~ x + factor(u) | factor(v) + z
  r <- npplregbw(f, data = d, plmethod = "robinson", nmulti = 1L)
  j <- npplregbw(f, data = d, plmethod = "joint.cv", nmulti = 1L,
                 nomad.opts = list(MAX_BB_EVAL = 3L))
  for (method in c("robinson", "joint.cv")) {
    bw <- if (method == "robinson") r else j
    expect_identical(bw$plmethod, method)
    compact <- capture.output(printed <- withVisible(print(bw)))
    detail <- capture.output(result <- withVisible(summary(bw)))
    expect_false(printed$visible)
    expect_identical(printed$value, bw)
    for (lines in list(compact, detail)) {
      expect_true(any(grepl(paste("Partially Linear Method (plmethod):", method), lines, fixed = TRUE)))
      expect_true(any(grepl("Formula:", lines, fixed = TRUE)))
      expect_true(any(grepl("Number of Function Evaluations:", lines, fixed = TRUE)))
    }
    expect_false(result$visible)
    if (method == "joint.cv") {
      expect_identical(result$value$search, bw$search)
      expect_true("Joint smoother:" %in% detail)
      expect_true(paste("Objective Function Value:", format(bw$search$objective)) %in% detail)
      expect_false(any(startsWith(detail, "$")))
      expect_true(any(grepl("Lambda Max:", detail, fixed = TRUE)))
      expect_true(any(grepl("Scale Factor:", detail, fixed = TRUE)))
      legacy <- bw
      legacy$bandwidth.scale <- legacy$total.time <- NULL
      recovered <- capture.output(summary(legacy))
      expect_identical(grep("Exp. Var. Name:", recovered, value = TRUE),
                       grep("Exp. Var. Name:", detail, value = TRUE))
    } else {
      expect_true(all(c("y on z:", "x on z:", "factor(u) on z:") %in% trimws(detail)))
      bw$plmethod <- NULL
      expect_identical(capture.output(summary(bw)), detail)
    }
  }
})
