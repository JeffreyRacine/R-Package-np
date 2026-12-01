test_that("joint categorical CV deletes a single occurrence from the weighted fit", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  old <- options(np.messages = FALSE, np.tree = FALSE)
  on.exit(options(old), add = TRUE)
  set.seed(76892)
  n <- 48L
  d <- data.frame(x = rnorm(n), v = rnorm(n),
                  u = factor(sample(letters[1:3], n, TRUE), levels = letters[1:4]),
                  o = ordered(sample(c(1, 3, 6), n, TRUE), levels = c(1, 3, 5, 6)))
  d$y <- d$x + as.integer(d$u) + rnorm(n)
  z <- d[c("o", "u")]
  rhs <- as.matrix(d[c("y", "x", "v")])
  # RLY normalizes over the declared support for each donor, including the
  # unobserved level 5. Aitchison-Aitken likewise retains the fourth level.
  donor <- as.numeric(as.character(d$o))
  norm <- rowSums(.58^abs(outer(donor, c(1, 3, 5, 6), "-")))
  kernel <- function(at) {
    delta <- abs(outer(as.numeric(as.character(at$o)), donor, "-"))
    same <- outer(as.character(at$u), as.character(d$u), "==")
    sweep(.58^delta, 2L, norm, "/") * ifelse(same, .69, .31/3)
  }
  k <- kernel(z)
  diag(k) <- 0
  L <- k / rowSums(k)
  residual <- rhs - L %*% rhs
  x <- residual[, -1L, drop = FALSE]
  beta <- qr.coef(qr(x), residual[, 1L])
  map <- solve(crossprod(x), t(x)) %*% (diag(n) - L)
  new <- d[c(8, 3, 2, 8), ]
  new$o[3L] <- "5"
  new$u[3L] <- "d"
  k <- kernel(new)
  p <- k / rowSums(k)
  h <- p + (as.matrix(new[c("x", "v")]) - p %*% rhs[, -1L]) %*% map

  for (compress in c(TRUE, FALSE)) {
    options(np.categorical.compress = compress)
    bw <- npplregbw(y ~ x + v | o + u, data = d, plmethod = "joint.cv",
                    bwtype = "generalized_nn", regtype = "lp", degree = 0,
                    bws = c(.58, .31), bandwidth.compute = FALSE, okertype = "racineliyan")
    rows <- c(8L, 3L, 2L, 8L)
    actual <- .np_pljoint_apply(bw$smoother, z, rhs, folds = rows)
    expect_equal(as.numeric(actual), as.numeric(L[rows, , drop = FALSE] %*% rhs), tolerance = 1e-11)
    expect_equal(attr(actual, "ridge.used"), numeric(length(rows)))
    fit <- npplreg(bw, se = TRUE, error.variance = 1)
    expect_equal(unname(coef(fit)), unname(beta), tolerance = 1e-11)
    expect_equal(fit$fval, mean((residual[, 1L] - x %*% beta)^2), tolerance = 1e-11)
    expect_equal(unname(vcov(fit)), unname(tcrossprod(map)), tolerance = 1e-11)
    out <- predict(fit, newdata = new, se.fit = TRUE)
    expect_equal(as.numeric(out$fit), as.numeric(h %*% d$y), tolerance = 1e-11)
    expect_equal(as.numeric(out$se.fit), as.numeric(sqrt(rowSums(h*h))), tolerance = 1e-11)
  }

  options(np.categorical.compress = TRUE)
  selected <- npplregbw(y ~ x + v | o + u, data = d, plmethod = "joint.cv",
                        nomad.opts = list(MAX_BB_EVAL = 8L))
  expect_true(selected$search$certified)
  expect_equal(npplreg(selected)$fval, selected$search$objective, tolerance = 1e-12)
  expect_length(plot(selected, output = "data", neval = 3L)$panels, 4L)
  expect_error(npplregbw(y ~ x | u, data = d, plmethod = "joint.cv", regtype = "ll"),
               "requires at least one continuous")
  d$u <- factor(c("only", rep("other", n - 1)))
  fixed <- function(h) npplregbw(y ~ x | u, data = d, plmethod = "joint.cv",
                                  bws = h, bandwidth.compute = FALSE)
  expect_error(npplreg(fixed(0)), "zero effective mass")
  expect_true(is.finite(npplreg(fixed(1e-25))$fval))

  # The second LR kernel is uniform. Its factor of one half matters for
  # the absolute normal-mass cutoff, even though it cancels in a fitted mean.
  d$binary <- factor(rep(1:2, length.out = n))
  tiny <- function(total) npplregbw(y ~ x | u + binary, data = d, plmethod = "joint.cv",
    bws = c(total * .Machine$double.xmin / (n - 1L), 1), ukertype = "liracine",
    bandwidth.compute = FALSE)
  expect_error(npplreg(tiny(1.5)), "zero effective mass")
  expect_true(is.finite(npplreg(tiny(3))$fval))
})

test_that("categorical deletion is invariant to the query partition", {
 old <- options("np.categorical.compress"); on.exit(options(old))
 set.seed(9301)
n<-180L
d<-data.frame(f=factor(sample(9,n,TRUE)),v=factor(sample(9,n,TRUE)),o=ordered(sample(1:9,n,TRUE)),x=rnorm(n),a=rnorm(n))
d$y<-1e7*(d$x-.5*d$a)+.2*as.integer(d$f)+rnorm(n)
b<-npplregbw(y~x+a|f+v+o,data=d,bws=c(.2,.3,.4),bandwidth.compute=FALSE,plmethod="joint.cv")
z<-b$training$z;rhs<-getFromNamespace(".np_pljoint_rhs","npRmpi")(b$training)
subsets<-list(seq_len(n),sample.int(n),sample(seq_len(n),240,TRUE))
for(comp in c(FALSE,TRUE)){
 options(np.categorical.compress=comp)
 rows<-getFromNamespace(".np_pljoint_cat_cache","npRmpi")(z,rhs)
 full<-rows(b$smoother,seq_len(n))
 for(width in c(19L,32L,101L,256L,1431L))for(idx in subsets){
  ref<-full[idx,,drop=FALSE];v<-do.call(rbind,lapply(split(idx,ceiling(seq_along(idx)/width)),function(k)rows(b$smoother,k)))
  expect_identical(as.vector(v), as.vector(ref))
 }
 
}

})
test_that("new ordered RLY queries keep the training donor normalizer", {
  set.seed(7041)
  levels <- c(1, 3, 7)
  o <- ordered(rep(levels, each = 12L), levels = levels)
  d <- data.frame(o = o, y = rnorm(length(o)), x = rnorm(length(o)))
  b <- npplregbw(y ~ x | o, data = d, plmethod = "joint.cv", bws = .4,
                 okertype = "racineliyan", bandwidth.compute = FALSE)
  fit <- npplreg(b, se = TRUE, error.variance = 1)
  at <- data.frame(o = ordered(c(2, 8, 2), levels = c(1, 2, 3, 7, 8)), x = c(.3, .1, .3))
  donor <- as.numeric(as.character(o))
  grid <- as.numeric(as.character(at$o))
  w <- .4^abs(outer(grid, donor, "-"))
  w <- sweep(w, 2L, rowSums(.4^abs(outer(donor, levels, "-"))), "/")
  w <- w / rowSums(w)
  beta <- unname(coef(fit))
  expected <- drop(w %*% (d$y - d$x * beta)) + at$x * beta
  expect_equal(as.numeric(predict(fit, newdata = at)), expected, tolerance = 1e-12)
  expect_true(all(is.finite(predict(fit, newdata = at, se.fit = TRUE)$se.fit)))
})
