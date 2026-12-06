test_that("index refits honor the resolved optimizer after the original call", {
  choose <- .np_plot_index_optimizer
  expect_identical(choose(list(beta = numeric(7L))), "Nelder-Mead")
  expect_identical(choose(list(beta = numeric(8L), pomethod = "NA")), "BFGS")
  expect_identical(choose(list(beta = numeric(2L), pomethod = "CG")), "CG")
  expect_error(choose(list(pomethod = "unknown")), "Unsupported saved optimizer")

  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(61364L)
  d <- data.frame(a = rnorm(75L), b = rnorm(75L))
  d$y <- sin(d$a - .42 * d$b) + rnorm(75L, sd = .4)
  threshold <- 2L
  bw <- npindexbw(y ~ a + b, data = d, nmulti = 1L, regtype = "ll",
                  optim.method = "auto", optim.threshold = threshold)
  threshold <- 8L
  expect_identical(bw[["pomethod"]], "BFGS")
  before <- .Random.seed
  saved <- plot(bw, errors = "bootstrap", bootstrap = "wild",
                direction.refit = TRUE, center = "bias-corrected", band = "simultaneous",
                neval = 5L, B = 99L, random.seed = 71L, output = "data")
  expect_identical(.Random.seed, before)
  expect_true(any(grepl("BFGS", capture.output(print(summary(saved))), fixed = TRUE)))
  expect_true(any(grepl("of 75 refits", capture.output(print(summary(saved))), fixed = TRUE)))
  explicit <- plot(bw, errors = "bootstrap", bootstrap = "wild",
                   direction.refit = TRUE, center = "bias-corrected", band = "simultaneous",
                   interval = "asymmetric-sd", neval = 5L, B = 99L,
                   random.seed = 71L, output = "data")
  expect_identical(.Random.seed, before)
  reports <- function(p) any(grepl("pooled", capture.output(print(summary(p)))))
  expect_true(reports(saved))
  expect_false(reports(explicit))
  a <- saved$panels[[1L]]
  b <- explicit$panels[[1L]]
  expect_identical(a$values, b$values)
  expect_true(all(a$intervals$lower <= b$intervals$lower))
  expect_true(all(a$intervals$upper >= b$intervals$upper))

  args <- list(x = bw, gradients = TRUE, errors = "bootstrap", direction.refit = TRUE, center = "bias-corrected",
               band = "simultaneous", neval = 5L, B = 99L, random.seed = 71L, output = "data")
  slopes <- do.call(plot, args)
  primary <- do.call(plot, c(args, list(interval = "asymmetric-sd")))
  expect_identical(.Random.seed, before)
  expect_true(reports(slopes))
  expect_false(reports(primary))
  expect_true(any(bw[["beta"]] < 0))
  reference <- slopes$inference[[1L]]$variance_reference
  expect_identical(reference$direction, bw[["beta"]])
  expect_true(all(is.finite(reference$se)))
  a <- slopes$panels[[1L]]
  b <- primary$panels[[1L]]
  expect_identical(a$values, b$values)
  expect_true(all(a$intervals$lower <= b$intervals$lower))
  expect_true(all(a$intervals$upper >= b$intervals$upper))
})

test_that("pooled pilot energy includes off-diagonal weights across training blocks", {
  n <- 19L
  P <- matrix(1 / n, n, n)
  P[1L, ] <- diag(n)[1L, ]
  H <- diag(n)[c(1L, n), ]
  y <- seq_len(n)
  map <- .np_plot_structural_pilot_map(H, H, function(i) P[i, , drop = FALSE], y, TRUE)
  residual <- diag(n) - P
  expect_equal(map$rows, H + H %*% residual)
  expect_equal(map$energy, rowSums(residual^2))
  expect_equal(.np_plot_structural_pooled_sd(y - map$fitted, map$energy),
               sqrt(sum((residual %*% y)^2) / sum(residual^2)))
  expect_equal(.np_plot_structural_pooled_sd(numeric(n), map$energy), 0)
})

test_that("refit spread distinguishes unresolved directions and discontinuous weights", {
  inspect <- .np_plot_index_refit_summary
  expect_error(inspect(matrix(.5, 4L), .5, "gaussian"), "did not resolve")
  x <- cbind(c(.5, .5, .7), c(0, 0, 0))
  expect_warning(inspect(x, c(.5, 0), "gaussian"), "constant across refits")
  expect_warning(info <- inspect(x[, 1L, drop = FALSE], .5, "uniform"), "discontinuously")
  expect_identical(info$unchanged, 2L)
  expect_equal(info$refit.sd, stats::sd(x[, 1L]))
})

test_that("fixed-direction limits respect signed effects", {
  original <- list(pointwise = cbind(c(-1, 2), c(3, 4)))
  scale <- .np_plot_index_scale_limits
  expect_equal(scale(original, -2)[[1L]], -2 * original[[1L]][, 2:1])
  expect_equal(scale(original, 0)[[1L]], 0 * original[[1L]])
  expect_equal(scale(original, 2)[[1L]], 2 * original[[1L]])
})

test_that("binary slopes retain deletion limits and identify the extra variance reference", {
  skip_if_not(spawn_mpi_slaves(), "MPI pool unavailable")
  set.seed(9304101L)
  x <- runif(120L, -1, 1)
  X <- data.frame(x = x, v = .25 * x + rnorm(length(x), sd = .6))
  y <- rbinom(length(x), 1L, plogis(.95 * 1.7 * (x - .55 * X$v)))
  b <- npindexbw(xdat = X, ydat = y, method = "kleinspady", nmulti = 1L)
  args <- list(x = b, xdat = X, ydat = y, gradients = TRUE, output = "data",
               direction.refit = TRUE, center = "bias-corrected", band = "simultaneous", neval = 5L,
               errors = "bootstrap", B = 199L, random.seed = 7301L)
  before <- .Random.seed
  protected <- do.call(plot, args)
  explicit <- do.call(plot, c(args, list(interval = "asymmetric-sd")))
  expect_identical(.Random.seed, before)
  reports <- function(p) any(grepl("variance reference of 1/4",
                                   capture.output(print(summary(p))), fixed = TRUE))
  expect_true(reports(protected))
  expect_false(reports(explicit))
  a <- protected$panels[[1L]]
  b <- explicit$panels[[1L]]
  expect_identical(a$values, b$values)
  expect_equal(length(unique(a$values$target_id)), 2L)
  expect_true(all(a$intervals$lower <= b$intervals$lower))
  expect_true(all(a$intervals$upper >= b$intervals$upper))
  args$x <- npindexbw(xdat = X, ydat = y, method = "ichimura", nmulti = 1L)
  expect_true(reports(do.call(plot, args)))
  plain <- do.call(plot, c(args, list(interval = "asymmetric-sd")))
  expect_false(reports(plain))
  expect_true(any(grepl("without a Bernoulli companion", capture.output(print(summary(plain))))))
})
test_that("eligible wild requests refit unless explicitly disabled", {
  set.seed(903847L)
  d <- data.frame(a = runif(85L, -1, 1), b = rnorm(85L, sd = .45))
  d$y <- sin(2 * (d$a - .42 * d$b)) + rnorm(85L, sd = .35)
  b <- npindexbw(y ~ a + b, data = d, regtype = "lp", degree = 1L,
                 bernstein.basis = TRUE, nmulti = 1L)
  args <- list(x = b, errors = "bootstrap", bootstrap = "wild",
               center = "bias-corrected", band = "simultaneous", neval = 5L,
               B = 199L, output = "data", random.seed = 71L)
  seed <- .Random.seed
  old <- do.call(plot, args)
  disabled <- do.call(plot, c(args, list(direction.refit = FALSE)))
  expect_null(disabled$inference[[1L]][["direction_refits"]])
  expect_equal(old$inference[[1L]]$direction_refits$refits,nrow(d))
  new <- do.call(plot, c(args, list(direction.refit = TRUE)))
  expect_equal(new$inference[[1L]]$direction_refits$refits, nrow(d))
  expect_error(do.call(plot, c(args, list(direction.refit = NA))), "TRUE or FALSE")
  expect_error(do.call(plot, c(args, list(.np.structural.training = new.env()))), "unused")
  args$center <- "estimate"
  expect_error(do.call(plot, c(args, list(direction.refit = TRUE))), "bias-corrected")
  expect_identical(.Random.seed, seed)
})
