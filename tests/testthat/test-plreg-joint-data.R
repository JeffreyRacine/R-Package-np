test_that("response-only joint refits preserve tuning provenance and score held-out outcomes", {
  if (!spawn_mpi_slaves(1L)) skip("MPI pool unavailable")
  on.exit(close_mpi_slaves(force = TRUE), add = TRUE)
  set.seed(69154)
  n <- 44L
  d <- data.frame(x = rnorm(n), z = runif(n), y = exp(rnorm(n)))
  d$z[4L] <- NA
  b <- npplregbw(log(y) ~ x | z, data = d, subset = 2:40, na.action = na.exclude,
                 bws = .23, bandwidth.compute = FALSE, plmethod = "joint.cv")
  retained <- d[setdiff(2:40, 4), ]
  new.y <- rnorm(nrow(retained))
  new.y[3L] <- NA
  j <- npplreg(b, tydat = new.y)
  a <- data.frame(retained, check.names = FALSE)
  a$y <- exp(new.y)
  full <- npplreg(b, data = a)
  expect_equal(unname(coef(j)), unname(coef(full)), tolerance = 1e-11)
  expect_equal(j$fval, full$fval, tolerance = 1e-11)
  expect_equal(fitted(j), fitted(full), tolerance = 1e-11)
  expect_equal(j$bws$training$y, new.y[!is.na(new.y)])
  expect_error(npplreg(b, tydat = new.y, na.action = na.fail), "missing")
  expect_error(npplreg(b, tydat = d$y), "retained")
  ex <- d[c(7L, 3L, 7L, 15L, 11L), ]
  ex$y[2L] <- NA
  f <- npplreg(b, newdata = ex, y.eval = TRUE)
  py <- predict(npplreg(b), newdata = ex)
  ok <- !is.na(ex$y)
  expect_equal(f$MSE, mean((py[ok] - log(ex$y[ok]))^2))
  expect_equal(f$mean, py)
  expect_equal(residuals(f), residuals(npplreg(b)))
  native <- npplreg(b, exdat = ex["x"], ezdat = ex["z"], eydat = log(ex$y))
  stats <- c("R2","MSE","MAE","MAPE","CORR","SIGN")
  expect_equal(f[stats], native[stats])
  expect_true(all(is.na(unlist(npplreg(b, newdata = ex)[stats]))))
  implicit <- npplreg(log(y) ~ x | z, data = d, plmethod = "joint.cv", bws = .23,
                      bandwidth.compute = FALSE, newdata = ex, y.eval = TRUE)
  expect_equal(implicit$MSE, mean((implicit$mean[ok] - log(ex$y[ok]))^2))
  selected <- npplregbw(log(y) ~ x | z, data = d, plmethod = "joint.cv",
                        nmulti = 1L, nomad.opts = list(MAX_BB_EVAL = 5L))
  frozen <- npplreg(selected, tydat = selected$training$y)
  expect_error(npplreg(frozen$bws, se = TRUE, error.variance = 1), "independent")
  independent <- npplreg(frozen$bws, data = ex[ok,])
  expect_false(isTRUE(independent$bws$tuning.same.sample))
})

test_that("replacement samples report their own physical bandwidth scale", {
  set.seed(74023)
  d <- data.frame(x = rnorm(40), y = rnorm(40), z = runif(40))
  make <- function(dat) npplregbw(y ~ x | z, data = dat, plmethod = "joint.cv",
                                 bws = .2, bandwidth.compute = FALSE)
  bw <- make(d)
  # Exercise saved bandwidths that predate the recorded scale conversion.
  bw$bandwidth.scale <- NULL
  next.data <- transform(d, z = 5 + 3 * z)
  ref <- make(next.data)
  replay <- npplreg(bw, data = next.data)
  expect_identical(replay$bws$bandwidth.scale, ref$bandwidth.scale)
  expect_equal(coef(replay), coef(npplreg(ref)), tolerance = 1e-12)
})

test_that("public method dispatch preserves supplied tuning and evaluation roles", {
  set.seed(418)
  d <- data.frame(x = rnorm(42), f = factor(rep(0:1, 21)), z = runif(42), y = rnorm(42))
  d$y[6L] <- NA
  h <- matrix(.19, 3L, 1L)
  plain <- npplreg(y ~ x + f | z, data = d, bws = h, na.action = na.exclude)
  count <- 0L
  explicit <- npplreg(y ~ x + f | z, data = d, bws = { count <- count + 1L; h },
                      plmethod = "robinson", na.action = na.exclude)
  expect_identical(count, 1L)
  expect_identical(fitted(plain), fitted(explicit))
  b <- npplregbw(y ~ x + f | z, data = d, bws = .19, bandwidth.compute = FALSE,
                 plmethod = "joint.cv")
  fit <- npplreg(b)
  g <- d[c(4L, 8L), ]
  value <- predict(fit, newdata = g)
  g$f <- as.character(g$f)
  expect_identical(predict(fit, newdata = g), value)
  expect_equal(nobs(fit), 41L)
  expect_equal(nobs(npplreg(b, newdata = g)), 2L)
  expect_equal(predict(fit, newdata = g, se.fit = TRUE),
               predict(npplreg(b, se = TRUE), newdata = g, se.fit = TRUE))
  expect_s3_class(summary(fit), "summary.pljointregression")
  expect_match(paste(capture.output(print(summary(fit))), collapse = " "), "joint.cv")
  expect_error(npplreg(b, na.action = na.exclude), "na.action override")
  expect_error(predict(fit, newdata = g, na.action = na.omit), "na.action override")
  expect_true(is.na(fitted(npplreg(b, data = d, na.action = na.exclude))[6L]))
})
