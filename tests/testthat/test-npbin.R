test_that("npbin counts occupied mixed profiles and keeps the original responses", {
  d <- data.frame(x = rep(0:4, 2), z = rep(c(0, 1), each = 5),
                  y = 10:1, extra = NA, row.names = letters[1:10])
  b <- npbin(y ~ x + factor(z), d, G = 4)
  expected <- d
  expected$x <- rep(c(1, 1, 3, 3, 3), 2)
  expect_identical(as.data.frame(b), expected)
  expect_identical(d$x, rep(0:4, 2))
  s <- summary(b)
  expect_s3_class(s, "summary.npbin")
  expect_equal(unname(s$profiles[, "G"]), c(10, 4))
  expect_identical(s$predictors$type, c("continuous", "factor"))
  expect_identical(s$predictors$storage, c("integer", "double"))
  expect_identical(s$predictors$returned, c("double", "double"))
  expect_identical(npbin(~ x + factor(z), d, g = 2)$data, expected)
  expect_output(print(b), "before.*after.*target")
  expect_output(print(s), "categorical combinations")
  newx <- d[1:3, c("x", "z")]
  expect_identical(predict(unserialize(serialize(b, NULL)), newx),
                   expected[1:3, c("x", "z")])
  expect_error(predict(b, transform(newx, x = c(-1, 0, 5))),
               "2 of 3 values outside training grid \\[0, 4\\]")
  expect_error(predict(b, transform(newx, z = 3)), "unknown level")
})

test_that("npbin respects explicit spacing and protects categorical keys", {
  d <- data.frame(x = seq(-2.5, 2.5), z = ordered(rep(1:3, 2)), id = 1:6)
  b <- npbin(~ x + z + id, d, precision = c(x = 1), preserve = "id")
  expect_identical(b$data$x, c(-2, -2, 0, 0, 2, 2))
  expect_identical(b$data[-1], d[-1])
  expect_identical(npbin(~ x + ordered(id), d)$data, d)
  expect_identical(npbin(~ x + ordered(id), d, G = 6)$data, d)
  expect_error(npbin(~ x + ordered(id), d, G = 5), "distinct factor/ordered")
  expect_error(npbin(~ x + factor(id), d, g = 2), "distinct factor/ordered")
  expect_error(npbin(~ x + z, d, G = 2), "required floor")
  expect_error(npbin(~ x, d, g = 2, G = 3), "only one")
  expect_error(npbin(~ x, d, pre = 1), "Unused argument")
  expect_error(npbin(~ stop("must not run"), d), "additive bare names")
})

test_that("npbin reports newly constant strata and preserves repeated rows", {
  d <- data.frame(x = c(0, .1, .6, 1), group = ordered(c(1, 1, 2, 2)))
  expect_warning(b <- npbin(~ x + group, d, g = 2), "lost variation",
                 class = "npbin_loss")
  expect_equal(summary(b)$affected, 4)
  expect_equal(summary(b)$predictors$lost.strata, c(2, 0))
  d <- data.frame(x = rep(c(0, 1, 9, 10), c(1, 2, 3, 4)), y = 1:10)
  b <- npbin(y ~ x, d, G = 2)
  expect_identical(b$data$x, rep(c(2.5, 7.5), c(3, 7)))
  expect_identical(b$data$y, d$y)
  expect_identical(npbin(~ x, d, g = 2)$data, b$data)
})
