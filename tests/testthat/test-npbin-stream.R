test_that("npbin counts occupied keys and stops only at saturation", {
  C_npbin_grid <- get("C_npbin_grid", envir = environment(npbin))
  C_npbin_adjacent <- get("C_npbin_adjacent", envir = environment(npbin))
  grid <- function(x, map = NULL, size = 2L, cells = 0) {
    .Call(C_npbin_grid, rep.int(1L, length(x)), 1L, list(x), list(map), size, cells)
  }
  expect_identical(grid(c(1L, 2L, NA_integer_)), 2L)
  expect_error(grid(c(1L, 1L, NA_integer_)), "Invalid support ID")
  expect_identical(grid(c(1L, 2L, 3L), map = c(1L, 1L, 2L), size = 3L, cells = 2), 2L)
  expect_identical(grid(c(2L, 2L, 2L)), 1L)
  expect_null(grid(1:2, size = 3L))
  expect_null(grid(rep.int(1L, 262145L), size = 262145L))
  expect_identical(grid(1:262144, size = 262144L), 262144L)
  expect_error(grid(1:2, map = c(1L, 3L), cells = 2), "Invalid cell ID")
  expect_error(grid(1:2, map = 1L, cells = 2), "Invalid cell map")
  cols <- list(c(1L, 2L, 1L, 1L), c(2L, 1L, 2L, 1L))
  expect_identical(.Call(C_npbin_adjacent, cols, c(4L, 1L, 3L, 2L)), 3L)
  expect_error(.Call(C_npbin_adjacent, cols, c(4L, 1L, NA_integer_, 2L)), "Invalid grid row")
})

test_that("joint counts agree with explicit distinct training tuples", {
  n <- 65537L
  d <- data.frame(x = seq_len(n), z = seq_len(n) %% 239L, y = rev(seq_len(n)))
  b <- npbin(y ~ x + z, d, G = 1600L)
  expect_identical(b$data$y, d$y)
  expect_identical(predict(b, d), b$data)
  expect_equal(unname(b$report$profiles["after", "G"]), nrow(unique(b$data[c("x", "z")])))
})

test_that("joint binning weights profiles by their original row counts", {
  profiles <- data.frame(x = rep(0:3, 2),
                         o = ordered(rep(0:1, each = 4)))
  index <- c(1:8, 2, 3, 3, 4, 4, 7, 7, 7, 8)
  # Eight profiles, with the representative shortcut starting at 16 rows.
  for (n in 15:17) {
    d <- profiles[index[seq_len(n)], ]
    d$y <- seq_len(n)
    expected <- d
    expected$x <- ifelse(d$x < 1.5, 0.75, 2.25)
    counts <- as.vector(table(expected$x, expected$o))
    b <- npbin(y ~ x + o, d, G = 4)
    expect_identical(b$data, expected)
    expect_identical(predict(b, d), expected)
    expect_equal(unname(summary(b)$profiles["after", c("G", "min", "median", "max")]),
                 c(4, min(counts), median(counts), max(counts)))
  }
})
