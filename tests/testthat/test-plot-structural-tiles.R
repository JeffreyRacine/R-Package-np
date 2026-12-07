test_that("structural signed limits retain the complete replicate family across tiles", {
  # A short final tile and nonexchangeable locations expose local extrema,
  # mistaken recycling and accidental changes to the replication order.
  B <- 4095L
  m <- 257L
  center <- seq(-1, 1, length.out = m)
  draws <- outer(seq_len(B), seq_len(m), function(i, j) sin(i * j) + cos(i + j))
  draws[, m] <- exp(draws[, m])
  alpha <- .05
  ans <- .np_plot_structural_boot_bounds(draws, center, "all", "asymmetric-sd", alpha)
  se <- apply(draws, 2L, stats::sd)
  roots <- (t(draws) - center) / se
  k <- 1L + floor(B * alpha / 2)
  lower <- sort(apply(roots, 2L, min))[k]
  upper <- sort(apply(roots, 2L, max))[B + 1L - k]
  expected <- cbind(lower = center - se * upper, upper = center - se * lower)
  expect_identical(ans$bands$simultaneous, expected)
  point <- t(apply(roots, 1L, function(x) sort(x)[c(B + 1L - k, k)]))
  expect_equal(unname(ans$bands$pointwise), center - se * point)
  # At this resolution the Bonferroni tails use the sample extrema.
  expect_equal(ans$bands$bonferroni[, 1L], center - se * pmax(upper, apply(roots, 1L, max)))
  expect_equal(ans$bands$bonferroni[, 2L], center - se * pmin(lower, apply(roots, 1L, min)))
})

test_that("the signed reducer still enforces its exact workspace boundary", {
  map <- data.frame(row = 1:2, target = 1L)
  bytes <- 96 * 5 + 48 * 2 + 8 * 10
  update <- function(limit) {
    state <- .np_band_tail_prepare(5L, map, .05, byte.limit = limit)
    .np_band_tail_update(state, matrix(1:10, 2L), map, 1:5)
  }
  expect_true(all(update(bytes)$seen))
  expect_error(update(bytes - 1), "tail tile exceeds declared byte budget")
})
test_that("structural SD uses one update for a fitting grid and exact smaller tiles otherwise", {
  # This many targets crosses the private 8 MiB staging size but fits the
  # former full-workspace limit. One fewer byte of budget forces a final tile.
  B <- 4095L
  m <- 257L
  center <- seq(-1, 1, length.out = m)
  draws <- outer(seq_len(B), seq_len(m), function(i, j) sin(i * j + j))
  full.bytes <- .np_band_tail_reserved(B, m, 1L) + 8 * as.double(B) * m
  calculate <- function(limit) {
    result <- .np_plot_structural_boot_bounds
    seam <- new.env(parent = environment(result))
    seen <- integer()
    seam$.np_band_tail_prepare <- function(B, map, alpha)
      .np_band_tail_prepare(B, map, alpha, byte.limit = limit)
    seam$.np_band_tail_update <- function(state, signed, map, replication.ids) {
      seen <<- c(seen, nrow(signed))
      .np_band_tail_update(state, signed, map, replication.ids)
    }
    environment(result) <- seam
    ans <- result(draws, center, "all", "asymmetric-sd", .05)
    list(ans = ans, seen = seen)
  }
  full <- calculate(full.bytes)
  short <- calculate(full.bytes - 1)
  expect_identical(full$seen, m)
  expect_identical(short$seen, c(m - 1L, 1L))
  expect_identical(short$ans, full$ans)
})
