test_that("median ranks protect the displayed family even with sparse groups", {
  groups <- c("middle", "young", "old")
  g <- ordered(rep(groups, c(1, 11, 21)), levels = groups)
  y <- c(-4, 1:11, 20:40)
  at <- ordered(c("old", "middle", "young", "old"), levels = groups)
  ranks <- .np_qreg_median_rank_limits(g, y, at, .05)
  expect_identical(ranks$group, c("old", "middle", "young"))
  expect_equal(ranks$count, c(21, 1, 11))
  # Independent oracle sums the exact unfavorable sign configurations.
  for (j in seq_len(nrow(ranks))) {
    n <- ranks$count[j]
    feasible <- which(cumsum(choose(n, 0:n)) * 2^(-n) < .05/6)
    k <- length(feasible)
    expect_equal(ranks$rank[j], k)
    s <- sort(y[g == ranks$group[j]])
    expect_equal(c(ranks$lower[j], ranks$upper[j]),
                 if (k == 0) c(-Inf, Inf) else s[c(k, n+1-k)])
  }
  repeated <- .np_qreg_median_rank_limits(g, rep(2,length(g)), at, .05)
  expect_equal(repeated$lower[c(1,3)], c(2,2))
  expect_equal(repeated$upper[c(1,3)], c(2,2))
})

test_that("ordered conditional median rank plots keep the fitted curve and actual training rows", {
  n <- 60L
  x <- data.frame(stage = ordered(rep(c("b","a","c"), each = 20L), levels = c("b","a","c")))
  y <- seq_len(n)/n + sin(seq_len(n))
  bw <- npcdistbw(xdat = x, ydat = y, bws = c(.25, .2), bandwidth.compute = FALSE)
  # Fit to different responses on exactly the same predictor rows.
  fit <- npqreg(bws = bw, txdat = x, tydat = y+9, tau = .5)
  plain <- plot(fit, errors = "none", output = "data")
  q <- plot(fit, errors = "rank", output = "data", data.overlay = FALSE)
  p <- q$panels[[1L]]
  expect_identical(p$values, plain$panels[[1L]]$values)
  expect_null(p$display$overlay)
  expect_identical(as.character(p$grid[[1L]]), levels(x$stage))
  # For n=20 and three groups the ranks are 5 and 16.
  values <- lapply(split(y+9, x$stage), sort)
  expect_equal(p$intervals$lower, unname(vapply(values, `[`, numeric(1), 5L)))
  expect_equal(p$intervals$upper, unname(vapply(values, `[`, numeric(1), 16L)))
  basic <- plot(bw, quantreg = TRUE, errors = "rank", band = "simultaneous", output = "data")
  expect_equal(basic$panels[[1L]]$intervals$lower+9, p$intervals$lower)
  expect_equal(basic$panels[[1L]]$intervals$upper+9, p$intervals$upper)
  expect_identical(summary(unserialize(serialize(q,NULL)))$bands, summary(q)$bands)
  expect_identical(summary(q)$bands$errors, "rank")
  bars <- plot(fit, errors = "rank", output = "plot-data",
               render.control = np_render_control(style = "bar", bar = "I"))
  expect_identical(bars$panels[[1L]]$intervals, p$intervals)
  expect_identical(bars$panels[[1L]]$display$interval_style$bar, "I")
  expect_error(plot(fit, errors = "rank", render.control = list()), "np_render_control")

  expect_true(is.na(summary(q)$bands$reported_draws))
  expect_equal(nrow(q$coverage_families[[1L]]$members), 3L)
  expect_error(plot(fit, errors="rank", band="pointwise"), "simultaneously")
  expect_error(plot(fit, errors="rank", tau=.25), "median levels")
  expect_error(plot(fit, errors="rank", gradients=TRUE), "median levels")
  expect_error(plot(fit, errors="rank", bootstrap="inid"), "does not use")
  expect_error(plot(fit, errors="rank", center="bias-corrected"), "no smoothing-bias correction")
})
test_that("sparse ordered medians retain the full family with unbounded limits", {
  dat <- data.frame(g = ordered(rep(c("A","B","C"), c(16, 1, 16))), y = seq_len(33)/10)
  bw <- npcdistbw(y ~ g, data=dat, bws=c(.17,.2), bandwidth.compute=FALSE)
  fit <- npqreg(bws=bw, tau=.5)
  result <- plot(fit, errors="rank", output="plot-data", sub="Sparse median levels")
  p <- result$panels[[1L]]
  expect_identical(p$intervals$status, c("available","unbounded","available"))
  expect_equal(c(p$intervals$lower[2],p$intervals$upper[2]), c(-Inf,Inf))
  expect_identical(p$display$graphics$sub, "Sparse median levels")
  expect_match(p$display$graphics_defaults$sub, "1 of 3 unbounded")
  expect_true(all(p$intervals$family_id == "family_1"))
  expect_equal(nrow(result$coverage_families[[1L]]$members),3L)
  expect_silent(plot(unserialize(serialize(result,NULL))))
})
