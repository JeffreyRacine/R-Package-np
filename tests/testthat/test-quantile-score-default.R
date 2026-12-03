test_that("corrected quantile defaults preserve the explicit score endpoints", {
  d <- data.frame(x = seq(-1, 1, length.out = 84))
  d$y <- sin(d$x) + cos(seq_len(nrow(d)))
  bw <- npcdistbw(y ~ x, data = d, bws = c(.45, .6), bwscaling = FALSE,
                  bandwidth.compute = FALSE)
  fit <- npqreg(bws = bw, tau = .5)
  for (method in c("bootstrap", "asymptotic")) {
    args <- list(errors = method, center = "bias-corrected", output = "data",
                 neval = 5L, random.seed = 42L)
    args[[if (method == "bootstrap") "B" else "gaussian.draws"]] <- 199L
    for (scope in list(NULL, "all")) {
      args$band <- scope
      draw <- function(...) suppressWarnings(do.call(plot, c(list(...), args)))
      set.seed(66272)
      before <- globalenv()$.Random.seed
      a <- draw(x = fit)
      b <- draw(x = fit, interval = "score-envelope")
      cdf <- draw(x = bw, quantreg = TRUE, tau = .5)
      expect_identical(globalenv()$.Random.seed, before)
      expect_identical(a$panels[[1]]$intervals, b$panels[[1]]$intervals)
      expect_identical(cdf$panels[[1]]$intervals, b$panels[[1]]$intervals)
      expect_true(all(summary(a)$bands$interval == "score-envelope"))
      if (method == "asymptotic") expect_true(all(summary(a)$bands$reported_draws == "199"))
    }
  }
})
