test_that("corrected quantile defaults preserve the explicit score endpoints", {
  d <- data.frame(x = seq(-1, 1, length.out = 84))
  d$y <- sin(d$x) + cos(seq_len(nrow(d)))
  bw <- npcdistbw(y ~ x, data = d, bws = c(.45, .6), bwscaling = FALSE,
                  bandwidth.compute = FALSE)
  fit <- npqreg(bws = bw, tau = .5)
  slope <- function(...) suppressWarnings(plot(fit, gradients=TRUE, neval=3L,
    B=39L, errors="bootstrap", center="bias-corrected", output="data", ...))
  expect_identical(slope()$panels, slope(interval="smoothing-envelope")$panels)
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
      expect_true(all(grepl("inverted score", summary(a)$bands$correction_uncertainty)))
      expect_true(any(grepl("inverted score", capture.output(print(summary(a))))))
      if (method == "asymptotic") {
        expect_true(all(summary(a)$bands$reported_draws == "199"))
        expect_true(all(is.finite(a$panels[[1L]]$values$std_error)))
        expect_identical(a$inference[[1L]]$std_error_reference, "estimate")
      }
    }
  }
})

test_that("polynomial and neighbour quantiles select the published inversion", {
  d <- data.frame(x=seq(-1,1,length.out=64))
  d$y <- sin(d$x)+cos(seq_len(nrow(d)))
  for (type in c("fixed","generalized_nn","adaptive_nn")) {
    args <- list(xdat=d["x"],ydat=d["y"],bwtype=type,bwscaling=FALSE,
                 bws=if(type=="fixed")c(.4,.5) else c(17,19),bandwidth.compute=FALSE)
    if (type=="fixed") args <- c(args,list(regtype="lp",degree=1L,bernstein.basis=TRUE))
    b <- do.call(npcdistbw,args)
    fit <- npqreg(bws=b,txdat=d["x"],tydat=d["y"],tau=.5)
    draw <- function(...) suppressWarnings(plot(fit,errors="bootstrap",center="bias-corrected",
      band="all",neval=3L,B=39L,random.seed=42L,output="data",...))
    a <- draw()
    expect_identical(a$panels,draw(interval="cdf-inversion")$panels)
    expect_true(all(summary(a)$bands$interval=="cdf-inversion"))
  }
})

test_that("the Gaussian generalized-neighbour upper quartile selects the refitted rank band", {
  d <- data.frame(x=seq(-1,1,length.out=120))
  d$y <- sin(seq_len(120)) + .25*d$x
  d$y[1:8] <- rep(c(-4,4),4)
  b <- npcdistbw(xdat=d["x"],ydat=d["y"],bwtype="generalized_nn",
                 bwscaling=FALSE,bws=c(20,30),bandwidth.compute=FALSE)
  f <- npqreg(bws=b,txdat=d["x"],tydat=d["y"],tau=.75)
  draw <- function(...) suppressWarnings(plot(f,errors="bootstrap",center="bias-corrected",
    band="all",neval=3L,B=39L,random.seed=42L,output="data",xtrim=.3,...))
  a <- draw()
  expect_true(all(summary(a)$bands$interval=="rank-envelope"))
  expect_identical(a$panels,draw(interval="rank-envelope")$panels)
})

test_that("saved quantile attribution requires a recognized construction", {
  m <- list(construction = "conditional-quantile-score-inversion")
  expect_null(.np_plot_data_correction_note(m))
  m$endpoint_construction <- "outer enclosure of the null-scaled root score with main/wide displacement"
  expect_match(.np_plot_data_correction_note(m), "jointly")
  m$correction_uncertainty <- "recorded"
  expect_identical(.np_plot_data_correction_note(m), "recorded")
  m$correction_uncertainty <- m$construction <- NULL
  expect_null(.np_plot_data_correction_note(m))
})

test_that("saved correction descriptions require compatible provider evidence", {
  m <- list(center = "bias-corrected", construction = "cdf-separate-tails-v1")
  expect_null(.np_plot_data_correction_note(m))
  m$calibration <- "separate-tails"
  expect_match(.np_plot_data_correction_note(m), "corrected donor")
  m$construction <- "location-scale-fitted-shift"
  expect_null(.np_plot_data_correction_note(m))
  m$calibration_details <- list(critical_components = list(shift = "common-draw profiled check loss"))
  expect_match(.np_plot_data_correction_note(m), "profiled shift")
  m$center <- "estimate"
  expect_null(.np_plot_data_correction_note(m))
  m$correction_uncertainty <- "original"
  expect_identical(.np_plot_data_correction_note(m), "original")
})
