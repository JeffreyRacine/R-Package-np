test_that("LP response bootstrap uses the corrected draw at each requested coordinate", {
  response <- matrix(c(-1, 0, 1, .3, -.6, 1.2), 3, 2)
  W <- rbind(c(.6, .5, -.1), c(.2, .3, .5))
  V <- rbind(c(.4, .4, .2), c(.2, .4, .4))
  P <- rbind(c(.75, .2, .05), c(.25, .5, .25), c(.05, .2, .75))
  ix <- c(2L, 1L, 1L, 2L)
  iy <- c(1L, 2L, 1L, 1L)
  plan <- list(weights = W, convolved.weights = W %*% P, pilot.weights = V,
               main = .5, pilot = .7, convolution = sqrt(.5^2 + .7^2),
               ix = ix, gy = c(0, .4), groups = list(which(iy == 1L), which(iy == 2L)))
  for (cdf in c(FALSE, TRUE)) {
    plan$cdf <- cdf
    got <- npRmpi:::.np_conditional_lp_response_block(list(value = response), plan)
    expected <- matrix(NA_real_, ncol(response), length(ix))
    K <- if (cdf) function(d, h) pnorm(d / h) else function(d, h) dnorm(d / h) / h
    for (b in seq_len(ncol(response))) for (j in seq_along(ix)) {
      d <- plan$gy[iy[j]] - response[, b]
      expected[b, j] <- sum(W[ix[j], ] * K(d, plan$main)) -
        sum(W[ix[j], ] * drop(P %*% K(d, plan$convolution))) + sum(V[ix[j], ] * K(d, plan$pilot))
    }
    expect_equal(got, expected, tolerance = 1e-13)
  }
})

test_that("LP response control retains only physical pilot widths", {
  h <- c(x = .25, y = .5)
  expect_identical(np_conditional_bias_control("lp-response", pilot.bandwidth = h)$pilot.bandwidth, h)
  expect_error(np_conditional_bias_control("lp-response", pilot.bandwidth = rev(h)), "named x and y")
  expect_error(np_conditional_bias_control("lp-response", pilot.bandwidth = -h), "positive")
  expect_error(np_conditional_bias_control("analytic", pilot.bandwidth = h), "requires construction")
})

test_that("captured predictor rows preserve the response-kernel guard", {
  b <- list(cxkertype = "gaussian", cykertype = "gaussian", cykerorder = 2L)
  d <- data.frame(u = c(-1, 0, 1))
  probe <- function(hx, hy, fitted.x = FALSE)
    .np_conditional_pairs_kernel_guard(b, d, d, d, d, hx, hy,
                                       "LP response bootstrap", fitted.x = fitted.x)
  withr::local_options(list(np.largeh = TRUE, np.largeh.rel.tol = .001))
  expect_error(probe(1000, 1), "near-constant")
  expect_silent(probe(1000, 1, TRUE))
  expect_error(probe(1, 1000, TRUE), "near-constant")
  expect_error(probe(1000, 1000, TRUE), "near-constant")
})

test_that("near-constant Gaussian conditioning reproduces polynomial density rows", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)
  withr::local_options(list(np.largeh = TRUE, np.largeh.rel.tol = .001))
  x <- data.frame(x = seq(-1, 1, length.out = 61))
  y <- data.frame(y = sin(2 * x$x))
  ex <- data.frame(x = seq(-2, 2, length.out = 9))
  ey <- data.frame(y = seq(-.75, .75, length.out = 9))
  response <- dnorm(outer(ey$y, y$y, "-") / .3) / .3
  # A distant display target must not mask a flat training kernel in the CDF.
  for (degree in 1:2) {
    cb <- npcdistbw(xdat = x, ydat = y, bws = c(.3, 46), bwscaling = FALSE,
      bandwidth.compute = FALSE, regtype = "lp", degree = degree, bernstein.basis = TRUE)
    expect_error(.np_conditional_lp_response(cb, x, y, ex, ey, TRUE,
      c(x = .5, y = .4), 19L, .05), "near-constant")
  }
  for (hx in c(46, 1000)) for (degree in 1:2) {
    bw <- npcdensbw(xdat = x, ydat = y, bws = c(.3, hx), bwscaling = FALSE,
      bandwidth.compute = FALSE, regtype = "lp", degree = degree, bernstein.basis = TRUE)
    H <- .np_conditional_lp_response_rows(bw, x, y, ex, ey, FALSE)
    # At bandwidth 46 only the five central coordinates use constant X weights.
    flat <- hx == 1000 | abs(ex$x) <= 1
    expected <- t(vapply(seq_along(ex$x), function(i) {
      u <- x$x - ex$x[i]
      root <- if (flat[i]) rep(1, length(u)) else sqrt(dnorm(u / hx))
      design <- outer(u, 0:degree, "^")
      decomp <- qr(design * root)
      direction <- c(1, rep(0, degree))
      drop(qr.Q(decomp) %*% forwardsolve(t(qr.R(decomp)), direction)) * root
    }, numeric(nrow(x))))
    expect_equal(unname(H), unname(expected), tolerance = 1e-10)
    density <- as.numeric(fitted(npcdens(bws = bw, txdat = x, tydat = y, exdat = ex, eydat = ey)))
    expect_equal(rowSums(H * response), density, tolerance = 1e-10)
    # Omitting the Y kernel would reproduce a constant instead of the density.
    expect_gt(max(abs(rowSums(H) - density)), .1)
  }
})

test_that("conditional LP CDF rows use the fitted response integral and preserve target order", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)
  x <- data.frame(x = seq(-1, 1, length.out = 47))
  y <- data.frame(y = sin(x$x) + x$x^2)
  b <- npcdistbw(xdat = x, ydat = y, bws = c(.3, .5), bwscaling = FALSE,
    bandwidth.compute = FALSE, regtype = "lp", degree = 2L, bernstein.basis = TRUE)
  gx <- data.frame(x = c(-.5, .3))
  gy <- c(-.3, .1, .8)
  ix <- c(2L, 1L, 2L, 2L)
  iy <- c(1L, 3L, 2L, 1L)
  plan <- list(gy = gy, ix = ix, coordinates = cbind(ix, iy),
    weights = .np_conditional_lp_response_rows(b, x, y, gx, data.frame(y = gy[1:2]), TRUE),
    response.operator = .np_operator_kernel_weight_scale(.npcdhat_make_ybw(b, y),
      "integral", 1L, "conditional LP response CDF"))
  sample <- cbind(y$y, rev(y$y), 1.4 * y$y + .3)
  values <- .np_conditional_lp_cdf_levels(sample, plan)
  for (j in seq_len(ncol(sample))) {
    obs <- fitted(npcdist(bws = b, txdat = x, tydat = data.frame(y = sample[, j]),
      exdat = gx[ix,,drop = FALSE], eydat = data.frame(y = gy[iy]), se = FALSE))
    expect_equal(values[, j], as.numeric(obs), tolerance = 1e-12)
    expect_gt(max(abs(values[, j] - rowSums(plan$weights)[ix])), .1)
  }
  expect_identical(values[1L, ], values[4L, ])
})

test_that("two reported CDF critical values reconstruct the simultaneous band", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)
  x <- seq(-1, 1, length.out = 61L)
  d <- data.frame(x = x, y = sin(2 * x) + cos(seq_along(x)))
  b <- npcdistbw(y ~ x, data = d, bws = c(.4, .6), bwscaling = FALSE,
    bandwidth.compute = FALSE, regtype = "lp", degree = 1L, bernstein.basis = TRUE)
  control <- np_conditional_bias_control("lp-response", pilot.bandwidth = c(x = .5, y = .4))
  for (fit.pilot in list(npcdensbw, npcdistbw)) {
    bw <- fit.pilot(y ~ x, data = d, bws = c(.4, .5), bwscaling = FALSE,
      bandwidth.compute = FALSE)
    expect_identical(np_conditional_bias_control("lp-response", pilot.bandwidth = bw), control)
  }
  result <- plot(npcdist(bws = b), errors = "bootstrap", center = "bias-corrected",
    band = "simultaneous", interval = "symmetric-sd", bootstrap = "conditional-pilot",
    bias.control = control, random.seed = 42L, B = 99L, perspective = TRUE,
    neval = 6L, output = "data")
  panel <- result$panels[[1L]]
  meta <- result$inference[[1L]]
  cut <- meta$calibration_details$critical_components
  expect_named(cut, c("coordinate", "predictor"))
  expect_null(meta$critical_value)
  expect_identical(meta$construction, "lp-response")
  expect_match(meta$coverage_status, "experimental")
  expect_match(meta$target, "conditional CDF")
  sd <- panel$values$std_error
  slice <- stats::ave(sd, panel$grid[[1L]], FUN = max)
  width <- pmax(cut[["coordinate"]] * sd, cut[["predictor"]] * slice)
  expect_equal(panel$intervals$lower, panel$values$bias_corrected - width)
  expect_equal(panel$intervals$upper, panel$values$bias_corrected + width)
})

test_that("tiled LP bands retain the full displayed family and draw state", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)
  withr::local_seed(2026)
  withr::local_options(list(np.messages = FALSE, np.plot.progress = FALSE))
  x <- data.frame(x = seq(-1, 1, length.out = 61L))
  y <- data.frame(y = sin(x$x) + rnorm(nrow(x), sd = .5))
  grid <- expand.grid(x = seq(-.8, .8, length.out = 36L),
                      y = seq(-1, 1, length.out = 9L))
  grid <- grid[c(sample.int(nrow(grid)), 1L, 1L), , drop = FALSE]
  h <- c(x = .55, y = .4)
  for (cdf in c(FALSE, TRUE)) {
    bw <- if (cdf) npcdistbw else npcdensbw
    b <- bw(xdat = x, ydat = y, bws = c(.45, .6), bwscaling = FALSE,
            bandwidth.compute = FALSE, regtype = "lp", degree = 2L, bernstein.basis = TRUE)
    args <- list(b, x, y, grid["x"], grid["y"], cdf, h, 133L, .05)
    set.seed(9163)
    ref <- do.call(.np_conditional_lp_tile, args)
    ref.end <- .Random.seed
    set.seed(9163)
    actual <- do.call(.np_conditional_lp_tiled, args)
    expect_identical(.Random.seed, ref.end)
    for (field in c("center", "se", "original", "root_mean", "bands", "settings"))
      expect_equal(actual[[field]], ref[[field]], tolerance = 1e-12)
    set.seed(9163)
    prep <- do.call(.np_conditional_lp_prepare, args[seq_len(7L)])
    waves <- cbind(.np_conditional_lp_draws(prep, 128L), .np_conditional_lp_draws(prep, 5L))
    expect_identical(.Random.seed, ref.end)
    expect_equal(rowMeans(waves), ref$root_mean, tolerance = 1e-12)
  }
})

test_that("impossible LP surface indexing is refused before grid expansion", {
  expect_equal(.np_conditional_lp_surface_size(50L), 2500)
  expect_error(.np_conditional_lp_surface_size(50000L), "evaluation index range")
})


test_that("conditional density selects one reusable LP pilot across profile panels", {
  skip_if_not(spawn_mpi_slaves(1L), "MPI pool unavailable")
  on.exit(close_mpi_slaves(), add = TRUE)
  withr::local_seed(710L)
  withr::local_options(list(np.messages = FALSE, np.plot.progress = FALSE))
  d <- data.frame(x = seq(-1, 1, length.out = 65L))
  d$y <- sin(d$x) + rnorm(nrow(d), sd = 0.5)
  bw <- npcdensbw(y ~ x, data = d, regtype = "lp", degree = 2L,
                  bernstein.basis = TRUE, bws = c(.45, .6),
                  bwscaling = FALSE, bandwidth.compute = FALSE)
  args <- list(x = bw, errors = "bootstrap", center = "bias-corrected",
               band = "simultaneous", perspective = FALSE, neval = 5L,
               B = 39L, random.seed = 551L, output = "data")
  seed <- .Random.seed
  auto <- do.call(plot, args)
  expect_identical(.Random.seed, seed)
  expect_identical(auto$request$bootstrap, "conditional-pilot")
  expect_identical(auto$request$interval, "symmetric-sd")
  expect_identical(auto$request$bootstrap_selection, "default")
  expect_false(any(c(".np.lp.pilot", "bootstrap", "interval", "bias.control") %in% auto$request$supplied))
  combined <- suppressWarnings(do.call(plot, modifyList(args, list(band = "all"))))
  for (scope in c("pointwise", "simultaneous", "bonferroni")) {
    one <- suppressWarnings(do.call(plot, modifyList(args, list(band = scope))))
    expect_identical(one$request$bootstrap, "conditional-pilot")
    expect_true(all(summary(one)$bands$resampling == "conditional-pilot"))
    # A combined object numbers its interval families across all scopes.
    for (j in 1:2) {
      a <- as.data.frame(one, panel = j, band = scope)
      b <- as.data.frame(combined, panel = j, band = scope)
      a$family_id <- b$family_id <- NULL
      expect_equal(a, b, tolerance = 1e-11)
    }
  }
  expect_warning(
    explicit <- do.call(plot, modifyList(args, list(bootstrap = "inid", band = "pointwise"))),
    "ordinary bootstrap spread")
  expect_identical(explicit$request$bootstrap, "inid")
  expect_identical(.Random.seed, seed)
  args.normal <- args
  args.normal$band <- NULL
  normal <- do.call(plot, args.normal)
  named <- do.call(plot, c(args.normal, list(interval = "normal-sd")))
  expect_identical(normal$panels, named$panels)
  expect_true(all(summary(normal)$bands$interval == "normal-sd"))
  expect_true(all(summary(normal)$bands$resampling == "conditional-pilot"))
  for (j in 1:2) {
    v <- combined$panels[[j]]$values
    limits <- normal$panels[[j]]$intervals
    expect_equal(limits$lower, v$bias_corrected - qnorm(.975) * v$std_error)
    expect_equal(limits$upper, v$bias_corrected + qnorm(.975) * v$std_error)
  }
  pilot <- auto$inference[[1L]]$pilot_bandwidth
  expect_named(pilot, c("x", "y"))
  expect_identical(auto$inference[[2L]]$pilot_bandwidth, pilot)
  args$bootstrap <- "conditional-pilot"
  args$interval <- "symmetric-sd"
  args$bias.control <- np_conditional_bias_control("lp-response", pilot.bandwidth = pilot)
  replay <- do.call(plot, args)
  expect_identical(.Random.seed, seed)
  for (j in 1:2)
    expect_identical(as.data.frame(auto, panel = j), as.data.frame(replay, panel = j))
})

test_that("explicit LP scopes use absolute ranks and the complete joint envelope", {
  x <- data.frame(x = seq(-1, 1, length.out = 61L))
  y <- data.frame(y = sin(2 * x$x) + cos(seq_len(nrow(x))))
  # Cross a response tile boundary and revisit coordinates out of order.
  grid <- expand.grid(x = c(.3, -.4), y = seq(-1, 1, length.out = 65L))
  grid <- rbind(grid, grid[c(5, 2), ])
  h <- c(x = .5, y = .4)
  B <- 133L
  for (cdf in c(FALSE, TRUE)) {
    bw <- if (cdf) npcdistbw else npcdensbw
    b <- bw(xdat = x, ydat = y, bws = c(.4, .6), bwscaling = FALSE,
            bandwidth.compute = FALSE, regtype = "lp", degree = 1L, bernstein.basis = TRUE)
    args <- list(b, x, y, grid["x"], grid["y"], cdf, h)
    prep <- do.call(.np_conditional_lp_prepare, args)
    set.seed(761)
    roots <- .np_conditional_lp_draws(prep, B)
    end <- .Random.seed
    args <- c(args, list(B, .05))
    set.seed(761)
    old <- do.call(.np_conditional_lp_tile, args)
    set.seed(761)
    small <- do.call(.np_conditional_lp_tile, c(args, list(band = "all")))
    expect_identical(.Random.seed, end)
    set.seed(761)
    tiled <- do.call(.np_conditional_lp_tiled, c(args, list(band = "all")))
    expect_identical(.Random.seed, end)
    expect_equal(tiled$bands, small$bands, tolerance = 1e-12)
    expect_identical(small$bands$simultaneous, old$bands$simultaneous)
    for (scope in c("pointwise", "pmzsd")) {
      set.seed(761)
      marginal <- do.call(.np_conditional_lp_tiled, c(args, list(band = scope)))
      expect_identical(.Random.seed, end)
      radius <- if (scope == "pmzsd") qnorm(.975) * apply(roots, 1L, sd) else
        apply(abs(roots), 1L, function(v) sort(v)[ceiling(.95 * B)])
      expect_equal(marginal$bands[[scope]][, 1L], prep$center - radius)
      expect_equal(marginal$bands[[scope]][, 2L], prep$center + radius)
    }
    point <- apply(abs(roots), 1, function(v) sort(v)[ceiling(.95 * B)])
    bonf <- apply(abs(roots), 1, max)
    joint <- old$bands$simultaneous
    expect_equal(small$bands$pointwise[, 1], prep$center - point)
    expect_equal(small$bands$pointwise[, 2], prep$center + point)
    expect_equal(small$bands$bonferroni[, 1], pmin(prep$center - bonf, joint[, 1]))
    expect_equal(small$bands$bonferroni[, 2], pmax(prep$center + bonf, joint[, 2]))
    expect_identical(small$resolution$limited, c(FALSE, FALSE, TRUE))
  }
})

test_that("explicit LP single and combined public requests agree", {
  x <- seq(-1, 1, length.out = 61L)
  d <- data.frame(x = x, y = sin(2 * x) + cos(seq_along(x)))
  control <- np_conditional_bias_control("lp-response", pilot.bandwidth = c(x = .5, y = .4))
  for (bw in list(npcdensbw, npcdistbw)) {
    b <- bw(y ~ x, data = d, bws = c(.4, .6), bwscaling = FALSE,
            bandwidth.compute = FALSE, regtype = "lp", degree = 2L, bernstein.basis = TRUE)
    get.plot <- function(scope) plot(b, errors = "bootstrap", center = "bias-corrected",
      band = scope, interval = "symmetric-sd", bootstrap = "conditional-pilot",
      bias.control = control, random.seed = 42L, B = 99L, perspective = TRUE,
      neval = 6L, output = "data")
    set.seed(902)
    before <- .Random.seed
    expect_warning(full <- get.plot("all"), "limited finite-draw resolution")
    expect_identical(.Random.seed, before)
    expect_true(full$inference[[1]]$resolution_limited)
    components <- full$inference[[1]]$components
    expect_null(components$pointwise$studentization)
    expect_match(components$pointwise$endpoint_construction, "marginal absolute")
    expect_match(components$simultaneous$endpoint_construction, "whole-grid")
    expect_match(components$bonferroni$endpoint_construction, "limited finite-draw")
    expect_false(grepl("limited finite-draw", components$pointwise$endpoint_construction))
    rows <- full$panels[[1]]$intervals
    for (scope in c("pointwise", "simultaneous", "bonferroni")) {
      if (scope == "bonferroni") {
        expect_warning(single <- get.plot(scope), "limited finite-draw resolution")
      } else single <- get.plot(scope)
      expect_identical(.Random.seed, before)
      if (scope == "pointwise") expect_null(single$inference[[1]]$critical_value)
      v <- single$panels[[1]]$intervals
      expect_identical(unique(v$band), scope)
      for (k in c("lower", "upper"))
        expect_identical(v[[k]], rows[[k]][rows$band == scope])
    }
  }
})

test_that("corrected CDF defaults share the response draws and disclose the slice protection", {
  d <- data.frame(x=seq(-1,1,length.out=65))
  d$y <- d$x + cos(seq_len(nrow(d)))
  b <- npcdistbw(y~x,data=d,regtype="lp",degree=2L,bernstein.basis=TRUE,
                 bws=c(.4,.5),bwscaling=FALSE,bandwidth.compute=FALSE)
  draw <- function(...) suppressWarnings(plot(b,errors="bootstrap",center="bias-corrected",
    output="data",neval=5L,perspective=TRUE,B=133L,random.seed=42L,...))
  set.seed(17)
  before <- globalenv()$.Random.seed
  all <- draw(band="all")
  info <- summary(all)$bands
  expect_true(all(info$resampling=="conditional-pilot"))
  expect_match(info$endpoint[info$band=="simultaneous"],"Gaussian Bonferroni")
  expect_true(all(info$band_argument=="explicit"))
  expect_true(all(grepl("vary together",info$correction_uncertainty)))
  expect_match(summary(draw(interval="normal-sd", bootstrap="inid"))$bands$correction_uncertainty,
               "Correction uncertainty is omitted")
  expect_true(all(info$bootstrap_argument=="default"))
  h <- all$inference[[1]]$pilot_bandwidth
  control <- np_conditional_bias_control("lp-response",pilot.bandwidth=h,
                                        simultaneous="slice-bonferroni")
  explicit <- draw(bootstrap="conditional-pilot",interval="symmetric-sd",band="all",bias.control=control)
  expect_identical(explicit$panels[[1]]$intervals,all$panels[[1]]$intervals)
  endpoints <- function(z,s) {
    a <- as.data.frame(z,panel=1L,band=s)
    cbind(a$lower,a$upper)
  }
  for (s in c("pointwise","simultaneous","bonferroni"))
    expect_equal(endpoints(draw(band=s),s),endpoints(all,s),tolerance=1e-12)
  normal <- draw(interval="normal-sd")
  expect_identical(summary(normal)$bands$resampling,"conditional-pilot")
  expect_identical(summary(normal)$bands$interval,"normal-sd")
  expect_identical(normal$request$band, "pointwise")
  expect_match(summary(normal)$bands$pilot_selection, "density CV.*seed 42")
  expect_true(all(summary(explicit)$bands$pilot_selection == "Supplied pilot bandwidths"))
  expect_true(any(grepl("density CV.*seed 42", capture.output(print(summary(normal))))))
  caption <- normal$panels[[1L]]$display$caption
  expect_identical(caption$band, "pmzsd")
  expect_identical(caption$construction, "lp-response-slice")
  expect_match(.np_plot_variability_descriptor("bootstrap", "pmzsd", .05,
    "bias-corrected", construction = caption$construction)$candidates[1L], "corrected SD")
  expect_match(.np_plot_all_band_legend_labels("bootstrap", "lp-response-slice")[["simultaneous"]],
               "Bonferroni protection")
  expect_error(.np_conditional_lp_marginal(0, 0, 0, 0, 19L, .05, "pmzsd", NULL),
               "positive bootstrap scale")
  expect_equal(endpoints(draw(),"pointwise"),endpoints(normal,"pointwise"),tolerance=1e-12)
  ref <- as.data.frame(all,panel=1L,band="pointwise")
  radius <- qnorm(.975) * ref$std_error
  expect_equal(endpoints(normal,"pointwise"),
               cbind(ref$bias_corrected-radius,ref$bias_corrected+radius),tolerance=1e-12)
  expect_true(all(summary(draw(band="all",bootstrap="inid"))$bands$resampling=="inid"))
  expect_identical(globalenv()$.Random.seed,before)
  expect_error(np_conditional_bias_control("lp-response",pilot.bandwidth=h,simultaneous="other"),
               "slice-bonferroni")

  # Literal single-matrix calculation, independent of the tiled reducer.
  g <- all$panels[[1]]$grid
  ex <- data.frame(x=g$eval_1)
  ey <- data.frame(y=g$eval_2)
  prep <- .np_conditional_lp_prepare(b,d["x"],d["y"],ex,ey,TRUE,h)
  set.seed(42)
  roots <- .np_conditional_lp_draws(prep,133L)
  sd <- apply(roots,1L,stats::sd)
  scale <- stats::ave(sd,ex$x,FUN=max)
  critical <- unname(stats::quantile(apply(abs(roots/scale),2L,max),.95,type=1L))
  width <- pmax(scale*critical,stats::qnorm(.025/nrow(g),lower.tail=FALSE)*sd)
  expect_equal(endpoints(all,"simultaneous"),cbind(prep$center-width,prep$center+width),tolerance=1e-11)
})

test_that("CDF slice limits retain fitted flat and nonflat predictor rows", {
  withr::local_options(list(np.messages = FALSE, np.largeh = TRUE, np.largeh.rel.tol = .001))
  x <- data.frame(x = seq(-1, 1, length.out = 61L))
  y <- data.frame(y = sin(2*x$x))
  ex <- data.frame(x = c(-2, 0, 1, 0, 2))
  ey <- data.frame(y = c(-.75, 0, .75, -.25, .5))
  for (degree in 1:2) {
    make <- function(hy) npcdistbw(xdat = x, ydat = y, bws = c(hy, 46),
      bwscaling = FALSE, bandwidth.compute = FALSE, regtype = "lp",
      degree = degree, bernstein.basis = TRUE)
    b <- make(.3)
    h <- c(x = .5, y = .4)
    p <- .np_conditional_lp_prepare(b, x, y, ex, ey, TRUE, h)
    samples <- cbind(y$y, rev(y$y))
    levels <- .np_conditional_lp_cdf_levels(samples, p$plan)
    for (j in 1:2) {
      fit <- npcdist(bws = b, txdat = x, tydat = data.frame(y = samples[, j]),
                    exdat = ex, eydat = ey, se = FALSE)
      expect_equal(levels[, j], as.numeric(fitted(fit)), tolerance = 1e-11)
    }
    expect_error(.np_conditional_lp_response(make(1000), x, y, ex, ey, TRUE,
      h, 19L, .05, guarded = TRUE), "near-constant")
    z <- suppressWarnings(plot(b, xdat = x, ydat = y, errors = "bootstrap",
      center = "bias-corrected", band = "all", B = 99L, random.seed = 42L,
      perspective = TRUE, neval = 5L, output = "data"))
    expect_true(all(summary(z)$bands$resampling == "conditional-pilot"))
  }
})
