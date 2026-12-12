test_that("categorical IV case influences reproduce the joint deleted moment solves", {
  counts <- matrix(c(8, 1, 2, 2, 10, 3, 2, 1, 9), 3L)
  cells <- which(counts > 0L, arr.ind = TRUE)
  w <- factor(rep(c("m", "a", "t")[cells[, 1L]], times = counts),
              levels = c("m", "a", "t"))
  z <- ordered(rep(c("low", "med", "high")[cells[, 2L]], times = counts),
               levels = c("low", "med", "high"))
  i <- rev(seq_along(z))
  w <- w[i]
  z <- z[i]
  y <- as.integer(z) + cos(i + .3) + .1 * sin(3 * i)
  moment <- function(i) {
    instruments <- model.matrix(~ w - 1L)[i, , drop = FALSE]
    predictors <- model.matrix(~ factor(z) - 1L)[i, , drop = FALSE]
    unname(drop(solve(crossprod(instruments, predictors), crossprod(instruments, y[i]))))
  }
  keep <- seq_along(z)
  theta <- moment(keep)
  deleted <- vapply(keep, function(j) moment(keep[-j]), numeric(3L))
  rows <- -sqrt((length(keep)-1L)/length(keep)) * (deleted - rowMeans(deleted))
  result <- .np_iv_factor_process(z, w, y, levels(z)[c(3L, 1L)])
  expect_equal(result$center, theta[c(3L, 1L)], tolerance = 1e-12)
  expect_equal(result$rows, rows[c(3L, 1L), , drop = FALSE], tolerance = 1e-12)
  degenerate <- .np_iv_factor_process(z, w, (1e8 + c(.1,.3,.5))[z], levels(z))
  expect_identical(unname(degenerate$rows), matrix(0,3L,length(z)))
  expect_error(.np_plot_structural_gaussian(degenerate,.05,"pointwise",199L),"positive residual variation")
  relabel <- factor(w, levels = rev(levels(w)))
  permuted <- .np_iv_factor_process(z, relabel, 2 - 3*y, levels(z)[c(3L, 1L)])
  expect_equal(permuted$center, 2 - 3*result$center, tolerance=1e-12)
  expect_equal(permuted$rows, -3*result$rows, tolerance=1e-12)
  pure <- .np_iv_factor_process(z, z, y, levels(z))
  group <- split(y,z)
  diagonal <- vapply(group, function(a) (length(y)-1)/length(y)*sum((a-mean(a))^2)/(length(a)-1)^2, 0)
  expect_equal(unname(tcrossprod(pure$rows)), unname(diag(diagonal)), tolerance=1e-12)
  expect_error(.np_iv_factor_process(z, w, y, "unknown"), "observed categories")
  # A 2 by 2 table of ones has no first stage. Doubling its first cell
  # identifies the original but leaves a singular delete-one table.
  w <- factor(c("w1", "w2", "w1", "w2"))
  z <- factor(c("z1", "z1", "z2", "z2"))
  expect_error(.np_iv_factor_process(z, w, 1:4, levels(z)), "does not identify")
  i <- c(1:4, 1L)
  expect_error(.np_iv_factor_process(z[i], w[i], 1:5, levels(z)),
               "instrument category 'w1' and structural category 'z1'")
})

test_that("categorical IV intervals use the displayed family and report the requested law", {
  groups <- c(rep(1L, 11L), rep(2L, 3L), rep(1L, 3L), rep(2L, 13L))
  w <- factor(rep(c("alpha", "beta"), c(14L, 16L)))
  z <- ordered(groups, levels = 1:2)
  y <- 1.5 * groups + sin(seq_along(w)) + .1 * cos(seq_along(w))
  bw <- list(bw.E.y.w=.25, bw.E.E.y.w.z=.3, bw.E.phi.w=.23,
             bw.E.E.phi.w.z=.35, alpha=.07, alpha.iter=.07)
  fit <- npregiv(y, z, w, bw=bw, regtype="lc", method="Tikhonov")
  ordinary <- plot(fit, output="data")
  expect_identical(plot(fit, errors="none", output="data"), ordinary)
  gaussian <- plot(fit, center="bias-corrected", errors="asymptotic",
                   output="data", band="all", gaussian.draws=9999L)
  lp <- npregiv(y, z, w, bw=bw, regtype="lp", degree=3L, method="Tikhonov")
  other <- plot(lp, center="bias-corrected", errors="asymptotic", band="all", output="data")
  expect_equal(gaussian$panels[[1L]]$intervals, other$panels[[1L]]$intervals)
  bands <- summary(gaussian)$bands
  owner <- gaussian$inference$iv_levels
  expect_identical(dimnames(owner$covariance), list(levels(z),levels(z)))
  expect_equal(sqrt(unname(diag(owner$covariance))), gaussian$panels[[1L]]$values$std_error)
  contrast <- diff(tapply(y,w,mean))/diff(tapply(as.integer(z)-1L,w,mean))
  expect_equal(unname(diff(gaussian$panels[[1L]]$values$bias_corrected)), unname(contrast))
  expect_identical(nrow(gaussian$panels[[1L]]$grid), 2L)
  expect_equal(bands$gaussian_budget[bands$band=="simultaneous"], "9999")
  expect_true(all(is.na(bands$gaussian_budget[bands$band!="simultaneous"])))
  sample <- plot(fit, center="bias-corrected", errors="bootstrap", band="all",
                 interval="percentile", B=199L, output="data",
                 boot.control=np_boot_control(wild="rademacher"))
  actual <- summary(sample)$bands
  expect_true(all(actual$wild_multiplier=="rademacher" & actual$interval=="percentile"))
  expect_identical(summary(unserialize(serialize(sample,NULL)))$bands, actual)
  resolution <- sample$inference$iv_levels$components$simultaneous$resolution
  expect_identical(resolution$calibration, "joint bootstrap ranks")
  expect_equal(resolution$minimum_recommended, 79)
  expect_false(resolution$resolution_limited)
  expect_warning(small <- plot(fit, center="bias-corrected", errors="bootstrap",
                               band="bonferroni", B=19L, output="data"), class="np_band_resolution_warning")
  expect_true(small$inference$iv_levels$resolution$resolution_limited)
  expect_error(plot(fit, center="bias-corrected", errors="bootstrap",
                    bootstrap="fixed", interval="percentile", output="data"), "interval = 'sd'")
  expect_error(plot(fit, center="bias-corrected", errors="asymptotic",
                    B=199L, output="data"), "bootstrap controls")
  only <- npregiv(y, z, w, bw=bw, regtype="lc", method="Tikhonov", zeval=z[c(30L,30L)])
  one <- plot(only, center="bias-corrected", errors="asymptotic", band="all", output="data")
  a <- one$panels[[1L]]$intervals
  expect_identical(NROW(one$panels[[1L]]$grid), 1L)
  expect_equal(a$lower, rep(a$lower[1L],3L))
  expect_equal(a$upper, rep(a$upper[1L],3L))
  expect_null(one$request$gaussian_draws)
  expect_null(sample$request$gaussian_draws)
  expect_null(gaussian$request$interval)
  subset <- plot(only, center="bias-corrected", errors="asymptotic", band="all",
                 gaussian.draws=999L, data.rug=TRUE, data.overlay=TRUE, output="data")
  expect_null(subset$request$gaussian_draws)
  expect_identical(is.ordered(subset$panels[[1L]]$grid[[1L]]), is.ordered(z))
  expect_null(subset$panels[[1L]]$display$rug)
  expect_identical(levels(subset$panels[[1L]]$display$overlay$grid[[1L]]), as.character(z[30L]))
  expect_true(all(is.na(summary(one)$bands$gaussian_budget)))
})

test_that("only ordered IV levels shade separately and identify the displayed center", {
  w <- factor(rep(c("A","B"),each=24))
  z <- ordered(rep(c(1L,2L,1L,2L),times=c(19L,5L,5L,19L)))
  y <- as.numeric(z) + sin(seq_along(w))
  bw <- list(bw.E.y.w=.2,bw.E.y.z=.2,bw.resid.w=matrix(.2),
             bw.resid.fitted.w.z=matrix(.2),norm.index=1L)
  fit <- npregiv(y,z,w,bw=bw,regtype="lc")
  a <- plot(fit,errors="bootstrap",center="bias-corrected",band="all",B=199L,output="data")
  capture <- new.env(parent=emptyenv())
  capture$count <- 0L
  ns <- environment(.np_iv_factor_process)
  testthat::local_mocked_bindings(.np_plot_ordered_rectangles=function(x,lower,upper,fill,key) {
    capture$count <- capture$count + 1L
    capture$x <- x
    key$fill <- fill
  }, .np_plot_keyed_legend=function(args,key,ribbon) {
    capture$args <- args
    capture$key <- key
    capture$fill <- ribbon
  }, .package=getNamespaceName(ns))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(),add=TRUE)
  plot(a)
  expect_identical(capture$count, 1L)
  expect_equal(capture$x, 1:2)
  expect_equal(capture$args$legend[1:2], c("Regularized IV estimate","Corrected structural level"))
  expect_equal(capture$key, 4L)
  expect_true(nzchar(capture$fill))
  expect_match(capture$args$legend[capture$key], "standardized maximum")
  plot(a, band="pointwise")
  expect_identical(capture$count,1L)
  expect_null(capture$fill)
  plot(a, col.main="purple")
  expect_identical(capture$args$col[1L], graphics::par("col"))
  plot(a, col="tomato", col.main="purple")
  expect_identical(capture$args$col[1L], "tomato")
  a$panels[[1L]]$grid[[1L]] <- factor(a$panels[[1L]]$grid[[1L]], ordered=FALSE)
  plot(a)
  expect_identical(capture$count,3L)
  paired <- plot(fit, center="bias-corrected", errors="bootstrap", bootstrap="inid",
                 band="all", B=199L, output="data")
  plot(paired)
  expect_identical(capture$args$legend[1:2], c("Regularized IV estimate", "Fuller(1) structural level"))
  expect_true(nzchar(capture$fill))
})

test_that("externally evaluated IV bands retain the ordering of structural categories", {
  labels <- c("third", "first", "second")
  w <- factor(rep(1:3, each=30L))
  z <- ordered(labels[c(rep(1:3,c(22,5,3)),rep(1:3,c(4,23,3)),rep(1:3,c(3,5,22)))],
               levels=labels)
  y <- c(-.5,1,.1)[as.integer(z)] + sin(seq_along(w))
  bw <- list(bw.E.y.w=.12, bw.E.E.y.w.z=.14, bw.E.phi.w=.18, bw.E.E.phi.w.z=.16,
             alpha=.08, alpha.iter=.08)
  fit <- npregiv(y,z,w,regtype="lc",method="Tikhonov",bw=bw,zeval=z[c(90L,1L)])
  b <- plot(fit,errors="asymptotic",center="bias-corrected",band="all",output="data")
  p <- b$panels[[1L]]
  expect_true(is.ordered(p$grid[[1L]]))
  expect_identical(as.character(p$grid[[1L]]), labels[c(1L,3L)])
  expect_equal(p$values$estimate, as.numeric(fit$phi.eval)[2:1])
  expect_identical(row.names(b$inference[[1L]]$covariance),labels[c(1L,3L)])
})

test_that("IV independent pairs refit both stages on the original cases", {
  w <- factor(rep(1:3, each=25L))
  z <- ordered(c(rep(1:3,c(17,6,2)),rep(1:3,c(3,18,4)),rep(1:3,c(4,4,17))))
  y <- c(1,-.5,.2)[as.integer(z)] + sin(seq_along(z))
  bw <- list(bw.E.y.w=.12,bw.E.E.y.w.z=.14,bw.E.phi.w=.18,bw.E.E.phi.w.z=.16,
             alpha=.08,alpha.iter=.08)
  fit <- npregiv(y,z,w,bw=bw,regtype="lc",method="Tikhonov",zeval=z[c(75L,1L)])
  B <- 199L; n <- length(y)
  W <- model.matrix(~w-1); Z <- model.matrix(~factor(z)-1)
  reference <- function(i) {
    zi <- Z[i,,drop=FALSE];p <- qr.fitted(qr(W[i,,drop=FALSE]),zi)
    x <- p+(zi-p)/(n-3L)
    unname(drop(solve(crossprod(x,zi),crossprod(x,y[i])))[c(1L,3L)])
  }
  set.seed(78)
  take <- .np_plot_structural_sampler(n,B,"inid",1L)(1L,B)
  draws <- t(apply(take,2L,reference))
  lost <- sum(apply(take, 2L, function(i) qr(crossprod(W[i,,drop=FALSE], Z[i,,drop=FALSE]))$rank < 3L))
  center <- reference(seq_len(n))
  seed <- .Random.seed
  for (intr in c("sd","percentile")) {
    s <- plot(fit,errors="bootstrap",bootstrap="inid",center="bias-corrected",interval=intr,
              band="all",random.seed=78L,B=B,output="data")
    expect_identical(.Random.seed,seed)
    expect_identical(s$inference$iv_levels$resampling_law,"inid")
    expect_identical(s$inference$iv_levels$rank_deficient_draws, as.integer(lost))
    expect_null(s$request$wild)
    expect_equal(s$panels[[1L]]$values$bias_corrected,center,tolerance=1e-10)
    expect_equal(unname(s$inference$iv_levels$covariance),unname(cov(draws)),tolerance=1e-10)
    lim <- .np_plot_structural_boot_bounds(draws,center,"all",if(intr=="sd")"symmetric-sd"else intr,.05)
    for(scope in names(lim$bands)) {
      v <- s$panels[[1L]]$intervals
      got <- as.matrix(v[v$band==scope,c("lower","upper")])
      expect_equal(as.numeric(got),as.numeric(lim$bands[[scope]]),tolerance=1e-9)
    }
  }
  miss <- cbind(diag(9)[as.integer(w)+3L*(as.integer(z)-1L),],
                W*y,Z*y)
  # All nine observed cells remain in this draw, but all instrument rows
  # have the same distribution over structural levels.
  first.in.cell <- match(1:9, as.integer(w) + 3L * (as.integer(z)-1L))
  singular <- c(rep(first.in.cell, 8L), first.in.cell[1:3])
  measured <- .np_iv_factor_pairs_refit(miss, 3L, cbind(seq_len(n), singular), 1L, report.rank=TRUE)
  expect_equal(unname(measured[,4L]), c(0,1))
  expect_equal(unname(measured[2L,c(1L,3L)]), reference(singular), tolerance=1e-10)
  expect_error(.np_iv_factor_pairs_refit(miss,3L,matrix(rep(1L,n),n),7L),
               "draw 7 omits an instrument or structural category")
  expect_error(plot(fit,errors="bootstrap",bootstrap="inid",center="bias-corrected",
                    boot.control=np_boot_control(wild="rademacher"),output="data"),"wild multiplier")
})

test_that("categorical IV block SD preserves chronology and calibrates the displayed levels", {
  w <- factor(rep(c(1L,2L,1L,2L), each=15L))
  z <- ordered(rep(c(1L,2L,1L,2L,1L,2L,1L,2L), c(12L,3L,5L,10L,9L,6L,2L,13L)))
  i <- seq_along(z)
  y <- 2 * as.integer(z) + cos(i/2) + sin(i/7)
  bw <- list(bw.E.y.w=.12,bw.E.E.y.w.z=.14,bw.E.phi.w=.18,bw.E.E.phi.w.z=.16,
             alpha=.08,alpha.iter=.08)
  fit <- npregiv(y,z,w,bw=bw,regtype="lc",method="Tikhonov",zeval=z[c(25L,1L)])
  calculate <- function(law,scope,block=4L) {
    plot(fit,errors="bootstrap",bootstrap=law,center="bias-corrected",band=scope,
         B=99L,random.seed=117L,boot.control=np_boot_control(blocklen=block),output="data")
  }
  for(law in c("fixed","geom")) {
    combined <- calculate(law,"all")
    owner <- combined$inference$iv_levels
    expect_identical(owner$block_length,4L)
    expect_equal(sqrt(unname(diag(owner$covariance))),combined$panels[[1L]]$values$std_error)
    expect_match(owner$components$simultaneous$studentization,"chronologically")
    expect_true(all(summary(combined)$bands$resampling==law))
    for(scope in c("pointwise","simultaneous","bonferroni")) {
      alone <- calculate(law,scope)$panels[[1L]]$intervals
      e <- combined$panels[[1L]]$intervals
      expect_identical(alone$lower,e$lower[e$band==scope])
      expect_identical(alone$upper,e$upper[e$band==scope])
    }
  }
  # Cross-covariances use the original chronological order.
  data <- .np_iv_factor_pairs_setup(z,w,y,levels(z))
  rows <- .np_iv_factor_fuller_rows(data)
  rows <- rows-rowMeans(rows)
  expected <- tcrossprod(rows)
  for(j in 1:3) {
    cross <- tcrossprod(rows[,1:(length(y)-j),drop=FALSE],rows[,(1L+j):length(y),drop=FALSE])
    expected <- expected + (1-j/4)*(cross+t(cross))
  }
  expect_equal(unname(owner$covariance),unname(expected),tolerance=1e-10)
  expect_error(calculate("fixed","all",length(y)),"shorter than the sample")
  expect_error(calculate("geom","all",length(y)+1L),"blocklen")
})

test_that("IV blocks preserve chronological samples and their RNG continuation", {
  n <- 17L
  for (law in c("fixed", "geom")) for (block in c(1L, 4L, 17L)) {
    reference <- .np_block_indices_drawer(n, 11L, block, law)
    draw <- .np_iv_block_sampler(n, law, block)
    withr::with_seed(971L, {
      expected <- reference(1L, 11L)
      after <- stats::runif(2L)
    })
    withr::with_seed(971L, {
      expect_identical(cbind(draw(1L, 3L), draw(4L, 11L)), expected)
      expect_identical(stats::runif(2L), after)
    })
    withr::with_seed(971L, {
      draw(1L, 11L, expand = FALSE)
      expect_identical(stats::runif(2L), after)
    })
  }
})

test_that("geometric block task boundaries retain the literal serial stream", {
  withr::local_seed(509L)
  for (rng in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
    set.seed(509L, kind = rng, normal.kind = "Inversion")
    sampler <- .np_iv_block_sampler(2300L, "geom", 2L)
    sampler(1L, 4L, expand = FALSE)
    expected <- list(seed = .Random.seed, normals = rnorm(4L))
    set.seed(509L, kind = rng, normal.kind = "Inversion")
    for (i in seq_len(4L)) .np_iv_geom_advance(2300L, 2L)
    expect_identical(list(seed = .Random.seed, normals = rnorm(4L)), expected)
  }
})

test_that("overidentified IV levels and influences match observation-level two-stage least squares", {
  w <- factor(rep(1:3, each = 8L))
  z <- factor(c(1,1,1,1,1,1,2,2, 1,1,1,1,2,2,2,2, 1,1,2,2,2,2,2,2))
  y <- as.numeric(z) + sin(seq_along(z))
  instrument <- model.matrix(~ w - 1)
  structural <- model.matrix(~ z - 1)
  fit <- function(i) {
    projected <- qr.fitted(qr(instrument[i, , drop = FALSE]), structural[i, , drop = FALSE])
    unname(qr.coef(qr(projected), y[i]))
  }
  ids <- seq_along(y)
  deleted <- vapply(ids, function(i) fit(ids[-i]), numeric(2L))
  expected <- -sqrt((length(y) - 1) / length(y)) * (deleted - rowMeans(deleted))
  at <- c(2L, 1L, 2L)
  result <- .np_iv_factor_process(z, w, y, levels(z)[at])
  expect_equal(result$center, fit(ids)[at], tolerance = 1e-11)
  expect_equal(unname(result$rows), expected[at, , drop = FALSE], tolerance = 1e-11)
  flat <- .np_iv_factor_process(z, w, c(1e8 + .1, 1e8 - .3)[z], levels(z))
  expect_equal(unname(flat$rows), matrix(0, 2L, length(z)), tolerance = 1e-11)
  # One deletion from the first cell leaves equal probabilities in every row.
  ww <- factor(c(1,1,2,2,3,3,1))
  zz <- factor(c(1,2,1,2,1,2,1))
  expect_error(.np_iv_factor_process(zz, ww, seq_along(zz), levels(zz)), "deleting an observation")
  expect_error(.np_iv_factor_process(zz[-7L], ww[-7L], 1:6, levels(zz)), "does not identify")
})

test_that("rectangular Fuller pairs refit the limited-information root on each draw", {
  w <- factor(rep(1:3, each = 9L))
  z <- factor(c(1,1,1,1,1,1,1,2,2, 1,1,1,1,2,2,2,2,2, 1,1,2,2,2,2,2,2,2))
  j <- seq_along(z)
  y <- as.numeric(z) + sin(j) + .1*cos(2*j)
  s <- .np_iv_binary_fuller_setup(z, w, y, levels(z))
  # Compute the classical k-class coefficients directly on literal sample rows.
  refit <- function(i) {
    W <- model.matrix(~ factor(w[i]) - 1)
    X <- cbind(1, as.integer(z[i]) - 1)
    Y <- cbind(X[, 2L], y[i])
    Yc <- scale(Y, scale = FALSE)
    F <- qr.fitted(qr(W), Yc)
    H <- backsolve(chol(crossprod(Yc - F)), diag(2L))
    rho <- min(eigen(crossprod(F %*% H), symmetric = TRUE, only.values = TRUE)$values)
    k <- 1 + rho - 1/(length(i) - 3L)
    a <- solve(crossprod(X, X - k*qr.resid(qr(W), X)),
               crossprod(X, y[i] - k*qr.resid(qr(W), y[i])))
    c(a[1L], sum(a))
  }
  indices <- cbind(j, c(j[-1L], 4L), c(j[-12L], 25L))
  got <- .np_iv_binary_fuller_draws(s$observations, indices, 1L)
  expect_equal(unname(sweep(got[, 1:2], 2L, s$location, "+")),
               unname(t(apply(indices, 2L, refit))), tolerance = 1e-11)
  expect_identical(unname(got[, 3L]), rep(0, 3L))
  expect_error(.np_iv_binary_fuller_draws(s$observations, matrix(rep(j[1L], length(j)), ncol = 1L), 8L),
               "draw 8 omits")
  same <- .np_iv_binary_fuller_setup(z, w, c(.5, 1.5)[z], levels(z))
  expect_equal(same$local.center, c(0, 0))
  pure <- factor(1L + (w == "2"))
  fixed <- .np_iv_binary_fuller_setup(pure, w, y, levels(pure))
  expect_equal(fixed$local.center + fixed$location, as.numeric(tapply(y, pure, mean)), tolerance = 1e-12)
})

test_that("binary IV interval caps fit the automatic frame on draw and replay", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  w <- factor(rep(c("A", "B"), each = 24))
  z <- factor(rep(c(1, 2, 1, 2), c(19, 5, 5, 19)))
  bw <- list(bw.E.y.w = .2, bw.E.y.z = .2, bw.resid.w = matrix(.2),
             bw.resid.fitted.w.z = matrix(.2), norm.index = 1L)
  y <- as.numeric(z) + sin(seq_along(w))
  fit <- npregiv(y, z, w, bw = bw, regtype = "lc")
  original <- graphics::plot.xy
  caps <- list()
  testthat::local_mocked_bindings(plot.xy = function(xy, type, ...) {
    if (identical(type, "l") && length(xy$x) == 6L && xy$x[1] != xy$x[2]) {
      at <- c(1, 2, 4, 5)
      caps[[length(caps) + 1L]] <<- list(x = xy$x[at], y = xy$y[at],
        npc = graphics::grconvertX(xy$x[at], "user", "npc"))
    }
    original(xy, type, ...)
  }, .package = "graphics")
  saved <- plot(fit, errors = "asymptotic", center = "bias-corrected", output = "plot-data")
  bounds <- saved$panels[[1L]]$intervals
  plot(saved)
  expect_length(caps, 4L)
  for (i in seq_along(caps)) {
    expect_equal(caps[[i]]$x, c(.925, 1.075, 1.925, 2.075))
    expect_equal(caps[[i]]$y, rep(if (i %% 2L) bounds$lower else bounds$upper, each = 2L))
    expect_true(all(caps[[i]]$npc > 0 & caps[[i]]$npc < 1))
  }
  plot(saved, xlim = c(2, 1))
  expect_equal(graphics::par("usr")[1:2], c(2.04, .96))
  plot(saved, xaxs = "i")
  expect_equal(graphics::par("usr")[1:2], c(1, 2))
})

test_that("IV interval legends use the saved renderer without widening plain calls", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  w <- factor(rep(c("A", "B"), each = 24))
  z <- factor(rep(c(1, 2, 1, 2), c(19, 5, 5, 19)))
  bw <- list(bw.E.y.w = .2, bw.E.y.z = .2, bw.resid.w = matrix(.2),
             bw.resid.fitted.w.z = matrix(.2), norm.index = 1L)
  y <- as.numeric(z) + sin(seq_along(w))
  fit <- npregiv(y, z, w, bw = bw, regtype = "lc")
  positions <- character()
  original <- graphics::legend
  testthat::local_mocked_bindings(legend = function(x, ...) {
    positions <<- c(positions, x)
    original(x, ...)
  }, .package = "graphics")
  n <- 0L
  saved <- plot(fit, errors = { n <- n + 1L; "asymptotic" },
                center = "bias-corrected", legend = "top", output = "plot-data")
  expect_identical(n, 1L)
  plot(saved)
  plot(saved, legend = FALSE)
  expect_identical(positions, c("top", "top"))
  expect_error(plot(fit, legend = "top"), "unused plot argument: legend")
  expect_error(plot(fit, legend = stop("forced"), errors = "none"), "unused plot argument: legend")
  wrap <- function(...) plot(fit, ...)
  expect_silent(wrap(legend = "top", errors = "none", output = "data"))
  top <- function(...) plot(fit, legend = "top", ...)
  expect_error(top(errors = stop("forced"), typo = 1), "unused plot argument")
  expect_identical(top(errors = "asymptotic", center = "bias-corrected", output = "data"), saved)
  expect_identical(positions, c("top", "top"))
})
