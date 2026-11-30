# Invert the root-calibrated score with its main/wide displacement allowance.
# The two positive mixtures are monotone; their linear combinations need not be.
.np_plot_quantile_score_hull <- function(cdf, support, knots, tau, radius) {
  cuts <- seq(knots[1L], knots[2L], length.out = 65L)
  # Carry the actual CDF values on each surviving cell into its two children.
  edges <- c(support[1L], cuts, support[2L])
  values <- cdf(edges)
  left <- edges[-length(edges)]
  right <- edges[-1L]
  a <- values[-nrow(values), , drop = FALSE]
  b <- values[-1L, , drop = FALSE]
  for (level in 0:3) {
    lower <- pmin(a[, 1L], 3*a[, 1L] - 2*b[, 2L])
    upper <- pmax(b[, 1L], 3*b[, 1L] - 2*a[, 2L])
    keep <- lower <= tau + radius & upper >= tau - radius
    if (!any(keep)) stop("quantile score acceptance set is empty", call. = FALSE)
    left <- left[keep]
    right <- right[keep]
    if (level == 3L) break
    refine <- is.finite(left) & is.finite(right) & left < right
    if (!any(refine)) break
    a <- a[keep, , drop = FALSE]
    b <- b[keep, , drop = FALSE]
    mid <- left[refine]/2 + right[refine]/2
    middle <- cdf(mid)
    a <- rbind(a[!refine, , drop = FALSE], a[refine, , drop = FALSE], middle)
    b <- rbind(b[!refine, , drop = FALSE], middle, b[refine, , drop = FALSE])
    right <- c(right[!refine], mid, right[refine])
    left <- c(left[!refine], left[refine], mid)
  }
  c(min(left), max(right))
}

.np_plot_quantile_score_chunk <- function(size, factors, law, blocklen) {
  n <- ncol(factors)
  noise <- if (law == "gaussian") matrix(rnorm(n*size), n) else
    .np_plot_lsq_counts(size, n, law, blocklen) - 1L
  t(abs(factors %*% noise))
}

.np_plot_quantile_score_draws <- function(B, factors, law, blocklen) {
  n <- ncol(factors)
  .npRmpi_bootstrap_fanout_enabled(n = n, B = B, chunk.size = 32L, what = "quantile score")
  tasks <- .npRmpi_bootstrap_chunk_tasks(B, 32L, with.seeds = FALSE)
  advance <- function(task) {
    if (law == "gaussian") invisible(rnorm(n * task$bsz)) else
      invisible(.np_plot_lsq_counts(task$bsz, n, law, blocklen))
  }
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks, advance, normal.draws = law == "gaussian")
  worker <- function(task, factors, law, blocklen) {
    .npRmpi_bootstrap_use_task_rng(task)
    .np_plot_quantile_score_chunk(task$bsz, factors, law, blocklen)
  }
  .npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out = nrow(factors),
    what = "quantile score", profile.where = "mpi.applyLB:quantile-score",
    progress.label = "Calibrating quantile scores at the fitted roots",
    factors = factors, law = law, blocklen = blocklen)
}

.np_plot_quantile_score_interval <- function(bws, x, y, grid, tau, B, alpha, band, law, blocklen,
  controls=list(tol=1.490116e-4, small=1.490116e-5, itmax=10000L)) {
  m <- nrow(grid)
  product <- ncol(x)==2L
  if (!product) {
    x <- x[[1L]]
    grid <- grid[[1L]]
  }
  y <- y[[1L]]
  n <- length(y)
  if (8 * (as.double(n) * (m * length(tau) * 4 + 520 * 8) +
      as.double(B) * m * length(tau) * 3) > 128 * 1024^2)
    stop("quantile score bands exceed the bounded plot workspace", call. = FALSE)
  hx <- .npcdhat_physical_bandwidth(bws, "x")
  hy <- .npcdhat_physical_bandwidth(bws, "y")
  known <- if (bws$cykerbound == "fixed") c(bws$cykerlb, bws$cykerub) else c(-Inf, Inf)
  knots <- c(max(known[1L], min(y) - 8*sqrt(2)*hy), min(known[2L], max(y) + 8*sqrt(2)*hy))
  response <- function(z, h) {
    ans <- matrix(0, length(z), n)
    ans[z >= known[2L], ] <- 1
    inside <- z > known[1L] & z < known[2L]
    if (!any(inside)) return(ans)
    g <- z[inside]
    delta <- outer(g, y, "-")
    ans[inside, ] <- if (bws$cykerbound == "fixed") {
      axis <- list(grid = g, kernel = bws$cykertype, ann = FALSE, bounded = TRUE, bounds = known)
      .np_udist_nn_kernel_rows(axis, y, delta, rep(h, length(g)), FALSE)
    } else switch(bws$cykertype, gaussian = pnorm(delta/h),
      epanechnikov = .np_conditional_epan_cdf(delta/h), uniform = punif(delta/h, -1, 1))
    ans
  }
  weights <- function(h) {
    if (bws$cxkertype == "beta")
      return(t(.np_conditional_fixed_beta_x(x, grid, h, c(bws$cxkerlb, bws$cxkerub))))
    if (bws$cxkertype == "gaussian") return(t(.np_conditional_gaussian_x_weights(x, grid, h)))
    t(.np_conditional_compact_x_weights(x, grid, h, bws$cxkertype))
  }
  if (product) {
    pair <- .np_conditional_profile_weights(bws,x,grid)
    main <- t(pair$main)
    wide <- t(pair$wide)
  } else {
    main <- weights(hx)
    wide <- weights(sqrt(2)*hx)
  }
  norm <- sqrt(rowSums((2*main-wide)^2))
  labels <- .npqreg_tau_labels(tau)
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  one <- function(probability) {
    root <- function(w, h) {
      fn <- function(z) sum(w * response(z, h)) - probability
      limits <- range(y)
      if (fn(limits[1L]) >= 0 || fn(limits[2L]) <= 0)
        stop("quantile center requires an interior fitted crossing", call. = FALSE)
      accuracy <- min(diff(limits)*1e-11, controls$tol*diff(limits)+controls$small)
      z <- uniroot(fn, limits, tol=max(.Machine$double.eps*max(abs(limits)),accuracy),
                   maxiter=controls$itmax, check.conv=TRUE)$root
      # Compact CDFs may plateau exactly at tau.
      if (bws$cykertype %in% c("uniform", "epanechnikov")) {
        radius <- if (bws$cykertype == "uniform") h else sqrt(5)*h
        if (!any(w > 0 & abs(y-z) < radius))
          stop("quantile center has no positive density at its root", call. = FALSE)
      }
      z
    }
    roots <- vapply(seq_len(m), function(i) root(main[i, ], hy), numeric(1L))
    wider <- vapply(seq_len(m), function(i) root(wide[i, ], sqrt(2)*hy), numeric(1L))
    p <- response(roots, hy)
    q <- response(roots, sqrt(2)*hy)
    s0 <- sqrt(probability * (1-probability)) * norm
    f <- (2*main*(p-rowSums(p*main)) - wide*(q-rowSums(q*wide))) / s0
    list(center = 2*roots-wider, score = f, scale = s0)
  }
  plans <- lapply(setNames(tau, labels), one)
  simulated <- .np_plot_quantile_score_draws(B, do.call(rbind, lapply(plans, "[[", "score")), law, blocklen)
  one.band <- function(j) {
    spec <- plans[[j]]
    maxima <- simulated[, (j-1L)*m + seq_len(m), drop = FALSE]
    joint <- unname(quantile(apply(maxima, 1L, max), 1-alpha, type = 1L))
    cut <- lapply(setNames(scopes, scopes), function(scope) switch(scope,
      simultaneous = rep(joint, m),
      pointwise = apply(maxima, 2L, quantile, probs = 1-alpha, names = FALSE, type = 1L),
      bonferroni = pmax(joint, apply(maxima, 2L, quantile, probs = 1-alpha/m, names = FALSE, type = 1L))))
    widths <- lapply(cut, function(k) {
      ends <- vapply(seq_len(m), function(i) {
        cdf <- function(z) cbind(response(z, hy) %*% main[i, ], response(z, sqrt(2)*hy) %*% wide[i, ])
        .np_plot_quantile_score_hull(cdf, known, knots, tau[j], k[i]*spec$scale[i])
      }, numeric(2L))
      cbind(lower = spec$center-ends[1L, ], upper = ends[2L, ]-spec$center)
    })
    list(err = cbind(widths[[if (band == "all") "simultaneous" else band]], center = spec$center),
         all.err = widths, critical = cut)
  }
  members <- lapply(setNames(seq_along(tau), labels), one.band)
  resolution <- .np_band_resolution(B, rep("quantile", m), alpha, rep(TRUE, m), scopes)
  .np_band_resolution_warn(resolution)
  err <- members[[1L]]$err
  all.err <- members[[1L]]$all.err
  if (length(tau) > 1L) {
    err <- array(unlist(lapply(members, "[[", "err"), use.names = FALSE),
                 c(m, 3L, length(tau)), list(NULL, colnames(err), labels))
    all.err <- lapply(members, "[[", "all.err")
  }
  list(err = err, all.err = all.err, se = NULL,
       inference = list(construction = "conditional-quantile-score-inversion",
         calibration.method = "score-envelope", law = law, draws = B, resolution = resolution,
         target = "conditional quantile at the displayed predictors",
         scope = "displayed predictor grid separately for each quantile probability",
         conditioning = "selected predictor and response bandwidths",
         endpoint.construction = "outer enclosure of the null-scaled root score with main/wide displacement",
         grid.size = m, settings = list(critical.components = list(
           critical = lapply(members, "[[", "critical"), effective.count = 1/norm^2,
           response.support = known, block.length = if (law %in% c("fixed","geom")) blocklen)),
         coverage.status = "experimental"))
}
