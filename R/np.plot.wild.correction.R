# Finite wild correction at fixed tuning for a scalar local line. H estimates
# a level or first derivative. S evaluates the training means. For the same
# bank U as the fit draws, the corrected center is (H + K)y, where
# K = H diag(1 - rowMeans(U)) (I - S). Never form the full training matrix.
.np_plot_slope_support <- function(x, h, verify = FALSE) {
  z <- sort((x - mean(x)) / h)
  if (any(!is.finite(z)) || length(unique(z)) < 5L) return(FALSE)
  left <- findInterval(z - 1, z)
  right <- findInterval(z + 1, z)
  sums <- function(w) {
    s <- c(0, cumsum(w))
    s[right + 1L] - s[left + 1L]
  }
  m <- right - left
  # If all nearby coordinates coincide, roundoff in a second moment
  # must not turn the singular local certificate into a valid one.
  if (any(m < 6L) || any(z[right] == z[left + 1L])) return(FALSE)
  first <- sums(z) - z * m
  second <- sums(z * z) - z * (2 * first + m * z)
  # Bound each training leverage from the Gram matrix within one bandwidth.
  certified <- second > 0 & m - first^2 / second >= exp(.5) / .30
  if (isTRUE(all(certified))) return(TRUE)
  if (!verify || anyNA(certified)) return(FALSE)

  # Recheck just the unresolved neighborhoods with their actual Gaussian
  # weights. Distant observations cannot reduce the Schur complement.
  ordered <- sort(x)
  for (i in which(!certified)) {
    near <- ordered[seq.int(left[i] + 1L, right[i])]
    if (!.np_plot_ll_leverage((near - ordered[i]) / h)) return(FALSE)
  }
  TRUE
}

# Intercept leverage at a training site is the reciprocal of the weighted
# Schur complement for u = (x - site) / bandwidth. Keep each tied donor.
.np_plot_ll_leverage <- function(u) {
  w <- exp(-.5 * u^2)
  second <- sum(w * u^2)
  isTRUE(second > 0 && sum(w) - sum(w * u)^2 / second >= 1 / .30)
}

.np_plot_wild_design <- function(bws, X, G, y, gradient, slope) {
  if (inherits(bws, "sibandwidth")) {
    training <- function(ii)
      .np_plot_singleindex_hat_matrix_index(bws, X, X[ii, , drop = FALSE])
    evaluation <- function(first, last)
      .np_plot_singleindex_hat_matrix_index(bws, X, G[first:last, , drop = FALSE],
                                            s = as.integer(gradient))
  } else if (slope) {
    state <- .np_scoef_fit_internal(bws = bws, txdat = X, tydat = y, exdat = G,
      se = FALSE, iterate = FALSE, .np_coefficient_projection = 1L)
    tr <- .np_scoef_fit_internal(bws = bws, txdat = X, tydat = y,
      se = FALSE, iterate = FALSE, .np_coefficient_projection = 0L)
    clean <- function(s) !length(s$invalid) && !s$global && all(s$ridge == 0)
    if (!clean(state) || !clean(tr)) return(NULL)
    training <- .np_plot_scoef_row_owner(bws, X, NULL, y)
    evaluation <- function(first, last)
      .npscoef_coefficient_projection_block(state, first, last)
  } else {
    training <- function(ii)
      .npreghat_complete(bws = bws, txdat = X, exdat = X[ii, , drop = FALSE], output = "matrix")
    evaluation <- function(first, last)
      .npreghat_complete(bws = bws, txdat = X, exdat = G[first:last, , drop = FALSE],
                         s = if (gradient) 1L, output = "matrix")
  }
  list(training = training, evaluation = evaluation)
}

.np_plot_wild_tile <- function(design, first, last, average, x, g, y, gradient) {
  H <- design$evaluation(first, last)
  main <- rbind(H, sweep(H, 2L, 1 - average, "*"))
  map <- .np_plot_structural_pilot_map(main, 0, design$training, y, FALSE)
  j <- seq_len(nrow(H))
  D <- map$rows[j, , drop = FALSE]
  spread <- function(w) {
    squares <- w * w
    isTRUE(all(apply(squares, 1L, max) <= .25 * rowSums(squares)))
  }
  # Decide support from geometry alone. D omits the realized multiplier mean.
  if (any(rowSums(D^2) <= .Machine$double.eps * rowSums(H^2)) ||
      !all(map$leverage > 0 & map$leverage <= .30) ||
      !spread(H) || !spread(D) || !spread(H + D)) return(NULL)
  u <- x - mean(x)
  unit <- if (gradient) stats::sd(x) else 1
  moment <- if (gradient) 1 else g[first:last] - mean(x)
  scale <- if (gradient) 1 else stats::sd(x)
  if (!isTRUE(all(abs(rowSums(H) - as.numeric(!gradient)) * unit <= 1e-8,
                  abs(H %*% u - moment) <= 1e-8 * scale,
                  abs(rowSums(D)) * unit <= 1e-8,
                  abs(D %*% u) <= 1e-8 * scale))) return(NULL)
  K <- map$rows[nrow(H) + j, , drop = FALSE]
  list(K = K, residual = y - map$fitted, concentrated = !spread(K) || !spread(H + K))
}

.np_plot_wild_correction <- function(bws, xdat, exdat, ydat, gradient, B, wild, alpha, label) {
  if (!exists(".Random.seed", .GlobalEnv, inherits = FALSE) ||
      B < 2L || alpha >= .5 || NCOL(xdat) != 1L || NCOL(exdat) != 1L ||
      identical(RNGkind()[1L], "user-supplied")) return(NULL)
  X <- toFrame(xdat)
  G <- toFrame(exdat)
  x <- X[[1L]]
  g <- G[[1L]]
  y <- as.double(ydat)
  slope <- inherits(bws, "scbandwidth")
  index <- inherits(bws, "sibandwidth")
  h <- if (slope) bws[["bw"]][1L] else if (index)
    bws[["bandwidth"]][["index"]] else bws[["bandwidth"]][["x"]]
  if (!is.numeric(x) || !is.numeric(g) || any(!is.finite(c(x, g))) ||
      min(g) < min(x) || max(g) > max(x) || !isTRUE(length(h) == 1L && h > 0) ||
      !.np_plot_slope_support(x, h, verify = TRUE)) return(NULL)

  design <- .np_plot_with_local_compiled_eval(.np_plot_wild_design(bws, X, G, y, gradient, slope))
  if (is.null(design)) return(NULL)
  process <- .np_plot_wild_process(design, x, g, y, gradient, B, wild, label)
  if (is.null(process)) return(NULL)
  target <- if (index) {
    if (gradient) "Index gradient" else "Index link"
  } else if (slope) "Derivative along the sole predictor" else if (gradient)
    "Derivative of the conditional median" else "Conditional median"
  c(process, list(bandwidth = h, target = target, slope = slope, index = index))
}

.np_plot_wild_process <- function(design, x, g, y, gradient, B, wild, label) {
  n <- length(x)
  m <- length(g)
  # Only uniform multipliers are replayed. The original fit owns the stream.
  replay <- function(expr) {
    scope <- .np_rng_scope_capture(uniform.only = TRUE)
    on.exit(.np_rng_scope_restore(scope))
    force(expr)
  }
  average <- replay(.np_shape_wild_average(n, B, wild))
  tile <- function(first, last)
    .np_plot_with_local_compiled_eval(.np_plot_wild_tile(design, first, last, average, x, g, y, gradient))

  # Decide eligibility for the entire panel before dispatch. Retain one
  # tile in the common single-block case and stream extra tiles on demand.
  size <- .np_plot_wild_hat_block_rows(n, m)
  first.tile <- tile(1L, size)
  if (is.null(first.tile)) return(NULL)
  concentrated <- first.tile$concentrated
  if (size < m) {
    for (i in seq.int(size + 1L, m, by = size)) {
      extra <- tile(i, min(m, i + size - 1L))
      if (is.null(extra)) return(NULL)
      concentrated <- concentrated || extra$concentrated
    }
  }
  block <- function(first, last) {
    if (first == 1L) return(first.tile$K)
    rows <- tile(first, last)
    if (is.null(rows)) stop("wild projection geometry changed during replay", call. = FALSE)
    rows$K
  }
  delta <- replay(.np_plot_boot_from_hat_blocks_wild(
    hat.block.fun = block, neval = m, ntrain = n, ydat = first.tile$residual,
    fit.mean = numeric(n), B = B, wild = wild, progress.label = label, distributed = TRUE))
  list(draws = delta$t, concentrated = concentrated)
}

.np_plot_wild_limits <- function(T, D, center, band, alpha, label) {
  # Preserve the exact ranks of the original fit draws, including ties.
  a <- .np_plot_bootstrap_col_sds(T)
  d <- .np_plot_bootstrap_col_sds(D)
  if (band == "pmzsd") {
    half <- stats::qnorm(alpha / 2, lower.tail = FALSE) * (a + d)
    return(list(err = cbind(half, half), all.err = NULL, scale = a + d))
  }
  q <- if (max(d) == 0) 0 else alpha * max(d) / (max(a) + max(d))
  component <- function(draws, tail) {
    ref <- colMeans(draws)
    if (tail >= 2 * ncol(draws) / (.Machine$integer.max + 1))
      return(.np_plot_bootstrap_interval_summary(draws, center, tail, band, label,
        reference = ref))

    # A vanishing share may need more than an integer number of draws
    # in the resolution advisory. Keep the actual quantiles, including
    # their limiting values at zero. Only the warning has different text.
    .np_warning("The allocated tail is below bootstrap rank resolution. Retaining the requested draws.",
                call. = FALSE)
    b <- compute.bootstrap.quantile.bounds(draws, tail, band, warn.coverage = FALSE)
    deviations <- function(x) cbind(ref - x[, 1L], x[, 2L] - ref)
    if (band != "all") return(list(err = deviations(b), all.err = NULL))
    all <- lapply(b, deviations)
    list(err = all$pointwise, all.err = all)
  }
  fit <- component(T, alpha - q)
  if (max(d) == 0 && all(D == rep(colMeans(D), each = nrow(D)))) {
    fit$allocation <- c(fit = alpha)
    return(fit)
  }
  correction <- component(D, q)
  project <- function(w, b) w + pmax(abs(b[, 1L]), abs(b[, 2L]))
  fit$err <- project(fit$err, correction$err)
  if (band == "all") fit$all.err <- Map(project, fit$all.err, correction$all.err)
  fit$allocation <- c(fit = alpha - q, correction = q)
  fit
}

.np_plot_wild_joint_payload <- function(boot, delta, boxplots, band, alpha, label) {
  center <- 2 * boot$t0 - colMeans(boot$t)
  limits <- .np_plot_wild_limits(boot$t, delta$draws, center, band, alpha, label)
  normal <- identical(band, "pmzsd")
  allocation <- limits$allocation
  resolution <- if (!normal) {
    m <- if (band == "pointwise") 1 else ncol(boot$t)
    nrow(boot$t) < ceiling(2 * m / min(allocation) - 1)
  }
  if (delta$concentrated)
    .np_warning(paste("The realized wild correction concentrates weight on few observations.",
                      "Retaining all draws. Coverage may be unreliable."), call. = FALSE)
  info <- list(construction = "joint-wild-pilot", B = nrow(boot$t), law = "wild",
    calibration.method = if (normal) "normal bound" else "split ranks",
    target = delta$target, resolution.limited = resolution,
    conditioning = paste("Fixed design, bandwidth and wild bank.",
      if (isTRUE(delta[["index"]])) "Supplied direction held fixed." else
      if (delta$slope) "Local linear derivative." else
        "The transformed conditional mean equals the original median. The offset is fixed.",
      "Residual smoothing bias may remain, especially near boundaries."),
    structural.pilot = list(model = "Finite wild local line", bandwidth = delta$bandwidth,
                            allocation = allocation, concentrated = delta$concentrated))
  list(boot.err = cbind(limits$err, center), bxp = boxplots,
       boot.all.err = limits$all.err, inference = info)
}
