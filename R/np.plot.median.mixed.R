.np_mixed_median_request <- function(b, args, selection) {
  reg <- b[["reg.bws"]]
  eligible <- isTRUE(reg[["ncon"]] == 1L && reg[["nord"]] == 1L && reg[["nuno"]] == 0L &&
    length(b[["tau"]]) == 1L && b[["tau"]] == .5 && length(args[["tau"]]) == 1L &&
    args[["tau"]] == .5 && reg[["regtype"]] == "ll" && reg[["type"]] == "fixed" &&
    reg[["ckertype"]] == "gaussian" && reg[["ckerorder"]] == 2L &&
    reg[["ckerbound"]] == "none") &&
    identical(args[["plot.errors.method"]], "bootstrap") &&
    identical(args[["plot.errors.center"]], "bias-corrected") &&
    is.null(selection[["interval"]]) && is.null(args[["bias.control"]]) &&
    is.null(args[["plot.errors.boot.calibration"]]) &&
    (is.null(args[["plot.errors.boot.method"]]) || identical(args[["plot.errors.boot.method"]], "inid")) &&
    (is.null(args[["plot.errors.boot.nonfixed"]]) || identical(args[["plot.errors.boot.nonfixed"]], "exact")) &&
    !isTRUE(args[["plot.bxp"]])
  if (!eligible) return(FALSE)
  call <- b[["call"]]
  if (!is.call(call)) return(FALSE)
  if (.np_plot_lsq_fixed_target(b))
    return(identical(b[["scale.type"]], "supplied") &&
           all(c("scale", "delta") %in% names(call)) &&
           identical(call[["bandwidth.compute"]], FALSE))
  identical(b[["scale.type"]], "pilot-ll") &&
    is.null(b[["optim"]][["fixed.delta"]]) && isTRUE(b[["optim"]][["num.feval"]] > 1L)
}

.np_mixed_median_unavailable <- function(message) {
  e <- simpleError(message)
  e$role <- "mixed median"
  class(e) <- c("np_lsq_profile_unavailable", class(e))
  stop(e)
}

.np_mixed_median_prepare <- function(b) {
  fixed <- .np_plot_lsq_fixed_target(b)
  x <- as.data.frame(b[["xdat"]])
  r <- which(vapply(x, is.numeric, TRUE))
  j <- which(vapply(x, is.ordered, TRUE))
  y <- as.numeric(b[["ydat"]])
  if (length(r) != 1L || length(j) != 1L || anyNA(x) || any(!is.finite(x[[r]])) ||
      length(y) != nrow(x) || any(!is.finite(y)))
    .np_mixed_median_unavailable("incomplete median training data")
  groups <- split(seq_len(nrow(x)), x[[j]], drop = FALSE)
  h <- .np_plot_lsq_row_recipe(b[["reg.bws"]])$bws[r]
  minimum <- if (fixed) 3L else 5L
  if (!isTRUE(is.finite(h) && h > 0) || any(lengths(groups) < minimum))
    .np_mixed_median_unavailable("insufficient within-group support")
  if (fixed) {
    transformed <- y + stats::qnorm(b[["delta"]]) * b[["scale"]]
    if (any(!is.finite(transformed)) ||
        !isTRUE(all.equal(as.numeric(transformed), as.numeric(b[["qdat"]]), tolerance = 1e-12)))
      .np_mixed_median_unavailable("inconsistent supplied transformation")
    y <- as.numeric(transformed)
  }
  job <- list(y = y, z = x[[r]], r = r, j = j, n = nrow(x), h = h,
              groups = groups)
  if (fixed) job[["fixed.shift"]] <- TRUE
  job
}

# Solve the smooth check score and differentiate both its fitted polynomial
# and the residual scale. The Kish size is a fixed tuning quantity.
.np_mixed_median_check <- function(V, y, w, target) {
  n.eff <- sum(w)^2 / sum(w^2)
  K <- crossprod(V, w * V)
  if (!isTRUE(rcond(K) > 1e-10)) .np_mixed_median_unavailable("local rank loss")
  co <- drop(solve(K, crossprod(V, w * y)))
  e <- y - drop(V %*% co)
  v <- sum(w * e^2) / sum(w)
  if (!is.finite(v) || v <= 0) .np_mixed_median_unavailable("unidentified local scale")
  a <- sqrt(v) / n.eff^(1/3)
  da <- a * w * (e^2/v - 1) / (2 * sum(w))
  for (iter in seq_len(35L)) {
    norm <- sqrt(a*a + e*e)
    curvature <- w * a*a / norm^3
    H <- crossprod(V, curvature * V)
    score <- w * e / norm
    g <- crossprod(V, score)
    if (max(abs(g)) < 1e-10 * sum(w)) break
    if (iter == 35L) .np_mixed_median_unavailable("unresolved local median")
    step <- drop(solve(H, g))
    u <- drop(V %*% step)
    scale <- 1
    if (max(abs(g)) > 1e-7 * sum(w)) {
      loss <- sum(w * norm)
      descent <- sum(step * g) * .0001
      while (sum(w * sqrt((e - scale*u)^2 + a*a)) > loss - scale*descent &&
             scale > 1e-12) scale <- scale/2
    }
    co <- co + scale * step
    e <- y - drop(V %*% co)
  }
  if (!isTRUE(rcond(H) > 1e-10)) .np_mixed_median_unavailable("local median rank loss")
  A <- solve(H, t(V))
  lever <- colSums(t(V)*A) * curvature
  if (any(1 - lever <= 1e-10)) .np_mixed_median_unavailable("unit local median leverage")
  L <- A[target, ]
  motion <- sum(L * w * a * e / norm^3)
  list(center = co[target], influence = (L * score - motion * da) / (1 - lever),
       sign = sum((L * w)^2), width = a, leverage = max(lever))
}

.np_mixed_median_sites <- function(job, grid, component, gradients) {
  slope <- gradients && component == job$r
  difference <- gradients && component == job$j
  d <- if (slope) 3L else 2L
  h <- job$h * job$n^(.2 - 1/(3 + 2*d))
  u <- grid[[job$r]]
  g <- match(as.character(grid[[job$j]]), names(job$groups))
  m <- length(u)
  y <- job$y
  center <- benchmark <- leverage <- numeric(m)
  influence <- matrix(0, m, job$n)
  spacing <- rep(h, m)
  radius <- pmax(d + 2L, ceiling(sqrt(lengths(job$groups))))
  for (i in seq_len(m)) {
    a <- if (difference) max(2L, g[i]) else g[i]
    groups <- if (difference) c(a, a - 1L) else a
    for (k in groups) {
      ii <- job$groups[[k]]
      j <- radius[k]
      distance <- abs(job$z[ii] - u[i])
      spacing[i] <- max(spacing[i], sort.int(distance, partial = j)[j])
    }
    for (k in groups) {
      ii <- job$groups[[k]]
      delta <- job$z[ii] - u[i]
      t <- delta / spacing[i]
      W <- exp(-.5*t*t)
      # A selected near-global bandwidth can make every polynomial
      # column numerically tiny. Change coordinates, never the weights.
      unit <- min(spacing[i], max(abs(delta)))
      if (unit == 0) .np_mixed_median_unavailable("no local variation")
      if (unit < spacing[i]) t <- delta / unit
      V <- if (slope) cbind(1, t, t*t, t*t*t) else cbind(1, t, t*t)
      result <- tryCatch(.np_mixed_median_check(V, y[ii], W, 1L + slope),
        error = function(e) .np_mixed_median_unavailable(conditionMessage(e)))
      mult <- (if (k == a) 1 else -1) / (if (slope) unit else 1)
      center[i] <- center[i] + mult * result$center
      influence[i, ii] <- mult * result$influence
      benchmark[i] <- benchmark[i] + mult^2 * result$sign
      leverage[i] <- max(leverage[i], result$leverage)
    }
  }
  list(center = center, F = influence - rowMeans(influence),
       benchmark = sqrt(benchmark), leverage = leverage,
       h = spacing, d = d, slope = slope, difference = difference)
}

.np_mixed_median_band <- function(job, grid, component, gradients, B, alpha, band) {
  if (isTRUE(job[["fixed.shift"]]))
    return(.np_supplied_median_band(job, grid, component, gradients, B, alpha, band))
  m <- nrow(grid)
  size <- max(1L, min(256L, floor(2^19 / max(job$n, B))))
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check("inid", NULL, m > size, seed = seed)
  center <- se <- df <- marginal <- radius <- benchmark <- leverage <- numeric(m)
  maximum <- numeric(B)
  unresolved <- logical(B)
  rank <- min(B, ceiling((1 - alpha) * (B + 1)))
  for (first in seq.int(1L, m, by = size)) {
    ii <- first:min(first + size - 1L, m)
    model <- .np_mixed_median_sites(job, grid[ii, , drop = FALSE], component, gradients)
    radius[ii] <- model$h
    benchmark[ii] <- model$benchmark
    leverage[ii] <- model$leverage
    center[ii] <- model$center
    se[ii] <- sqrt(rowSums(model$F^2))
    if (any(!is.finite(se[ii]) | se[ii] <= 0))
      .np_mixed_median_unavailable("zero joint case variation")
    A <- model$F / se[ii]
    df[ii] <- 1 / rowSums(A^4)
    draw <- .np_plot_pair_pivot(A, B, rank, seed)
    if (first == 1L) end <- draw$end
    else if (!identical(end, draw$end))
      stop("Median score streams disagree across grid tiles.", call. = FALSE)
    unresolved <- unresolved | draw$unresolved
    marginal[ii] <- draw$marginal
    maximum <- pmax(maximum, draw$maximum)
    .np_plot_progress_notify(stage = "Calibrating median scores", done = max(ii),
                             total = m, unit = "grid")
  }
  point <- pmax(marginal, stats::qt(alpha/2, df, lower.tail = FALSE))
  joint <- max(point, sort.int(maximum, partial = rank)[rank])
  if (!is.finite(joint)) .np_mixed_median_unavailable("unresolved joint cutoff")
  assign(".Random.seed", end, .GlobalEnv)
  multiple <- pmax(joint, stats::qt(alpha/(2*m), df, lower.tail = FALSE))
  scale <- pmax(se, benchmark)
  width <- function(k) cbind(lower = scale*k, upper = scale*k)
  widths <- list(pointwise = width(point), simultaneous = width(joint),
                 bonferroni = width(multiple))
  err <- cbind(widths[[if (band == "all") "simultaneous" else band]], center = center)
  conditions <-
    paste("Direct smooth median. The fitted transformation cancels.",
          "Residual scale estimated, design tuning held fixed.",
          "Widths use the larger of the score SD and conditional sign benchmark")
  if (any(unresolved))
    conditions <- paste0(conditions, ". ", sum(unresolved),
                         " draws with uncertain roots bounded by infinity")
  list(err = err, all.err = widths, se = se,
    inference = list(se = se, construction = "mixed-median-score",
      calibration.method = "re-studentized pairs score",
      resolution.limited = ((B + 1) * alpha < 1),
      endpoint.construction = paste("Re-studentized case scores and a concentration-based t benchmark",
        "for the corrected within-group polynomial. Joint limits use a common maximum."),
      correction = "Within-group smooth median polynomial",
      law = "inid", target = if (model$difference) "adjacent median difference" else
        if (model$slope) "median slope" else "conditional median",
      conditioning = paste0(conditions, ". Fixed tuning and independent cases. ",
        "Requires smooth local structure and a regular median. The t benchmark is approximate."),
      settings = list(critical.components = list(degree = model$d, pilot.width = radius,
        rank = rank, simultaneous = joint, df = df,
        unresolved.draws = sum(unresolved), empirical = marginal,
        joint.empirical = sort.int(maximum, partial = rank)[rank], leverage = leverage,
        sign.benchmark = benchmark)),
      scope = "one median target across the displayed grid", draws = B,
      coverage.status = "approximate", grid.size = m))
}

.np_supplied_median_sites <- function(job, grid, component, gradients) {
  slope <- gradients && component == job$r
  difference <- gradients && component == job$j
  d <- if (slope) 3L else 2L
  h <- job$h * job$n^(.2 - 1/(3 + 2*d))
  if (slope) {
    width <- stats::sd(job$z)
    middle <- stats::IQR(job$z) / sqrt(3)
    if (middle > 0) width <- min(width, middle)
    h <- min(h, width * job$n^(-1/5))
  }
  u <- grid[[job$r]]
  g <- match(as.character(grid[[job$j]]), names(job$groups))
  m <- length(u)
  y <- job$y
  leverage <- residual <- numeric(m)
  row <- influence <- matrix(0, m, job$n)
  spacing <- rep(h, m)
  # Keep a residual degree of freedom for the leverage correction.
  degree <- pmin(d, lengths(job$groups) - 2L)
  radius <- pmax(degree + 2L, ceiling(sqrt(lengths(job$groups))))
  for (i in seq_len(m)) {
    a <- if (difference) max(2L, g[i]) else g[i]
    groups <- if (difference) c(a, a - 1L) else a
    # The variance calculation lives in the residual space. A difference
    # can use information from both distinct contributing groups.
    residual[i] <- sum(lengths(job$groups[groups]) - degree[groups] - 1L)
    for (k in groups) {
      ii <- job$groups[[k]]
      j <- radius[k]
      distance <- abs(job$z[ii] - u[i])
      spacing[i] <- max(spacing[i], sort.int(distance, partial = j)[j])
    }
    for (k in groups) {
      ii <- job$groups[[k]]
      delta <- job$z[ii] - u[i]
      t <- delta / spacing[i]
      W <- exp(-.5*t*t)
      # A selected near-global bandwidth can make every polynomial
      # column numerically tiny. Change coordinates, never the weights.
      unit <- min(spacing[i], max(abs(delta)))
      if (unit == 0) .np_mixed_median_unavailable("no local variation")
      if (unit < spacing[i]) t <- delta / unit
      V <- switch(degree[k], cbind(1, t), cbind(1, t, t*t), cbind(1, t, t*t, t*t*t))
      K <- crossprod(V, W*V)
      if (!isTRUE(rcond(K) >= 1e-10))
        .np_mixed_median_unavailable("insufficient local polynomial rank")
      A <- solve(K, t(W*V))
      L <- A[1L + slope, ] * (if (k == a) 1 else -1) / (if (slope) unit else 1)
      estimate <- drop(V %*% (A %*% y[ii]))
      e <- y[ii] - estimate
      if (max(abs(e)) <= 64 * .Machine$double.eps * max(abs(y[ii]), abs(estimate)))
        .np_mixed_median_unavailable("unresolved within-group residual variation")
      v <- 1 - colSums(t(V)*A)
      if (any(v <= 1e-10)) .np_mixed_median_unavailable("unit local polynomial leverage")
      leverage[i] <- max(leverage[i], 1 - min(v))
      row[i, ii] <- L
      influence[i, ii] <- L * e/v
    }
  }
  center <- drop(row %*% y)
  list(center = center, F = influence - rowMeans(influence),
       leverage = leverage, residual = residual,
       h = spacing, d = if (all(degree == d)) d else degree, slope = slope, difference = difference)
}

.np_supplied_median_band <- function(job, grid, component, gradients, B, alpha, band) {
  m <- nrow(grid)
  size <- max(1L, min(256L, floor(2^19 / max(job$n, B))))
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check("inid", NULL, m > size, seed = seed)
  center <- se <- df <- marginal <- radius <- leverage <- numeric(m)
  effective <- residual <- numeric(m)
  maximum <- numeric(B)
  unresolved <- logical(B)
  alternate <- NULL
  concentrated <- FALSE
  rank <- min(B, ceiling((1 - alpha) * (B + 1)))
  for (first in seq.int(1L, m, by = size)) {
    ii <- first:min(first + size - 1L, m)
    model <- .np_supplied_median_sites(job, grid[ii, , drop = FALSE], component, gradients)
    radius[ii] <- model$h
    leverage[ii] <- model$leverage
    center[ii] <- model$center
    se[ii] <- sqrt(rowSums(model$F^2))
    if (any(!is.finite(se[ii]) | se[ii] <= 0))
      .np_mixed_median_unavailable("zero joint case variation")
    A <- model$F / se[ii]
    effective[ii] <- 1 / rowSums(A^4)
    residual[ii] <- model$residual
    df[ii] <- pmin(effective[ii], residual[ii])
    concentrated <- concentrated || .np_plot_pair_concentrated(effective[ii], ncol(A), alpha)
    draw <- .np_plot_pair_pivot(A, B, rank, seed, adaptive = TRUE)
    alternate <- .np_plot_pair_alternate(alternate, draw, ii, rank, m > size || concentrated)
    if (first == 1L) end <- draw$end
    else if (!identical(end, draw$end))
      stop("Median score streams disagree across grid tiles.", call. = FALSE)
    unresolved <- unresolved | draw$unresolved
    marginal[ii] <- draw$marginal
    maximum <- pmax(maximum, draw$maximum)
    .np_plot_progress_notify(stage = "Calibrating median scores", done = max(ii),
                             total = m, unit = "grid")
  }
  original <- concentrated || sum(unresolved) > B - rank
  if (original) {
    marginal <- alternate$point
    maximum <- alternate$maximum
  }
  point <- pmax(marginal, stats::qt(alpha/2, df, lower.tail = FALSE))
  joint <- max(point, sort.int(maximum, partial = rank)[rank])
  if (!is.finite(joint)) .np_mixed_median_unavailable("unresolved joint cutoff")
  assign(".Random.seed", end, .GlobalEnv)
  multiple <- pmax(joint, stats::qt(alpha/(2*m), df, lower.tail = FALSE))
  width <- function(k) cbind(lower = se*k, upper = se*k)
  widths <- list(pointwise = width(point), simultaneous = width(joint),
                 bonferroni = width(multiple))
  err <- cbind(widths[[if (band == "all") "simultaneous" else band]], center = center)
  conditions <- "Supplied scale and shift fixed. The transformed conditional mean must equal the median"
  if (original)
    conditions <- paste0(conditions,
      if (concentrated) ". Concentrated case scores" else ". Unresolved maximum rank",
      ". ", sum(unresolved),
      " unresolved draws in the initial calibration. Every draw and site uses the original corrected score SD")
  else if (any(unresolved))
    conditions <- paste0(conditions, ". ", sum(unresolved),
                         " draws with uncertain roots bounded by infinity")
  list(err = err, all.err = widths, se = se,
    inference = list(se = se, construction = "mixed-median-score",
      calibration.method = if (original) "original-scale pairs score" else
        "re-studentized pairs score",
      resolution.limited = ((B + 1) * alpha < 1),
      endpoint.construction = paste(if (original) "Original-scale" else "Re-studentized",
        "case scores and a concentration-based t benchmark",
        "for the corrected within-group polynomial. Joint limits use a common maximum."),
      correction = "Within-group response polynomial",
      law = "inid", target = if (model$difference) "adjacent median difference" else
        if (model$slope) "median slope" else "conditional median",
      conditioning = paste0(conditions, ". Fixed tuning and independent cases. ",
        "Requires smooth local structure and a regular median. The approximate t benchmark uses at most the residual degrees of freedom."),
      settings = list(critical.components = list(degree = model$d, pilot.width = radius,
        rank = rank, simultaneous = joint, df = df,
        effective = effective, residual = residual,
        unresolved.draws = sum(unresolved), original.scale = original,
        concentrated = concentrated, empirical = marginal,
        joint.empirical = sort.int(maximum, partial = rank)[rank], leverage = leverage,
        sign.benchmark = NULL)),
      scope = "one median target across the displayed grid", draws = B,
      coverage.status = "approximate", grid.size = m))
}
