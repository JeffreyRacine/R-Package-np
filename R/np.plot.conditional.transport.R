# Within one ordered group, differentiate both the donor probabilities
# and the posterior locations with respect to empirical case weights.
.np_plot_move_row <- function(Y, y, b, tile = 48L) {
  n <- length(Y)
  m <- length(y)
  P <- rep(1 / n, n)
  C <- numeric(m)
  F <- matrix(0, m, n)
  visible <- !is.null(.np_plot_progress_runtime$context)
  for (start in seq.int(1, n, by = tile)) {
    if (visible) .np_plot_progress_notify(stage = "Computing conditional scores")
    i <- start:min(n, start + tile - 1L)
    D <- outer(Y[i], Y, "-")
    U <- t(P * t(exp(-.5 * (D / b)^2)))
    den <- rowSums(U)
    # Each observation is also its own donor with weight 1/n.
    Q <- U / den
    q <- drop(Q %*% Y)
    J <- Q * (matrix(Y, length(i), n, byrow = TRUE) - q)
    M <- (Y[i] + q) / 2
    # Preserve the original undefined-score boundary for extreme scales.
    if (b^2 == 0 || any(!is.finite(J * D))) .np_plot_move_weak("Undefined local score")
    t0 <- outer(y, M, "-") / b
    K <- dnorm(t0) / b
    dK <- K * t0 / b
    W <- t(P[i] * t(dK))
    C <- C + drop(K %*% P[i])
    F[, i] <- F[, i, drop = FALSE] + t(P[i] * t(K))
    F <- F + (W %*% J) / 2
  }
  list(center = C, weight = sum(P^2), rows = F - C %o% P)
}
.np_plot_move_sites <- function(s, tile = 48L) {
  m <- length(s$y0)
  weight <- C <- numeric(m)
  F <- matrix(0, m, s$n)
  for (sign in if (is.null(s$lo)) 1L else c(1L, -1L)) {
    g <- if (sign == 1) s$hi else s$lo
    for (js in split(seq_len(m), g)) {
      j <- js[1]
      ii <- s$groups[[g[j]]]
      r <- .np_plot_move_row(s$y[ii], s$y0[js], s$hy, tile)
      weight[js] <- pmax(weight[js], r$weight)
      C[js] <- C[js] + sign * r$center
      F[js, ii] <- F[js, ii, drop = FALSE] + sign * r$rows
    }
  }
  list(center = C, weight = weight, rows = F)
}

# Invert the variance function for densities only. Differences are signed.
.np_plot_move_invert <- function(C, se, k, w, contrast, b) {
  if (contrast) return(cbind(C - k * se, C + k * se))
  # Squared norm of the sharpened Gaussian equivalent kernel.
  roughness <- 1 / (2 * sqrt(pi)) + 1 / (3 * sqrt(6 * pi)) + 3 / (128 * sqrt(2 * pi))
  a <- k * k * pmax(w * roughness / b, ifelse(C > 0, se^2 / C, 0))
  upper <- C + a / 2 + sqrt(a * (C + a / 4))
  return(cbind(C^2 / upper, upper))
}

# Independent cases, automatic intervals only. Explicit response pilots,
# percentile, block and scale contracts are resolved by their old owners.
.np_plot_move_request <- function(b, dots, request) {
  if (is.null(request) || !is.null(request[["interval"]]) ||
    !is.null(dots[["bias.control"]]) || !is.null(dots[["plot.errors.boot.calibration"]]) ||
    !is.null(dots[["plot.errors.boot.blocklen"]]) || !is.null(dots[["gaussian.draws"]]) ||
    isTRUE(dots[["quantreg"]]) || isTRUE(dots[["proper"]]) ||
    isTRUE(dots[["plot.bxp"]]) || isTRUE(dots[[".np.response.pilot"]]) ||
    !identical(dots[["plot.errors.method"]], "bootstrap") ||
    !identical(dots[["plot.errors.center"]], "bias-corrected") ||
    !(is.null(dots[["plot.errors.boot.method"]]) ||
      identical(dots[["plot.errors.boot.method"]], "inid")) ||
    !(is.null(dots[["plot.errors.boot.nonfixed"]]) ||
      identical(dots[["plot.errors.boot.nonfixed"]], "exact"))) {
    return(FALSE)
  }
  isTRUE(inherits(b, "conbandwidth") && b[["xndim"]] == 1L &&
    b[["xnord"]] == 1L && b[["yncon"]] == 1L && b[["yndim"]] == 1L &&
    b[["xnuno"]] == 0L && b[["type"]] == "fixed" && b[["regtype"]] == "lc" &&
    b[["cykertype"]] == "gaussian" && b[["cykerorder"]] == 2L &&
    b[["cykerbound"]] == "none") &&
    !any(is.finite(c(b[["cxkerlb"]], b[["cxkerub"]], b[["cykerlb"]], b[["cykerub"]])))
}

.np_plot_move_weak <- function(reason) {
  e <- simpleError(reason)
  class(e) <- c("np_move_unavailable", class(e))
  stop(e)
}

.np_plot_move_boot <- function(xdat, ydat, exdat, eydat, gradients, gradient.index, bws,
                               plot.errors.boot.num, plot.errors.type, plot.errors.alpha, ...) {
  target <- .np_plot_progress_target_begin()
  on.exit(.np_plot_progress_target_end(target), add = TRUE)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  ig <- which(bws[["ixord"]])
  group <- xdat[[ig]]
  g <- match(as.character(exdat[[ig]]), levels(group))
  B <- as.integer(plot.errors.boot.num)
  alpha <- plot.errors.alpha
  n <- nrow(xdat)
  m <- nrow(exdat)
  contrasts <- gradients && gradient.index == ig
  if (gradients && !contrasts) .np_plot_move_weak("Expected an ordered contrast")
  signed <- contrasts
  if (contrasts) g <- pmax(2L, g)
  b <- .npcdhat_physical_bandwidth(bws, "y")[1L]
  ixg <- split(seq_len(n), group, drop = FALSE)
  if (!is.ordered(group) || anyNA(g) || anyNA(group) || any(lengths(ixg) < 3L) ||
    nrow(eydat) != m || !is.finite(b) || b <= 0 || max(g) > length(ixg)) {
    .np_plot_move_weak("Incomplete local donors")
  }
  s <- list(groups = ixg, y = ydat[[1L]], hy = b, n = n)
  size <- max(1L, min(128L, floor(2^19 / max(n, B))))
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check("inid", NULL, m > size, seed = seed)
  rank <- min(B, ceiling((1 - alpha) * (B + 1)))
  # Use the same cases at both scales, for all levels and contrasts.
  primary <- seq_len(m)
  bands <- c(b, b / 2)
  center <- se <- df <- weight <- point <- numeric(m * length(bands))
  maximum <- numeric(B)
  unresolved <- logical(B)
  for (first in seq.int(1L, m, by = size)) {
    ii <- first:min(m, first + size - 1L)
    s$y0 <- eydat[[1L]][ii]
    s$hi <- g[ii]
    s$lo <- if (contrasts) s$hi - 1L
    s$hy <- b
    z <- .np_plot_move_sites(s)
    done <- max(ii)
    s$hy <- b / 2
    pilot <- .np_plot_move_sites(s)
    z$center <- c(z$center, pilot$center)
    z$weight <- c(z$weight, pilot$weight)
    z$rows <- rbind(z$rows, pilot$rows)
    ii <- c(ii, m + ii)
    center[ii] <- z$center
    weight[ii] <- z$weight
    F <- z$rows - rowMeans(z$rows)
    if (any(!is.finite(F)) || any(!is.finite(z$center))) .np_plot_move_weak("Undefined local score")
    s0 <- apply(abs(F), 1L, max)
    zero <- s0 == 0
    if (any(zero) && signed) .np_plot_move_weak("Unidentified signed derivative")
    s0[zero] <- 1
    scaled <- F / s0
    sd <- s0 * sqrt(rowSums(scaled^2))
    se[ii] <- sd
    sd[zero] <- 1
    A <- F / sd
    df[ii] <- if (signed) 1 / rowSums(A^4) else 1 / z$weight
    if (signed) {
      draw <- .np_plot_pair_pivot(A, B, rank, seed)
      unresolved <- unresolved | draw$unresolved
      point[ii] <- draw$marginal
      maximum <- pmax(maximum, draw$maximum)
    } else {
      draw <- .np_bias_stream(seed, .np_bias_process_draws(A, B, "inid", NULL))
      root <- abs(draw$value)
      point[ii] <- apply(root, 1L, function(v) sort.int(v, partial = rank)[rank])
      maximum <- pmax(maximum, apply(root, 2L, max))
    }
    if (first == 1L) {
      end <- draw$end
    } else if (!identical(end, draw$end)) {
      stop("Conditional score streams disagree across grid tiles.", call. = FALSE)
    }
    .np_plot_progress_notify(stage = "Calibrating conditional scores", done = done, total = m, unit = "grid")
  }
  point <- pmax(point, stats::qt(alpha / 2, df, lower.tail = FALSE))
  joint <- max(point, sort.int(maximum, partial = rank)[rank])
  if (!is.finite(joint)) .np_plot_move_weak("Unresolved signed score cutoff")
  multiple <- pmax(joint, stats::qt(alpha / (2 * m), df, lower.tail = FALSE))
  cuts <- list(pointwise = point, simultaneous = joint, bonferroni = multiple)
  limits <- lapply(names(cuts), function(scope) {
    u <- .np_plot_move_invert(center, se, cuts[[scope]], weight, contrasts, rep(bands, each = m))
    other <- u[m + primary, , drop = FALSE]
    cbind(pmin(u[primary, 1L], other[, 1L]), pmax(u[primary, 2L], other[, 2L]))
  })
  names(limits) <- names(cuts)
  center <- center[primary]
  se <- se[primary]
  if (any(!is.finite(unlist(limits)))) .np_plot_move_weak("Nonfinite conditional endpoints")
  assign(".Random.seed", end, .GlobalEnv)
  band <- if (plot.errors.type == "pmzsd") "pointwise" else plot.errors.type
  widths <- lapply(limits, function(u) cbind(lower = center - u[, 1L], upper = u[, 2L] - center))
  err <- widths[[if (band == "all") "simultaneous" else band]]
  info <- list(
    construction = "conditional-transport-score", correction = "positive score transport",
    calibration.method = if (signed) "re-studentized pairs score" else "pairs score inversion",
    endpoint.construction = if (signed) {
      "Re-studentized pairs at two response scales with a concentration-based t benchmark"
    } else {
      "Pairs score inversion at two response scales with a local variance benchmark"
    },
    conditioning = paste(
      "Independent cases, fixed smoothing and grid. Requires regular local support",
      "and smooth conditional responses. Tail and bandwidth selection effects can remain.",
      "Limits include the corrected half-bandwidth pilot. SD is for the original scale.",
      if (any(unresolved)) paste(sum(unresolved), "draws with uncertain roots bounded by infinity.")
    ),
    law = "inid", draws = B, se = se, scope = "one displayed target in one panel", coverage.status = "approximate",
    resolution.limited = (B + 1) * alpha < 1,
    settings = list(critical.components = list(rank = rank, simultaneous = joint, df = df, response.scales = bands,
        unresolved.draws = sum(unresolved), zero = which(se == 0)))
  )
  list(
    boot.err = cbind(err, center = center), boot.all.err = if (band == "all") widths,
    bootstrap.se = se, bxp = list(), inference = info
  )
}

# Try the whole request in one scoped stream. No partially drawn plot,
# changed rank family or advanced seed can reach the original procedure.
.np_plot_move_attempt <- function(code) {
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  context <- .np_plot_progress_runtime$context
  if (!is.null(context)) {
    fields <- c("target", "completed", "fraction", "rep", "stage")
    previous <- mget(fields, envir = context, inherits = FALSE)
  }
  result <- tryCatch(.np_bias_stream(seed, code),
                     np_move_unavailable = function(e) NULL)
  if (is.null(result)) {
    # A discarded attempt cannot advance the ordinary target schedule.
    if (!is.null(context))
      for (field in fields) context[[field]] <- previous[[field]]
    return(NULL)
  }
  assign(".Random.seed", result$end, .GlobalEnv)
  result$value
}

.np_plot_move_slices <- function(bws, xdat, ydat, exdat, eydat, xtrim, ytrim,
                                 neval, gradients, available, B, type, alpha) {
  nx <- ncol(xdat)
  maximum <- nrow(exdat)
  components <- if (gradients) which(available) else 1L
  lapply(seq_len(nx + 1L), function(i) {
    data <- if (i <= nx) xdat[[i]] else ydat[[1L]]
    if (is.factor(data)) {
      grid <- .np_factor_with_levels(levels(data), levels = levels(data))
    } else {
      edge <- trim.quantiles(data, if (i <= nx) xtrim[i] else ytrim[1L])
      grid <- seq(edge[1L], edge[2L], length.out = neval)
    }
    count <- length(grid)
    if (count < maximum) grid[(count + 1L):maximum] <- NA
    x <- if (i <= nx) subcol(exdat, grid, i) else exdat
    y <- if (i <= nx) eydat else subcol(eydat, grid, 1L)
    res <- vector("list", max(components))
    for (j in components)
      res[[j]] <- .np_plot_move_boot(xdat, ydat,
        x[seq_len(count), , drop = FALSE], y[seq_len(count), , drop = FALSE],
        gradients, j, bws, B, type, alpha)
    res
  })
}
