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
  if (isTRUE(b[["xndim"]] == 2L)) {
    return(
      isTRUE(b[["xnord"]] == 1L && b[["yncon"]] == 1L && b[["yndim"]] == 1L &&
        b[["xnuno"]] == 0L && b[["xncon"]] == 1L &&
        b[["type"]] == "fixed" && b[["regtype"]] %in% c("lc", "ll") &&
        b[["cykertype"]] == "gaussian" && b[["cykerorder"]] == 2L &&
        b[["cykerbound"]] == "none" &&
        (b[["cxkertype"]] == "gaussian" && b[["cxkerorder"]] == 2L &&
          b[["cxkerbound"]] == "none")) &&
        !any(is.finite(c(b[["cxkerlb"]], b[["cxkerub"]], b[["cykerlb"]], b[["cykerub"]])))
    )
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
  owner <- if (bws[["xndim"]] == 2L) .np_plot_mixed_boot else .np_plot_move_boot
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
      res[[j]] <- owner(xdat, ydat,
        x[seq_len(count), , drop = FALSE], y[seq_len(count), , drop = FALSE],
        gradients, j, bws, B, type, alpha)
    res
  })
}

# At one ordered level and continuous location. Return center and ordinary case derivative.
.np_plot_mixed_row <- function(X, Y, x, y, h, b, cdf, slope = FALSE, tile = 48L) {
  n <- length(Y)
  m <- length(y)
  u <- X - x
  lp <- -.5 * (u / h)^2
  P <- exp(lp - max(lp))
  P <- P / sum(P)
  z <- u - sum(P * u)
  v <- sum(P * z * z)
  if (!isTRUE(v > 128 * .Machine$double.eps * sum(P * u^2))) .np_plot_move_weak("Weak within-group location model")
  mu <- sum(P * Y)
  beta <- sum(P * z * (Y - mu)) / v
  e <- Y - mu - beta * z
  psi <- P * z * e / v
  A <- Y - beta * u
  if (slope) {
    P1 <- P * z / h^2
    z1 <- -sum(P1 * u)
    v1 <- sum(P1 * z * z)
    b1 <- sum(P1 * z * e) / v
    e1 <- -sum(P1 * Y) - b1 * z - beta * z1
    psi1 <- (P1 * z * e + P * z1 * e + P * z * e1 - psi * v1) / v
    A1 <- beta - b1 * u
  }
  # A normalized constant has zero slope and zero case derivative.
  # Use the same constant for every donor tile at this threshold.
  upper <- if (cdf && slope) which(y > mu)
  C <- cb <- numeric(m)
  F <- matrix(0, m, n)
  if (slope) {
    C1 <- cb1 <- numeric(m)
    F1 <- F
  }
  visible <- !is.null(.np_plot_progress_runtime$context)
  for (start in seq.int(1, n, by = tile)) {
    if (visible) .np_plot_progress_notify(stage = "Computing conditional scores")
    i <- start:min(n, start + tile - 1L)
    # Q is the conditional donor matrix on this tile. J differentiates
    # the posterior mean at fixed slope. Also include the movement of
    # both donor locations through the estimated regression slope.
    D <- outer(A[i], A, "-")
    E <- outer(u[i], u, "-") / b^2
    U <- t(P * t(exp(-.5 * (D / b)^2)))
    den <- rowSums(U)
    # A distant donor can have vanishing predictor weight, while every
    # nearby donor is far from it in response space. Recenter each such
    # posterior separately before normalizing. Never drop a donor.
    small <- which(den < sqrt(.Machine$double.xmin))
    if (length(small)) {
      for (j in small) {
        logw <- -.5 * ((u / h)^2 + (D[j, ] / b)^2)
        offset <- max(logw)
        if (!is.finite(offset)) .np_plot_move_weak("Empty conditional response score")
        U[j, ] <- exp(logw - offset)
      }
      den[small] <- rowSums(U[small, , drop = FALSE])
    }
    Q <- U / den
    q <- drop(Q %*% A)
    V <- matrix(A, length(i), n, byrow = TRUE) - q
    J <- Q * V
    M <- (A[i] + q) / 2
    cbeta <- (-u[i] - drop(Q %*% u) + rowSums(J * D * E)) / 2
    t0 <- outer(y, M, "-") / b
    G <- dnorm(t0) / b
    K <- if (cdf) pnorm(t0) else G
    if (length(upper))
      K[upper, ] <- -pnorm(t0[upper, , drop = FALSE], lower.tail = FALSE)
    dK <- if (cdf) -G else G * t0 / b
    W <- t(P[i] * t(dK))
    C <- C + drop(K %*% P[i])
    F[, i] <- F[, i, drop = FALSE] + t(P[i] * t(K))
    F <- F + (W %*% J) / 2
    cb <- cb + drop(W %*% cbeta)
    if (slope) {
      # Differentiate every term of the case row for a physical slope.
      D1 <- outer(A1[i], A1, "-")
      l1 <- matrix(z / h^2, length(i), n, byrow = TRUE) - D * D1 / b^2
      Q1 <- Q * (l1 - rowSums(Q * l1))
      q1 <- drop(Q1 %*% A + Q %*% A1)
      M1 <- (A1[i] + q1) / 2
      J1 <- Q1 * V + Q * (matrix(A1, length(i), n, byrow = TRUE) - q1)
      c1 <- (1 - drop(Q1 %*% u) + rowSums(Q) + rowSums((J1 * D + J * D1) * E)) / 2
      K1 <- t(M1 * t(dK))
      ddK <- if (cdf) -G * t0 / b else G * (t0^2 - 1) / b^2
      W1 <- t(P1[i] * t(dK) + P[i] * M1 * t(ddK))
      C1 <- C1 + drop(K1 %*% P[i] + K %*% P1[i])
      F1[, i] <- F1[, i, drop = FALSE] + t(P[i] * t(K1) + P1[i] * t(K))
      F1 <- F1 + (W1 %*% J + W %*% J1) / 2
      cb1 <- cb1 + drop(W1 %*% cbeta + W %*% c1)
    }
  }
  if (slope) {
    # The slope of a local line through the threshold indicators remains
    # estimable when all the observed responses fall on the same side.
    guard <- if (cdf) {
      indicators <- outer(y, Y, ">=")
      L <- P * z / v
      original <- cbind(drop(indicators %*% L), sqrt(sum(L^2)))
      short <- original
      used <- FALSE
      # Include a shrinking projection as well as the original line.
      # Do not replace an identified line when the shorter one loses rank.
      a <- stats::sd(X) * n^(-2 / 9)
      if (is.finite(a) && a > 0 && a < h) {
        lp <- -.5 * (u / a)^2
        w <- exp(lp - max(lp))
        w <- w / sum(w)
        centered <- u - sum(w * u)
        d <- sum(w * centered^2)
        if (isTRUE(d > 128 * .Machine$double.eps * sum(w * u^2))) {
          slope.row <- w * centered / d
          short <- cbind(drop(indicators %*% slope.row), sqrt(sum(slope.row^2)))
          used <- TRUE
        }
      }
      cbind(original, short, used)
    }
    list(center = C1, guard = guard, weight = sum(P^2), rows = F1 - C1 %o% P - C %o% P1 + cb1 %o% psi + cb %o% psi1)
  } else {
    list(center = C, weight = sum(P^2), rows = F - C %o% P + cb %o% psi)
  }
}
.np_plot_mixed_sites <- function(s, tile = 48L) {
  m <- length(s$y0)
  weight <- C <- numeric(m)
  if (s$cdf && s$slope) guard <- matrix(0, m, 5L) else guard <- NULL
  F <- matrix(0, m, s$n)
  for (sign in if (is.null(s$lo)) 1L else c(1L, -1L)) {
    g <- if (sign == 1) s$hi else s$lo
    for (js in split(seq_len(m), interaction(g, match(s$x0, unique(s$x0)), drop = TRUE))) {
      j <- js[1]
      ii <- s$groups[[g[j]]]
      r <- .np_plot_mixed_row(s$x[ii], s$y[ii], s$x0[j], s$y0[js], s$h, s$hy, s$cdf, s$slope, tile)
      if (!is.null(guard)) guard[js, ] <- r$guard
      weight[js] <- pmax(weight[js], r$weight)
      C[js] <- C[js] + sign * r$center
      F[js, ii] <- F[js, ii, drop = FALSE] + sign * r$rows
    }
  }
  list(center = C, weight = weight, rows = F, guard = guard)
}

# Invert the variance function in the hypothesized density or probability.
.np_plot_mixed_invert <- function(C, se, k, w, cdf, contrast, slope, b) {
  if (!cdf || slope)
    return(.np_plot_move_invert(C, se, k, w, slope || contrast, b))
  r <- if (contrast) 2 else 1
  mu <- pmin(1, pmax(0, (C + r - 1) / r))
  v <- mu * (1 - mu)
  a <- k * k * pmax(w, ifelse(v > 0, (se / r)^2 / v, 0))
  mid <- mu + a / 2
  d <- sqrt(a * (v + a / 4))
  cbind(r * (mu^2 / (mid + d)) + 1 - r, 1 - r * ((1 - mu)^2 / (1 - mu + a / 2 + d)))
}

.np_plot_mixed_boot <- function(xdat, ydat, exdat, eydat, gradients, gradient.index, bws,
                               plot.errors.boot.num, plot.errors.type, plot.errors.alpha, ...) {
  cdf <- inherits(bws, "condbandwidth")
  target <- .np_plot_progress_target_begin()
  on.exit(.np_plot_progress_target_end(target), add = TRUE)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  ix <- which(bws[["ixcon"]])
  ig <- which(bws[["ixord"]])
  group <- xdat[[ig]]
  g <- match(as.character(exdat[[ig]]), levels(group))
  B <- as.integer(plot.errors.boot.num)
  alpha <- plot.errors.alpha
  n <- nrow(xdat)
  m <- nrow(exdat)
  contrasts <- gradients && gradient.index == ig
  slopes <- gradients && !contrasts
  signed <- slopes || (contrasts && !cdf)
  if (contrasts) g <- pmax(2L, g)
  b <- .npcdhat_physical_bandwidth(bws, "y")[1L]
  h <- if (length(ix)) .npcdhat_physical_bandwidth(bws, "x")[ix] else 1
  ixg <- split(seq_len(n), group, drop = FALSE)
  if (!is.ordered(group) || anyNA(g) || anyNA(group) || any(lengths(ixg) < 3L) ||
    nrow(eydat) != m || !all(is.finite(c(b, h))) || b <= 0 || h <= 0 || max(g) > length(ixg)) {
    .np_plot_move_weak("Incomplete local donors")
  }
  s <- list(
    groups = ixg, x = if (length(ix)) xdat[[ix]], y = ydat[[1L]], h = h, hy = b, n = n,
    cdf = cdf, slope = slopes
  )
  size <- max(1L, min(128L, floor(2^19 / max(n, B))))
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check("inid", NULL, m > size, seed = seed)
  rank <- min(B, ceiling((1 - alpha) * (B + 1)))
  # Stack both corrected scores on the very same case counts. The CDF
  # slope uses a bounded threshold calculation as its second process.
  threshold <- cdf && slopes
  primary <- seq_len(m)
  if (threshold) guard <- matrix(0, m, 5L)
  bands <- if (threshold) b else c(b, b / 2)
  center <- se <- df <- weight <- point <- numeric(m * length(bands))
  maximum <- numeric(B)
  unresolved <- logical(B)
  alternate <- NULL
  concentrated <- FALSE
  for (first in seq.int(1L, m, by = size)) {
    ii <- first:min(m, first + size - 1L)
    s$x0 <- if (length(ix)) exdat[[ix]][ii]
    s$y0 <- eydat[[1L]][ii]
    s$hi <- g[ii]
    s$lo <- if (contrasts) s$hi - 1L
    s$hy <- b
    z <- .np_plot_mixed_sites(s)
    done <- max(ii)
    if (threshold) {
      guard[ii, ] <- z$guard
    } else {
      s$hy <- b / 2
      pilot <- .np_plot_mixed_sites(s)
      z$center <- c(z$center, pilot$center)
      z$weight <- c(z$weight, pilot$weight)
      z$rows <- rbind(z$rows, pilot$rows)
      ii <- c(ii, m + ii)
    }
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
      concentrated <- concentrated || .np_plot_pair_concentrated(df[ii], ncol(A), alpha)
      draw <- .np_plot_pair_pivot(A, B, rank, seed, adaptive = TRUE)
      alternate <- .np_plot_pair_alternate(alternate, draw, ii, rank, m > size || concentrated)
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
  original <- concentrated || sum(unresolved) > B - rank
  if (original) {
    point <- alternate$point
    maximum <- alternate$maximum
  }
  point <- pmax(point, stats::qt(alpha / 2, df, lower.tail = FALSE))
  joint <- max(point, sort.int(maximum, partial = rank)[rank])
  if (!is.finite(joint)) .np_plot_move_weak("Unresolved signed score cutoff")
  multiple <- pmax(joint, stats::qt(alpha / (2 * m), df, lower.tail = FALSE))
  if (cdf && !slopes) {
    if (any(center < -as.numeric(contrasts) - 1e-12 | center > 1 + 1e-12)) {
      .np_plot_move_weak("Invalid probability transport")
    }
    center <- pmax(-as.numeric(contrasts), pmin(center, 1))
  }
  cuts <- list(pointwise = point, simultaneous = joint, bonferroni = multiple)
  limits <- lapply(names(cuts), function(scope) {
    u <- .np_plot_mixed_invert(center, se, cuts[[scope]], weight, cdf,
                              contrasts, slopes, rep(bands, each = m))
    if (threshold) {
      # Hoeffding bound for the fixed-design projection. Curvature and
      # outcome-dependent smoothing can still affect derivative coverage.
      sites <- if (scope == "pointwise") 1L else m
      cutoff <- sqrt((log(2 * sites) - log(alpha)) / 2)
      radius <- guard[, 2L] * cutoff
      reduced <- guard[, 4L] * cutoff
      other <- cbind(
        pmin(guard[, 1L] - radius, guard[, 3L] - reduced),
        pmax(guard[, 1L] + radius, guard[, 3L] + reduced)
      )
    } else {
      other <- u[m + primary, , drop = FALSE]
    }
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
    calibration.method = if (original) "original-scale pairs score" else
        if (signed) "re-studentized pairs score" else "pairs score inversion",
    endpoint.construction = if (original) {
      if (threshold) "Original-scale pairs and Hoeffding bounds for local threshold slopes" else
        "Original-scale pairs at two response scales with a concentration-based t benchmark"
    } else if (threshold) {
      "Re-studentized pairs and Hoeffding bounds for local threshold slopes"
    } else if (signed) {
      "Re-studentized pairs at two response scales with a concentration-based t benchmark"
    } else {
      "Pairs score inversion at two response scales with a local variance benchmark"
    },
    conditioning = paste(
      "Independent cases, fixed smoothing and grid. Requires regular local support",
      "and smooth conditional responses. Tail and bandwidth selection effects can remain.",
      if (threshold) paste(
        "Threshold bounds assume local linearity. Original projection at every site,",
        "additional shorter projection at", sum(guard[, 5L]), "of", m, "sites."
      ) else
        "Limits include the corrected half-bandwidth pilot. SD is for the original scale.",
      if (original) paste(
        if (concentrated) "Concentrated case scores." else "Unresolved maximum rank.",
        sum(unresolved), "unresolved draws in the initial calibration.",
        "Every draw and site uses the original corrected score SD.") else
        if (any(unresolved)) paste(sum(unresolved), "draws with uncertain roots bounded by infinity.")
    ),
    law = "inid", draws = B, se = se, scope = "one displayed target in one panel", coverage.status = "approximate",
    resolution.limited = (B + 1) * alpha < 1,
    settings = list(critical.components = list(rank = rank, simultaneous = joint, df = df, response.scales = bands,
        unresolved.draws = sum(unresolved), original.scale = original,
        concentrated = concentrated, zero = which(se == 0)))
  )
  list(
    boot.err = cbind(err, center = center), boot.all.err = if (band == "all") widths,
    bootstrap.se = se, bxp = list(), inference = info
  )
}

# Try the whole request in one scoped stream. No partially drawn plot,
# changed rank family or advanced seed can reach the original procedure.
