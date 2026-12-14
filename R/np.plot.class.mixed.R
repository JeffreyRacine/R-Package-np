# Score for a specified binary outcome, one ordered and one continuous
# predictor. The correction removes the discrete smoothing and the local
# first derivative term. T and the T part of that correction cancel.
.np_class_mixed_plan <- function(object) {
  bw <- object[["bws"]]
  ix <- which(bw[["ixcon"]])
  ig <- which(bw[["ixord"]])
  if (!identical(bw[["regtype"]], "lc") || !identical(bw[["type"]], "fixed") ||
      length(ix) != 1L || length(ig) != 1L || !isTRUE(bw[["xndim"]] == 2L) ||
      !isTRUE(bw[["iyuno"]]) || isTRUE(object[["proper.requested"]]) ||
      !identical(bw[["uykertype"]], "aitchisonaitken") ||
      !identical(bw[["cxkertype"]], "gaussian") || !isTRUE(bw[["cxkerorder"]] == 2) ||
      !identical(bw[["cxkerbound"]], "none")) return(NULL)
  .np_conditional_require_replay_policy(object, "plot.conmode")
  tr <- .np_plot_conmode_training_data(object)
  h <- .npcdhat_physical_bandwidth(bw, "x")[ix]
  x <- tr$xtrain[[ix]]
  group <- tr$xtrain[[ig]]
  y <- tr$ytrain[[1L]]
  if (!is.ordered(group) || !is.factor(y) || nlevels(y) != 2L ||
      anyNA(group) || anyNA(y) || !all(is.finite(x)) ||
      any(tabulate(group, nlevels(group)) == 0L) ||
      !isTRUE(is.finite(h) && h > 0)) return(NULL)
  list(x = x, group = as.integer(group), labels = levels(group), y = y,
       ix = ix, ig = ig, h = h)
}

.np_class_mixed_score <- function(grid, plan, level, B, alpha, band) {
  n <- length(plan$x)
  m <- nrow(grid)
  y <- as.numeric(as.character(plan$y) == as.character(level))
  group <- match(as.character(grid[[plan$ig]]), plan$labels)
  if (anyNA(group)) stop("Unknown ordered level in class probability grid.", call. = FALSE)
  size <- max(1L, min(256L, floor(2^20 / max(n, B))))
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check("inid", NULL, m > size, seed = seed)
  center <- se <- norm <- largest <- critical <- marginal <- numeric(m)
  constant <- projected <- logical(m)
  maximum <- numeric(B)
  radius <- rep(plan$h, m)
  neighbours <- ceiling(sqrt(tabulate(plan$group, length(plan$labels))))
  joint.alpha <- if (m == 1L) alpha else alpha / 2
  order <- min(B, ceiling((B + 1) * (1 - alpha)))
  second <- min(B, ceiling((B + 1) * (1 - joint.alpha)))
  ranks <- unique(c(order, second))
  for (first in seq.int(1L, m, by = size)) {
    j <- first:min(first + size - 1L, m)
    u <- outer(plan$x, grid[[plan$ix]][j], "-")
    apart <- outer(plan$group, group[j], "!=")
    # Guard the correction against extrapolation from just one or two
    # observations. This design-only pilot leaves the fitted marker alone.
    thin <- which(colSums(!apart & abs(u) <= plan$h) < neighbours[group[j]])
    if (length(thin)) {
      for (at in thin) {
        k <- neighbours[group[j[at]]]
        radius[j[at]] <- sort.int(abs(u[!apart[, at], at]), partial = k)[k]
      }
    }
    u <- sweep(u, 2L, radius[j], "/")
    exponent <- -u^2 / 2
    exponent[apart] <- -Inf
    weight <- exp(sweep(exponent, 2L, apply(exponent, 2L, max), "-"))
    weight <- sweep(weight, 2L, colSums(weight), "/")
    mu <- colSums(weight * u)
    z <- sweep(u, 2L, mu, "-")
    v <- colSums(weight * z^2)
    # Without identifiable local variation use the degree-zero score.
    flat <- v <= 128 * .Machine$double.eps * pmax(1, mu^2)
    constant[j] <- flat
    v[flat] <- Inf
    L <- weight * (1 - sweep(z, 2L, mu / v, "*"))
    slope <- colSums(weight * z * y) / v
    fitted <- colSums(L * y)
    # A pure cell has zero empirical influence, even in finite precision.
    positive <- colSums(weight * y) > 0
    negative <- colSums(weight * (1 - y)) > 0
    pure <- !positive | !negative
    fitted[pure] <- as.numeric(positive[pure])
    center[j] <- pmax(0, pmin(1, fitted))
    projected[j] <- fitted != center[j]
    norm[j] <- colSums(L * L)
    largest[j] <- apply(abs(L), 2L, max)
    # Perturb both the local design and right hand side with common counts.
    F <- L * sweep(y - sweep(u, 2L, slope, "*"), 2L, fitted, "-")
    F[, pure] <- 0
    F <- sweep(F, 2L, colMeans(F), "-")
    se[j] <- sqrt(colSums(F^2))
    scale <- se[j]
    scale[scale == 0] <- 1
    draw <- .np_bias_stream(seed,
      .np_bias_process_draws(t(F) / scale, B, "inid", NULL))
    if (first == 1L) end <- draw$end
    else if (!identical(end, draw$end))
      stop("Class score streams disagree across grid tiles.", call. = FALSE)
    absolute <- abs(draw$value)
    cuts <- vapply(seq_along(j), function(i)
      sort.int(absolute[i, ], partial = ranks)[c(order, second)], numeric(2L))
    marginal[j] <- cuts[1L, ]
    critical[j] <- cuts[2L, ]
    maximum <- pmax(maximum, apply(absolute, 2L, max))
    .np_plot_progress_notify(stage = "Calibrating class scores", done = max(j),
                             total = m, unit = "grid")
  }
  assign(".Random.seed", end, .GlobalEnv)
  point <- pmax(marginal, stats::qnorm(alpha / 2, lower.tail = FALSE))
  joint <- max(critical, stats::qnorm(joint.alpha / 2, lower.tail = FALSE),
               sort.int(maximum, partial = second)[second])
  pure.cut <- max(joint, stats::qnorm(joint.alpha / (2 * m), lower.tail = FALSE))
  bonf <- max(joint, stats::qnorm(alpha / (2 * m), lower.tail = FALSE))
  # Invert the local Bernoulli variance under each candidate probability.
  # Signed rows enter quadratically. No effective binomial count is assumed.
  invert <- function(k) {
    t <- k^2 * norm
    a <- (center + t / 2) / (1 + t)
    r <- sqrt(t * (center * (1 - center) + t / 4)) / (1 + t)
    cbind(pmax(0, a - r), pmin(1, a + r))
  }
  keys <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  # A single case can carry one null SD in the outer probability regions.
  # Protect those regions by inversion of a bounded, independent sum.
  # Compute both tails and both error budgets in a single bracket search.
  cutoff <- largest^2 / (largest^2 + norm)
  upper <- rep(c(center, 1 - center), 2L)
  bound <- upper
  lower <- numeric(length(upper))
  need <- rep(-log(c(alpha / 2, joint.alpha / (2 * m))), each = 2L * m)
  for (iter in seq_len(46L)) {
    p <- (lower + upper) * .5
    v <- norm * p * (1 - p)
    z <- largest * (bound - p)
    rate <- (v + z) * log1p(z / v) - z
    reject <- is.finite(rate) & rate >= largest^2 * need
    lower[reject] <- p[reject]
    upper[!reject] <- p[!reject]
  }
  protect <- function(interval, i) {
    a <- lower[i]
    b <- 1 - lower[i + m]
    cbind(pmin(interval[, 1L], ifelse(a <= cutoff, a, pmax(a, 1 - cutoff))),
          pmax(interval[, 2L], ifelse(b >= 1 - cutoff, b, pmin(b, cutoff))))
  }
  include <- function(a, b) cbind(pmin(a[, 1L], b[, 1L]), pmax(a[, 2L], b[, 2L]))
  individual <- protect(invert(point), seq_len(m))
  family <- include(individual, protect(invert(ifelse(se > 0, joint, pure.cut)),
                                        2L * m + seq_len(m)))
  # The joint bounded component spends at most the Bonferroni site error.
  limits <- list(pointwise = individual, simultaneous = family,
                 bonferroni = include(family, invert(bonf)))
  note <- paste("Independent observations with fixed tuning and displayed predictors.",
    "Local linear probability and locally constant Bernoulli variance are approximations.",
    "The SD describes the unprojected case score and may be zero for a pure group.")
  if (any(radius > plan$h))
    note <- paste(note, "Correction pilot includes at least the square root of group size within one bandwidth.")
  if (any(constant)) note <- paste(note, "Local constant used at unidentified slopes.")
  if (any(projected)) note <- paste(note, "The fitted probability was projected onto [0,1].")
  if ((B + 1) * joint.alpha < 1)
    note <- paste(note, "Empirical score calibration uses the largest draw.")
  info <- list(construction = "class-mixed-score",
    correction = "Within-group probability with local linear correction",
    calibration.method = "pairs score inversion",
    endpoint.construction = paste("Bernoulli score inversion with linearized cases,",
      "normal reference, empirical maximum and Bennett protection of rare probabilities"),
    law = "inid", draws = B, scope = "One class on the displayed grid within each panel",
    settings = list(coverage.status = "Approximate conditional probability",
      conditioning = note, critical.components = list(rank = order, joint.rank = second,
      pilot.width = radius, tail.cutoff = cutoff, joint.score.alpha = joint.alpha, projected = which(projected),
      constant = which(constant), zero = which(se == 0), simultaneous = joint, bonferroni = bonf)))
  list(center = center, se = se, limits = limits[keys], info = info)
}

.np_class_mixed_pairs <- function(frames, plan, B, alpha, band, view) {
  for (i in seq_along(frames)) {
    dat <- frames[[i]]
    grid <- attr(dat, "plot.grid", exact = TRUE)
    if (i == 1L || view != "sample" || !identical(grid, previous)) {
      previous <- grid
      result <- .np_class_mixed_score(grid, plan, dat$level[1L], B, alpha, band)
    }
    dat$center <- result$center
    dat$stderr <- result$se
    for (scope in names(result$limits)) {
      M <- result$limits[[scope]]
      if (band == "all") {
        dat[[paste0(scope, ".lower")]] <- M[, 1L]
        dat[[paste0(scope, ".upper")]] <- M[, 2L]
      }
      if (band != "all" || scope == "simultaneous") {
        dat$lower <- M[, 1L]
        dat$upper <- M[, 2L]
      }
    }
    attr(dat, "probability.inference") <- result$info
    frames[[i]] <- dat
  }
  frames
}
