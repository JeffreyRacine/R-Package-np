# A within-group CDF is the corrected functional. Its influence is
# evaluated at the displayed threshold, sharing counts across both arms.
.np_group_cdf_plan <- function(x, y, g, at, contrast) {
  n <- length(g)
  if (contrast) {
    upper <- pmax(2L, g)
    g <- c(upper, upper - 1L)
    at <- rep(at, 2L)
  }
  groups <- split(seq_along(x), x)
  rows <- split(seq_along(g), g)
  k <- size <- numeric(length(g))
  blocks <- vector("list", length(rows))
  for (l in seq_along(rows)) {
    j <- rows[[l]]
    i <- groups[[g[j[1L]]]]
    if (!length(i)) next
    i <- i[order(y[i])]
    k[j] <- findInterval(at[j], y[i])
    size[j] <- length(i)
    # Aggregate counts between distinct cut points before accumulating.
    cuts <- sort(unique(c(0, k[j], length(i))))
    blocks[[l]] <- list(i = i, j = j,
      bin = rep.int(seq_len(length(cuts) - 1L), diff(cuts)),
      index = match(k[j], cuts), k = k[j])
  }
  list(n = n, size = size, k = k, blocks = Filter(Negate(is.null), blocks),
       rows = seq_len(n), groups = length(rows), contrast = contrast)
}

.np_group_cdf_scores <- function(task, plan) {
  scores <- matrix(0, length(plan$k), task$bsz)
  for (b in plan$blocks) {
    tot <- rowsum(task$value[b$i, , drop = FALSE], b$bin, reorder = FALSE)
    cs <- rbind(0, matrix(apply(tot, 2L, cumsum), ncol = task$bsz))
    m <- as.double(length(b$i))
    scores[b$j, ] <- (m * cs[b$index, , drop = FALSE] -
      tcrossprod(b$k, cs[nrow(cs), ])) / m^2
  }
  if (plan$contrast) {
    j <- plan$rows
    scores <- scores[j, , drop = FALSE] - scores[j + plan$n, , drop = FALSE]
  }
  t(scores)
}

.np_group_cdf_draws <- function(plan, n, B) {
  out <- matrix(0, B, plan$n)
  slots <- .npRmpi_bootstrap_worker_count() + 1L
  first <- 1L
  for (last in .np_plot_group_batches(n, B)) {
    ids <- seq.int(first, last)
    chunks <- .np_plot_group_chunks(first, last, slots)
    tasks <- lapply(chunks, function(i)
      list(start = i[1L] - first + 1L, bsz = length(i),
           value = .np_inid_counts_matrix(n = n, B = length(i))))
    attr(tasks, "rng_final_state") <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
    out[ids, ] <- .npRmpi_bootstrap_run_fanout(tasks, .np_group_cdf_scores,
      ncol.out = plan$n, what = "ordered CDF scores",
      progress.label = "Resampling conditional CDF scores",
      profile.where = "mpi.applyLB:group-cdf-pairs", plan = plan)
    .np_plot_progress_notify(stage = "Resampling conditional CDF scores",
      done = max(ids), total = B, unit = "rep")
    first <- last + 1
  }
  out
}

.np_group_cdf_boot <- function(xdat, ydat, exdat, eydat, gradients, slice.index,
                               plot.errors.boot.num, plot.errors.type,
                               plot.errors.alpha, bws, ...) {
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  if (nrow(exdat) != nrow(eydat))
    stop("Conditional CDF scores require paired evaluation rows.", call. = FALSE)
  x <- xdat[[1L]]
  g <- match(as.character(exdat[[1L]]), levels(x))
  if (anyNA(g))
    stop("An ordered CDF requires evaluation levels in the fitted support.", call. = FALSE)
  B <- as.integer(plot.errors.boot.num)
  alpha <- plot.errors.alpha
  plan <- .np_group_cdf_plan(x, ydat[[1L]], g, eydat[[1L]], gradients)
  draws <- .np_group_cdf_draws(plan, length(x), B)
  j <- plan$rows
  p <- plan$k / plan$size
  p[plan$size == 0] <- NA_real_
  center <- if (gradients) p[j] - p[j + plan$n] else p
  se <- apply(draws, 2L, stats::sd)
  se[is.na(center)] <- NA_real_
  rates <- c(pointwise = alpha, simultaneous = alpha, bonferroni = alpha / plan$n)
  # Conditional on predictor labels the groups are independent. DKW
  # protects all response thresholds, including sample-derived ordinates.
  errors <- c(pointwise = -expm1(log1p(-alpha) / (1L + gradients)),
              simultaneous = -expm1(log1p(-alpha) / plan$groups),
              bonferroni = alpha / (plan$n * (1L + gradients)))
  band <- if (plot.errors.type == "pmzsd") "pointwise" else plot.errors.type
  scopes <- if (band == "all") names(rates) else band
  limits <- widths <- list()
  for (s in scopes) {
    a <- errors[[s]]
    interval <- .np_udist_dkw_limits(plan$k, pmax(1, plan$size), a)
    interval[plan$size == 0L, 1L] <- 0
    interval[plan$size == 0L, 2L] <- 1
    if (gradients)
      interval <- interval[j, , drop = FALSE] - interval[j + plan$n, 2:1, drop = FALSE]
    prob <- 1 - rates[[s]]
    radius <- if (s == "simultaneous") {
      stats::quantile(apply(abs(draws), 1L, max), prob, type = 1L, names = FALSE)
    } else apply(abs(draws), 2L, stats::quantile, probs = prob, type = 1L, names = FALSE)
    lower <- pmax(-as.numeric(gradients), pmin(interval[, 1L], center - radius, na.rm = TRUE))
    upper <- pmin(1, pmax(interval[, 2L], center + radius, na.rm = TRUE))
    limits[[s]] <- cbind(lower, upper)
    widths[[s]] <- cbind(lower = center - lower, upper = upper - center)
  }
  boxes <- if (slice.index == 1L && !anyNA(center))
    .np_plot_boot_factor_boxplots(sweep(draws, 2L, center, "+"),
      bws$xdati, 1L, B, exdat[[1L]]) else list()
  note <- paste("Independent observations with a common response law within each group.",
    "Choose groups independently of the responses.",
    "DKW protects each entire group CDF conditional on membership.",
    "The target uses the displayed threshold, even when chosen from the sample.",
    "The score SD holds that threshold fixed and can vanish.",
    "Smoothing affects only the reference estimate.")
  if (anyNA(center))
    note <- paste(note, "Empty groups contribute [0,1] with no corrected estimate.")
  if (any(B * rates[scopes] < 1))
    note <- paste(note, "At least one score quantile is the sample maximum.")
  if (band == "pointwise") limits$pmzsd <- limits$pointwise
  info <- list(construction = "group-cdf-pairs", law = "inid", draws = B,
    correction = if (gradients) "Adjacent empirical CDF difference" else "Within-group empirical CDF",
    calibration.method = "DKW-protected pairs", se = se, bands = limits,
    endpoint.construction = paste("Absolute pairs score limits enlarged to include",
      "the uniform empirical CDF limits, projected for differences"),
    scope = "Displayed conditional CDF targets in one panel",
    settings = list(coverage.status = "Uniform CDF protection conditional on group membership",
      conditioning = note, critical.components = paste(plan$groups, "groups.",
        "Product allocation for simultaneous protection. Equal error split for Bonferroni.")))
  list(boot.err = cbind(widths[[1L]], center), bxp = boxes,
       boot.all.err = if (band == "all") widths,
       bootstrap.se = se, inference = info)
}
