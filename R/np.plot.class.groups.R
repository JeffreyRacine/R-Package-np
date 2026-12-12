# One ordered predictor, one prespecified class. The estimated correction
# is the fitted probability minus the within-group proportion. Perturbing
# the whole corrected functional leaves just the group proportion score.
.np_class_group_scores <- function(task, plan) {
  z <- rowsum(plan$residual * task$value, plan$group)
  t(z / plan$denominator)
}

.np_class_group_draws <- function(plan, B) {
  n <- length(plan$group)
  # Each case count vector is used for all groups, including empty draws.
  slots <- .npRmpi_bootstrap_worker_count() + 1L
  first <- 1L
  out <- matrix(0, B, length(plan$size))
  for (last in .np_plot_group_batches(n, B)) {
    ids <- seq.int(first, last)
    parts <- .np_plot_group_chunks(first, last, slots)
    tasks <- lapply(parts, function(i)
      list(start = i[1L] - first + 1L, bsz = length(i),
           value = .np_plot_conmode_boot_counts(n, length(i), "inid", NULL)))
    attr(tasks, "rng_final_state") <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
    out[ids, ] <- .npRmpi_bootstrap_run_fanout(tasks, .np_class_group_scores,
      ncol.out = length(plan$size), what = "ordered class scores",
      progress.label = "Resampling group scores",
      profile.where = "mpi.applyLB:class-group-pairs", plan = plan)
    .np_plot_progress_notify(stage = "Resampling group scores",
      done = max(ids), total = B, unit = "rep")
    first <- last + 1
  }
  out
}

.np_class_group_pairs <- function(frames, tr, B, alpha, band) {
  dat <- frames[[1L]]
  group <- tr$xtrain[[1L]]
  g <- as.integer(group)
  y <- as.numeric(as.character(tr$ytrain[[1L]]) == as.character(dat$level[1L]))
  size <- tabulate(g, nlevels(group))
  success <- tabulate(g[y == 1], length(size))
  observed <- which(size > 0L)
  p <- rep.int(NA_real_, length(size))
  p[observed] <- success[observed] / size[observed]
  at <- match(as.character(dat$x), levels(group))
  if (any(is.na(at) & !is.na(dat$x)) || !any(!is.na(at)))
    stop("A group probability requires an identified predictor level.", call. = FALSE)
  M <- length(unique(at[!is.na(at)]))
  # Use integer-valued residual numerators so tied scores agree. The
  # products are formed as doubles. There is no division by a draw size.
  scores <- .np_class_group_draws(list(group = g, size = size[observed],
    residual = y * size[g] - success[g], denominator = size[observed]^2), B)
  dat$stderr <- apply(scores, 2L, stats::sd)[match(at, observed)]
  dat$center <- p[at]
  # The conditional binomial limits protect the result even when the
  # empirical score is identically zero or a tail is coarsely resolved.
  rates <- c(pointwise = alpha, simultaneous = -expm1(log1p(-alpha) / M),
             bonferroni = alpha / M)
  scopes <- if (band == "all") names(rates) else band
  for (scope in scopes) {
    a <- rates[[scope]]
    radius <- apply(abs(scores), 2L, stats::quantile, probs = 1 - a,
                    type = 1L, names = FALSE)
    lo <- numeric(length(size))
    hi <- rep.int(1, length(size))
    i <- success > 0
    j <- success < size
    lo[i] <- stats::qbeta(a / 2, success[i], size[i] - success[i] + 1)
    hi[j] <- stats::qbeta(a / 2, success[j] + 1, size[j] - success[j],
                          lower.tail = FALSE)
    # A declared group with no observations has no estimated center.
    # Retain its whole parameter space, distinct from a missing plot row.
    lo[observed] <- pmax(0, pmin(lo[observed], p[observed] - radius))
    hi[observed] <- pmin(1, pmax(hi[observed], p[observed] + radius))
    lower <- lo[at]
    upper <- hi[at]
    if (band == "all") {
      dat[[paste0(scope, ".lower")]] <- lower
      dat[[paste0(scope, ".upper")]] <- upper
    }
    if (band != "all" || scope == "simultaneous") {
      dat$lower <- lower
      dat$upper <- upper
    }
  }
  limited <- any(B * rates[scopes] < 1)
  note <- paste("Independent observations, one class and groups specified in advance.",
    "Smoothing affects only the reference estimate.",
    "The SD describes the linearized pairs score and is zero for a pure group.")
  if (any(size == 0L))
    note <- paste(note, "A group without observations has no corrected estimate and limits [0,1].")
  if (limited)
    note <- paste(note, "The score quantile uses the sample maximum in at least one scope.")
  attr(dat, "probability.inference") <- list(
    construction = "class-group-pairs",
    correction = "Within-group class proportion",
    calibration.method = "binomial-protected pairs",
    endpoint.construction = paste("Absolute empirical group score quantile with",
      "equal-tailed binomial protection, restricted to [0,1]"),
    law = "inid", draws = B, scope = "Distinct predictor groups for one prespecified class",
    settings = list(coverage.status = "Binomial protection conditional on group membership",
      conditioning = note, critical.components = paste(M, "distinct groups.",
        "Product allocation for simultaneous limits, equal error split for Bonferroni.")))
  frames[[1L]] <- dat
  frames
}
