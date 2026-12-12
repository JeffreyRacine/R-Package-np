# For independent samples from continuous distributions, each number below
# its population median has distribution Bin(n, 1/2). For an edge, add the
# two sign deviances when the errors oppose and otherwise take their maximum.
# Calibrate the largest edge statistic, including shared intermediate groups.
.np_plot_sign_states <- function(n) {
  k <- 0:n
  j <- pmin(k, n - k)
  d <- rep.int(2 * n * log(2), n + 1L)
  positive <- j > 0L
  m <- j[positive]
  d[positive] <- 2 * (m * log(2 * m / n) + (n - m) * log(2 * (n - m) / n))
  ix <- order(d)
  list(n = n, side = sign(k - n / 2), d = d, ix = ix, sorted = d[ix],
       w = stats::dbinom(k, n, .5), high = cummax(ix - 1L))
}

# Joint reflection preserves the event up to the current edge. Half of
# each noncentral mass has the opposite sign. A central state satisfies
# both thresholds if the new deviance passes, and is counted exactly once.
.np_plot_sign_probability <- function(states, cutoff) {
  left <- states[[1L]]
  state <- left$w
  for (j in 2:length(states)) {
    right <- states[[j]]
    mass <- c(0, cumsum(state[left$ix]))
    F <- mass[1L + findInterval(c(cutoff, cutoff - right$d), left$sorted)]
    state <- right$w * ((F[1L] + F[-1L]) / 2)
    state[right$d > cutoff] <- 0
    left <- right
  }
  sum(state)
}

.np_plot_sign_edges <- function(y, x, alpha) {
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y)) ||
      !is.ordered(x) || anyNA(x) || length(y) != length(x))
    stop("median changes require paired finite responses and ordered groups", call. = FALSE)
  values <- lapply(split(y, x, drop = FALSE), sort)
  n <- lengths(values)
  if (length(n) < 2L || any(n == 0L))
    stop("median changes require at least two groups and observations in every group", call. = FALSE)
  states <- lapply(n, .np_plot_sign_states)
  lo <- 0
  hi <- 1 + 4 * max(n) * log(2)
  # Allow for accumulation at a probability jump. Keep every state
  # when the requested tail is below numerical resolution.
  guard <- 64 * .Machine$double.eps * (length(y) + length(n))
  if (alpha > guard) {
    target <- 1 - alpha + guard
    for (i in seq_len(56L)) {
      mid <- (lo + hi) / 2
      if (.np_plot_sign_probability(states, mid) >= target) hi <- mid else lo <- mid
    }
  }
  cutoff <- hi + 128 * .Machine$double.eps * max(1, hi)
  probability <- if (alpha <= guard) 1 else .np_plot_sign_probability(states, cutoff)
  if (!is.finite(probability) || probability < 1 - alpha - guard)
    stop("unable to certify joint sign probability", call. = FALSE)

  edge <- function(i) {
    left <- states[[i]]
    right <- states[[i + 1L]]
    same <- findInterval(cutoff, right$sorted)
    L <- values[[i]]
    R <- values[[i + 1L]]
    k <- which(left$d <= cutoff) - 1L
    # Use the same rounded comparison as the probability recursion:
    # left <= cutoff - right. Reversing the subtraction can split a tie.
    ix <- findInterval(-left$d[k + 1L], right$sorted - cutoff)
    # Largest admissible right count at each left count. When no positive
    # opposite sign passes, use the largest negative count. Reflect for
    # the smallest admissible count. Do not replace infinite limits.
    near <- ifelse(ix > 0L, right$high[pmax(1L, ix)], -1L)
    upper <- ifelse(left$side[k + 1L] >= 0, right$high[same], near)
    upper[upper < 0] <- floor((right$n - 1L) / 2)
    lower <- right$n - rev(upper)
    c(min(c(-Inf, R)[lower + 1L] - c(L, Inf)[k + 1L]),
      max(c(R, Inf)[upper + 1L] - c(-Inf, L)[k + 1L]))
  }
  list(limits = t(vapply(seq_len(length(n) - 1L), edge, numeric(2L))),
       center = unname(diff(vapply(values, stats::median, numeric(1L)))),
       details = list(counts = n, cutoff = cutoff, sign_probability = min(1, probability)))
}

.np_plot_adjacent_medians <- function(object, dots) {
  call <- .np_plot_adjacent_args(dots)
  if (!identical(as.numeric(object[["tau"]]), .5))
    stop("adjacent median ranks require a scalar median fit", call. = FALSE)
  allowed <- c("errors", "tau", "gradients", "alpha", "band", "center", "layout",
    "output", "main", "sub", "xlab", "ylab", "xlim", "ylim", "col", "pch", "cex",
    "lty", "lwd", "type", "render.control", "legend", "data.overlay")
  args <- call$args
  if (any(!nzchar(names(args)))) stop("name all adjacent median arguments", call. = FALSE)
  .np_plot_stop_unused_args(setdiff(names(args), allowed), allowed)
  if (!is.null(args$data.overlay) && .np_plot_match_flag(args$data.overlay, "data.overlay"))
    stop("observations within levels cannot be overlaid on median differences", call. = FALSE)
  args$data.overlay <- TRUE
  parent <- .np_qreg_rank_plot(object, args, names(dots))
  p <- parent$panels[[1L]]
  obs <- p$display$overlay
  grid <- .np_plot_adjacent_grid(p$grid)
  if (!identical(levels(obs$grid[[1L]]), levels(p$grid[[1L]])))
    stop("median changes need the full fitted order", call. = FALSE)
  req <- parent$request
  req$contrast <- "adjacent"
  req$data_overlay <- FALSE
  z <- .np_plot_sign_edges(obs$value, obs$grid[[1L]], req$alpha)
  targets <- parent$targets
  targets$quantity <- "median_difference"
  targets$label <- "Adjacent population median difference"
  id <- targets$target_id
  status <- ifelse(is.finite(z$limits[, 1L]) & is.finite(z$limits[, 2L]), "available", "unbounded")
  intervals <- .np_plot_data_intervals(list(simultaneous = z$limits), id, req$alpha,
    family_id = "family_1", status = status)
  meta <- parent$inference[[1L]]
  meta$center <- "difference of adjacent sample medians"
  meta$construction <- "joint directional sign inversion"
  meta$reference_law <- "Independent binomial signs for continuous responses within groups."
  meta$conditioning <- "Group sizes and factor order are fixed. Small groups can give unbounded limits."
  meta$correction <- "No smoothing correction is estimated."
  meta$correction_uncertainty <- "Joint sign inversion covers both medians and preserves the shared groups."
  meta$scope <- "all successive population median differences in factor order"
  meta$transitions <- grid$edge
  meta$calibration_details <- z$details
  meta$components$simultaneous$calibration <- "maximum directional deviance over adjacent group pairs"
  meta$components$simultaneous$endpoint_construction <- "projection of joint sign acceptance onto adjacent median differences"
  variable <- p$variables$name[1L]
  label <- sprintf("%g%% simultaneous sign limits", 100 * (1 - req$alpha))
  if (any(status == "unbounded"))
    label <- sprintf("%s (%d of %d unbounded)", label, sum(status == "unbounded"), length(status))
  defaults <- list(xlab = paste(variable, "change"), ylab = "Median difference",
    main = targets$label, sub = label, ylim = .np_plot_data_limits(c(z$center, z$limits)))
  style <- dots[intersect(names(dots), c(names(defaults), "xlim", "col", "lty", "lwd", "pch", "cex", "type"))]
  display <- list(kind = "curve", coordinates = "eval_1", style = style, graphics_defaults = defaults,
    graphics = utils::modifyList(defaults, style), interval_style = p$display$interval_style,
    legend = if ("legend" %in% names(dots)) dots$legend else TRUE)
  panel <- .np_plot_data_panel(grid$grid, "X", .np_plot_data_values(z$center, id), intervals, display)
  saved <- .np_plot_data("npqreg", req, stats::setNames(list(panel), names(parent$panels)), targets,
    stats::setNames(list(meta), names(parent$inference)), list(family_1 = list(scope = meta$scope)))
  .np_plot_adjacent_return(saved, call$output, dots[["layout"]])
}
