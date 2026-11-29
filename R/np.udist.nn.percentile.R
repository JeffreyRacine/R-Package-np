# Univariate exact pairs inference. The selected rank is fixed within an
# original. Donor and query radii are recomputed from each resampled dataset.
.np_marginal_nn_radius <- function(sorted, at, count, start.only = FALSE) {
  n <- length(sorted)
  if (count < 1L || count > n)
    stop("nearest-neighbour count is outside the available sample", call. = FALSE)
  left <- rep.int(1L, length(at))
  right <- rep.int(n - count + 1L, length(at))
  repeat {
    i <- which(left < right)
    if (!length(i)) break
    mid <- left[i] + (right[i] - left[i]) %/% 2L
    # At the solution, the full window of k closest observations starts here.
    move <- at[i] - sorted[mid] > sorted[mid + count] - at[i]
    left[i[move]] <- mid[move] + 1L
    right[i[!move]] <- mid[!move]
  }
  if (start.only) return(left)
  pmax(abs(at - sorted[left]), abs(sorted[left + count - 1L] - at))
}

.np_udist_nn_percentile_prepare <- function(bws, x, bounded = FALSE, higher = FALSE) {
  kernel <- bws[["ckertype", exact = TRUE]]
  ann <- identical(bws[["type", exact = TRUE]], "adaptive_nn")
  beta <- identical(kernel, "beta")
  if (!inherits(bws, "dbandwidth") || !bws$type %in% c("adaptive_nn", "generalized_nn") ||
      !is.data.frame(x) || ncol(x) != 1L || !is.numeric(x[[1L]]) ||
      nrow(x) < 3L || any(!is.finite(x[[1L]])) || anyDuplicated(x[[1L]]) ||
      !(isTRUE(bws$ckerorder == 2L) || (higher && !bounded &&
        kernel %in% c("gaussian","epanechnikov") && bws$ckerorder %in% c(4L,6L,8L))) || !kernel %in% c("gaussian", "epanechnikov", "uniform", "beta") ||
      (if (bounded) !bws$ckerbound %in% c("fixed","range") else
       !identical(bws$ckerbound, if (beta) "fixed" else "none")))
    stop("nearest-neighbour CDF percentiles require one untied numeric predictor and a qualified second-order kernel and support", call. = FALSE)
  h <- .np_physical_bandwidth(bws)
  pkg <- getNamespaceName(environment(.np_physical_bandwidth))
  rank <- .Call("C_np_plot_ann_rank_decode", as.double(h), as.integer(nrow(x)), PACKAGE = pkg)
  if (length(rank$lookup) != 1L || rank$extended || rank$distance.scale != 1 ||
      rank$lookup < 1L || rank$lookup + as.integer(ann) > nrow(x))
    stop("nearest-neighbour CDF percentiles require an interior unscaled neighbour count", call. = FALSE)
  bounds <- if (beta) {
    low <- bws[["ckerlb", exact = TRUE]]
    high <- bws[["ckerub", exact = TRUE]]
    if (length(low) != 1L || length(high) != 1L || !is.finite(high-low) ||
        high <= low || any(x[[1L]] <= low | x[[1L]] >= high))
      stop("beta nearest-neighbour CDF percentiles require observations strictly within known bounds", call. = FALSE)
    c(low, high)
  }
  if (bounded) {
    bounds <- c(bws[["ckerlb",exact=TRUE]],bws[["ckerub",exact=TRUE]])
    if (length(bounds)!=2L || anyNA(bounds) || bounds[1L]>=bounds[2L] ||
        !any(is.finite(bounds)) || any(x[[1L]]<bounds[1L] | x[[1L]]>bounds[2L]) ||
        (identical(bws$ckerbound,"fixed") && any(x[[1L]] %in% bounds)))
      stop("invalid bounded nearest-neighbour CDF sample or support",call.=FALSE)
  }
  list(x = x, n = nrow(x), ann = ann, rank = rank$lookup, kernel = kernel, bounds = bounds,
       type = bws$type, order = order(x[[1L]]), plot.construction = "joint-process",
       plot.calibration = "pairs-percentile", plot.law = "inid", nn.percentile = TRUE)
}

.np_udist_nn_kernel_rows <- function(plan, x, delta, radius, corrected) {
  g <- plan$grid
  if (isTRUE(plan$bounded) && !identical(plan$kernel,"beta")) {
    values <- .np_udist_nn_bound_cdf(plan,x,delta,radius,corrected)
  } else if (!is.null(plan[["kernel.order",exact=TRUE]])) {
    u <- if (plan$ann) sweep(delta,2L,radius,"/") else delta/radius
    order <- plan$kernel.order
    signed.tail <- !is.null(plan$tail.pivot)
    if (signed.tail) {
      upper <- g > plan$tail.pivot
      u[upper,] <- -u[upper,,drop=FALSE]
    }
    if (corrected && order==8L)
      values <- 2*.np_udist_signed_primitive(u,plan$kernel,8L) -
        .np_udist_signed_primitive(u/2^(1/8),plan$kernel,8L)
    else values <- .np_udist_signed_primitive(u,plan$kernel,order+2L*corrected)
    if (signed.tail) values[upper,] <- -values[upper,,drop=FALSE]
  } else if (identical(plan$kernel, "beta")) {
    bounds <- plan$bounds
    width <- diff(bounds)
    precision <- (width/radius)^2
    if (any(!is.finite(precision)) || any(precision <= 0))
      stop("nearest-neighbour beta CDF concentration is not representable", call. = FALSE)
    left <- (x-bounds[1L])/width
    right <- (bounds[2L]-x)/width
    values <- matrix(0, length(g), length(x))
    signed <- !is.null(plan$tail.pivot)
    for (j in seq_along(g)) {
      upper <- if (signed) g[j] > plan$tail.pivot else g[j] > bounds[1L] + .5*width
      target <- if (upper) (bounds[2L]-g[j])/width else (g[j]-bounds[1L])/width
      p <- if (plan$ann) precision else precision[j]
      a <- if (upper) right*p else left*p
      b <- if (upper) left*p else right*p
      lower <- !upper || signed
      main <- pbeta(target, 1+a, 1+b, lower.tail = lower)
      value <- if (corrected) 2*main-pbeta(target, 1+a/2, 1+b/2, lower.tail = lower) else main
      values[j, ] <- if (signed && upper) -value else value
    }
  } else {
    u <- if (plan$ann) sweep(delta, 2L, radius, "/") else delta/radius
    if (identical(plan$kernel, "gaussian")) {
      values <- pnorm(u)
      if (corrected) {
        moment <- u*dnorm(u)
        moment[is.infinite(u)] <- 0
        values <- values + .5*moment
      }
    } else if (identical(plan$kernel, "epanechnikov")) {
      u[] <- pmax(-1, pmin(1, u/sqrt(5)))
      values <- if (corrected) .np_udist_epanechnikov_cdf4(u) else .5 + .25*u*(3-u^2)
    } else {
      u[] <- pmax(-1, pmin(1, u))
      values <- if (corrected) .np_udist_uniform_cdf4(u) else .5 + .5*u
    }
  }
  values
}

.np_udist_nn_pairs_value <- function(plan, counts, scale = 1, corrected = TRUE, observed = FALSE) {
  counts <- counts[plan$order]
  x <- plan$sorted[counts > 0L]
  weights <- counts[counts > 0L]
  sorted <- rep.int(x, weights)
  g <- plan$grid
  radius <- scale * .np_marginal_nn_radius(sorted, if (plan$ann) x else g,
                                           plan$rank + as.integer(plan$ann))
  if (any(!is.finite(radius)) || (observed && any(radius <= 0)))
    stop("nearest-neighbour CDF radius is undefined for the supplied original sample", call. = FALSE)
  delta <- outer(g, x, "-")
  zero <- radius == 0
  radius[zero] <- 1
  values <- .np_udist_nn_kernel_rows(plan,x,delta,radius,corrected)
  if (any(zero)) {
    # Tied bootstrap donors carry their limiting integrated kernel. The
    # beta law is centred on a strictly interior donor at zero bandwidth.
    if (plan$ann) {
      tied <- delta[, zero, drop = FALSE]
      values[, zero] <- (tied > 0) + .5*(tied == 0)
    } else {
      tied <- delta[zero, , drop = FALSE]
      values[zero, ] <- (tied > 0) + .5*(tied == 0)
    }
    if (!is.null(plan$tail.pivot)) {
      # Tied upper-tail limits use the same negative-survival units as other donors.
      upper <- g > plan$tail.pivot
      if (plan$ann) values[upper,zero] <- values[upper,zero,drop=FALSE]-1
      else values[upper & zero,] <- values[upper & zero,,drop=FALSE]-1
    }
  }
  if (isTRUE(plan$bounded)) {
    values[g==plan$bounds[1L],] <- 0
    values[g==plan$bounds[2L],] <- as.numeric(is.null(plan$tail.pivot))
  }
  ans <- drop(values %*% weights) / length(sorted)
  if (any(!is.finite(ans))) stop("nonfinite nearest-neighbour CDF", call. = FALSE)
  ans
}

.np_udist_nn_pairs_block <- function(task, plan) {
  # Columns of the count matrix are in original training order.
  if (isTRUE(plan$density) && is.null(plan[["kernel.order",exact=TRUE]]) && !isTRUE(plan$two.scale) && identical(plan$kernel,"epanechnikov"))
    return(.np_udens_epa_gnn_block(task,plan))
  evaluate <- if (isTRUE(plan[["mixed.nn.cdf",exact=TRUE]])) .np_udist_mixed_nn_value else if (isTRUE(plan[["joint.orthant",exact=TRUE]])) .np_udist_joint_nn_value else if (isTRUE(plan$density) && !is.null(plan[["kernel.order",exact=TRUE]]))
    .np_udens_signed_nn_value else if (isTRUE(plan$two.scale)) .np_udens_nn_two_scale else if (isTRUE(plan$density)) {
    if (identical(plan$kernel, "gaussian")) .np_udens_gaussian_nn_value else .np_udens_uniform_nn_value
  } else if (isTRUE(plan[["joint.density",exact=TRUE]])) {
    if (isTRUE(plan[["mixed.nn.density",exact=TRUE]])) .np_udist_mixed_nn_value else .np_udist_joint_nn_value
  } else .np_udist_nn_pairs_value
  values <- vapply(seq_len(task$bsz), function(j)
    evaluate(plan, task$value[, j]), numeric(NROW(plan$grid)))
  t(matrix(values, NROW(plan$grid), task$bsz))
}

.np_udist_nn_percentile <- function(state, grid, alpha, B, bands) {
  if (!is.data.frame(grid) || !identical(names(grid), names(state$x)) ||
      nrow(grid) < 1L || !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])) ||
      (!is.null(state$bounds) && any(grid[[1L]] < state$bounds[1L] | grid[[1L]] > state$bounds[2L])))
    stop("invalid univariate nearest-neighbour CDF grid", call. = FALSE)
  B <- .np_plot_gaussian_integer(B, "nearest-neighbour CDF pairs draws")
  if (B < 2L || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("invalid nearest-neighbour CDF confidence level or bootstrap count", call. = FALSE)
  m <- nrow(grid)
  workspace <- .np_marginal_nn_workspace(state$n, m, B)
  plan <- list(sorted = state$x[[1L]][state$order], order = state$order, grid = grid[[1L]],
               kernel = state$kernel, rank = state$rank, ann = state$ann, bounds = state$bounds)
  ones <- rep.int(1L, state$n)
  mu <- .np_udist_nn_pairs_value(plan, ones, observed = TRUE)
  original <- .np_udist_nn_pairs_value(plan, ones, corrected = FALSE, observed = TRUE)
  pilot <- .np_udist_nn_pairs_value(plan, ones, scale = 1/sqrt(2), observed = TRUE)
  edges <- if (is.null(state$bounds)) rep(FALSE, m) else grid[[1L]] %in% state$bounds
  size <- length(unique(grid[[1L]][!edges]))
  sample <- .np_marginal_nn_pairs_sample(plan, B, alpha, mu, edges, workspace, family.size = size)
  se <- sample$se
  if (any(!is.finite(se)) || any(se[!edges] <= 0))
    stop("nearest-neighbour CDF bootstrap has unresolved interior variation", call. = FALSE)
  bounds <- if (identical(state$kernel, "beta")) c(-1, 2) else
    .np_udist_marginal_range(1L, paste0(state$kernel, "2"))
  p <- (mu-bounds[1L])/diff(bounds)
  score <- cbind(mu, mu)
  active <- which(!edges)
  if (any(p[active] <= 0 | p[active] >= 1))
    stop("nearest-neighbour CDF center is outside the signed-score interior", call. = FALSE)
  if (length(active)) {
    effective <- p[active]*(1-p[active])/(se[active]/diff(bounds))^2
    if (any(!is.finite(effective)) || any(effective <= 0))
      stop("nearest-neighbour CDF score scale is undefined", call. = FALSE)
    score[active, ] <- .np_udist_marginal_score(mu[active], effective, 1L, alpha, bounds)
  }
  intervals <- .np_marginal_nn_pairs_limits(mu, pilot, sample$cuts, sample$raw, bands, alpha, score, edges)
  resolution <- .np_marginal_nn_resolution(B, size, alpha, bands, "CDF")
  list(center = mu, original.center = original, se = se, intervals = intervals, resolution = resolution,
       settings = list(construction = "nearest-neighbour CDF pairs percentiles", calibration = "pairs-percentile",
         law = "inid", alpha = alpha, B = B, corrected = TRUE, bwtype = state$type,
         correction = if (identical(state$kernel, "beta")) "signed two-scale beta CDF" else "fourth-order equivalent CDF",
         critical = sample$raw, critical.units = "CDF", family = "requested finite univariate CDF grid",
         endpoint.construction = "signed corrected percentiles and a scale-sensitivity and variance-score hull; finite-grid maximum absolute deviation",
         bandwidth.procedure = list(rule = "fitted neighbour count, recomputed physical radii in each pairs draw"),
         structural.endpoints = which(edges), draws = if (length(active)) B else 0L,
         per.process.bytes = sample$budget))
}

.np_marginal_nn_workspace <- function(n, m, B) {
  n <- as.double(n)
  # Draws are retained once, with at most 16 MiB of counts per wave. Bound
  # per-process temporary kernel/transport matrices as well as retained draws.
  wave <- as.integer(min(B, max(1, floor(16*1024^2/(4*n)))))
  budget <- 8*(24*n*m + 32*n + 5*as.double(m)*B + 4*n*wave + 8*B)
  if (!is.finite(budget) || budget > 256*1024^2)
    stop("nearest-neighbour percentile workspace exceeds 256 MiB per process", call. = FALSE)
  list(wave = wave, budget = budget)
}

.np_marginal_nn_pairs_draws <- function(plan, B, workspace, block.draw = NULL, n = length(plan$sorted)) {
  n <- as.double(n)
  wave <- workspace$wave
  draws <- matrix(0, NROW(plan$grid), B)
  prob <- rep(1/n, n)
  for (first in seq.int(1L, B, by = wave)) {
    size <- min(wave, B-first+1L)
    tasks <- lapply(seq.int(1L, size, by = 32L), function(j) {
      count <- min(32L, size-j+1L)
      counts <- if (is.null(block.draw)) rmultinom(count, n, prob)
        else block.draw(first+j-1L, first+j+count-2L)
      list(start = j, bsz = count, value = counts)
    })
    attr(tasks, "rng_final_state") <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    draws[, first + seq_len(size) - 1L] <- .np_udist_nn_pairs_dispatch(tasks, plan)
  }
  draws
}

.np_marginal_nn_pairs_sample <- function(plan, B, alpha, mu, edges, workspace, standardized = FALSE,
                                         partial = FALSE, family.size = sum(!edges), block.draw = NULL) {
  m <- length(mu)
  if (any(!edges)) {
    draws <- .np_marginal_nn_pairs_draws(plan, B, workspace, block.draw=block.draw)
    se <- apply(draws, 1L, sd)
    tails <- alpha/(2*family.size)
    cuts <- vapply(seq_len(m), function(i)
      quantile(draws[i, ], c(tails, alpha/2, 1-alpha/2, 1-tails),
               type = 1L, names = FALSE), numeric(4L))
    raw <- unname(quantile(apply(abs(draws-mu), 2L, max), 1-alpha, type = 1L))
  } else {
    se <- numeric(m)
    raw <- 0
    cuts <- matrix(rep(mu, each = 4L), 4L, m)
  }
  z <- if (standardized) {
    if (any(!is.finite(se) | se<=0))
      stop("nearest-pairs density has unresolved bootstrap variation",call.=FALSE)
    scale <- if (partial) sqrt(se) else se
    quantile(apply(abs((draws-mu)/scale),2L,max),1-alpha,type=1L,names=FALSE)
  }
  list(se = se, raw = raw, cuts = cuts, budget = workspace$budget, standardized=z)
}

.np_marginal_nn_pairs_limits <- function(mu, pilot, cuts, raw, bands, alpha,
                                         score = NULL, edges = rep(FALSE, length(mu)), alternative = NULL) {
  below <- above <- pilot
  if (!is.null(alternative)) {
    below <- pmin(pilot, alternative)
    above <- pmax(pilot, alternative)
    cuts[1L, ] <- cuts[1L, ] + pmin(0, below-mu)
    cuts[4L, ] <- cuts[4L, ] + pmax(0, above-mu)
  }
  point <- cbind(lower = pmin(mu, cuts[2L, ]) + pmin(0, below-mu),
                 upper = pmax(mu, cuts[3L, ]) + pmax(0, above-mu))
  if (!is.null(score)) {
    point[, 1L] <- pmin(point[, 1L], score[, 1L])
    point[, 2L] <- pmax(point[, 2L], score[, 2L])
  }
  joint <- cbind(lower = pmin(mu-raw, below-raw, point[, 1L]),
                 upper = pmax(mu+raw, above+raw, point[, 2L]))
  bonf <- cbind(lower = pmin(cuts[1L, ], joint[, 1L]),
                upper = pmax(cuts[4L, ], joint[, 2L]))
  if (any(edges)) {
    # All resampled CDFs have identical values at the support endpoints.
    point[edges, ] <- joint[edges, ] <- bonf[edges, ] <- cbind(mu[edges], mu[edges])
  }
  lapply(list(pointwise = point, simultaneous = joint, bonferroni = bonf)[bands],
    function(v) array(v, c(length(mu),2L,1L), dimnames = list(NULL,c("lower","upper"),as.character(alpha))))
}

.np_marginal_nn_resolution <- function(B, size, alpha, bands, label) {
  if (size) {
    diagnostics <- .np_band_resolution(B, rep(label, size), alpha,
      rep(TRUE, size), bands)
    marginal <- diagnostics$band != "simultaneous"
    diagnostics$nominal_tail_draws[marginal] <- diagnostics$nominal_tail_draws[marginal]/2
    diagnostics$order_index[marginal] <- pmax(1L, ceiling(diagnostics$nominal_tail_draws[marginal]))
    diagnostics$resolution_limited[marginal] <- diagnostics$nominal_tail_draws[marginal]<1
    diagnostics$calibration[marginal] <- "percentile"
    diagnostics
  }
}

.np_udist_nn_pairs_dispatch <- function(tasks, plan) {
  worker <- function(task, plan) .np_udist_nn_pairs_block(task, plan)
  .npRmpi_bootstrap_fanout_enabled(n = nrow(tasks[[1L]]$value),
    B = sum(vapply(tasks, function(task) task$bsz, 0L)), chunk.size = 32L,
    what = "nearest-neighbour pairs")
  t(.npRmpi_bootstrap_run_fanout(tasks, worker, ncol.out = NROW(plan$grid),
    what = "nearest-neighbour pairs", profile.where = "mpi.applyLB:udist-nn-pairs",
    progress.label = "Nearest-neighbour pairs", progress.unit = "rep", plan = plan,
    required.bindings = list(.np_udist_nn_pairs_block = .np_udist_nn_pairs_block)))
}
