# One categorical coordinate. Retain every declared category so the signed
# donor range is observable, including categories with small probability.
.np_categorical_plot_prepare <- function(bws, x, cdf, method, law, center, calibration) {
  if (!identical(center, "bias-corrected") || !method %in% c("bootstrap", "asymptotic") ||
      (method == "bootstrap" && (!identical(law, "inid") || !identical(calibration, "pairs-percentile"))) ||
      (method == "asymptotic" && !is.null(calibration)))
    stop("categorical extrapolation requires corrected asymptotic bands or explicit iid percentiles", call. = FALSE)
  if (!is.data.frame(x) || ncol(x) != 1L || !is.factor(x[[1L]]) ||
      anyNA(x[[1L]]) || nlevels(x[[1L]]) < 2L || !identical(bws[["type", exact = TRUE]], "fixed"))
    stop("categorical extrapolation requires a fixed-bandwidth fit with one declared factor", call. = FALSE)
  f <- x[[1L]]
  if (cdf && (!is.ordered(f) || !identical(bws[["okertype", exact = TRUE]], "racineliyan")))
    stop("categorical CDF extrapolation requires the finite-support Racine-Li-Yan ordered kernel", call. = FALSE)
  if (!cdf && !(if (is.ordered(f))
        bws[["okertype", exact = TRUE]] %in% c("liracine", "wangvanryzin", "racineliyan")
      else bws[["ukertype", exact = TRUE]] %in% c("aitchisonaitken", "liracine")))
    stop("unsupported categorical probability kernel", call. = FALSE)
  counts <- tabulate(as.integer(f), nlevels(f))
  if (any(counts == 0L))
    stop("categorical extrapolation requires an observed donor in every declared level", call. = FALSE)
  original <- .np_make_kbandwidth_unconditional(bws, x)
  pilot <- .np_retained_uniform_constructor(kbandwidth.numeric,
    bw = .np_physical_bandwidth(bws)/2, bwscaling = FALSE, bwtype = "fixed",
    ckertype = bws$ckertype, ckerorder = bws$ckerorder, ckerbound = bws$ckerbound,
    ckerlb = bws$ckerlb, ckerub = bws$ckerub, ukertype = bws$ukertype,
    okertype = .np_density_okertype(bws$okertype), nobs = nrow(x),
    xdati = untangle(x), xnames = names(x))
  donor <- x[match(seq_along(counts), as.integer(f)), , drop = FALSE]
  list(x = x, n = nrow(x), counts = counts, donor = donor, original = original, pilot = pilot,
       categorical.extrapolation = TRUE, cdf = cdf, plot.control.version = 3L,
       plot.law = if (method == "bootstrap") "inid" else "gaussian",
       plot.calibration = if (method == "bootstrap") "pairs-percentile" else "symmetric-sd")
}

.np_categorical_plot_inference <- function(state, grid, alpha, B, bands, normal = FALSE) {
  if (!is.data.frame(grid) || ncol(grid) != 1L || !nrow(grid) ||
      !is.factor(grid[[1L]]) || !identical(levels(grid[[1L]]), levels(state$x[[1L]])) ||
      anyNA(grid[[1L]]) || !is.finite(alpha) || alpha <= 0 || alpha >= .5)
    stop("invalid categorical extrapolation grid or confidence level", call. = FALSE)
  B <- .np_plot_gaussian_integer(B, "categorical inference draws")
  if (B < 2L) stop("categorical inference requires at least two draws", call. = FALSE)
  n <- state$n; levels <- length(state$counts); m <- nrow(grid)
  # Build the donor operator once per distinct category. No sample-square
  # matrix is formed. Count waves reproduce the original iid row-draw order.
  wave <- as.integer(min(B, max(1, floor(16*1024^2/(4*as.double(n))))))
  if (8*(12*as.double(m)*levels + 5*as.double(m)*B + 4*as.double(n)*wave) > 256*1024^2)
    stop("categorical interval workspace exceeds 256 MiB", call. = FALSE)
  op <- if (state$cdf) "integral" else "normal"
  kernel <- function(b) {
    K <- .np_plot_density_matrix(b, state$donor, grid, op)
    .np_plot_density_factor_weights(K, b, state$donor, grid, op)
  }
  original <- kernel(state$original)
  J <- 2*kernel(state$pilot)-original
  structural <- if (state$cdf) as.integer(grid[[1L]]) == levels else rep(FALSE, m)
  if (any(structural)) {
    if (max(abs(J[structural, , drop = FALSE]-1)) > 64*.Machine$double.eps)
      stop("finite-support ordered CDF donor endpoint failed its identity", call. = FALSE)
    J[structural, ] <- 1
  }
  mu <- drop(J %*% (state$counts/n))
  mu[structural] <- 1
  H <- sweep(J-mu, 2L, sqrt(state$counts/(as.double(n)*(n-1))), "*")
  se <- sqrt(rowSums(H^2))
  active <- which(!structural)
  if (any(!is.finite(se)) || any(se[active] <= 0))
    stop("categorical corrected donor variation is unresolved", call. = FALSE)
  draws <- 0L
  raw <- 0
  cuts <- matrix(rep(mu, each = 4L), 4L, m)
  score <- NULL
  gaussian <- identical(state$plot.law, "gaussian")
  process <- !normal && (("simultaneous" %in% bands || "bonferroni" %in% bands) || !gaussian)
  if (length(active)) {
    size <- length(unique(as.integer(grid[[1L]])[active]))
    tail <- alpha/(2*size)
    probs <- c(tail, alpha/2, 1-alpha/2, 1-tail)
    if (gaussian) cuts <- t(outer(se, qnorm(probs)) + mu)
    if (process) {
      if (gaussian) {
        tasks <- .np_conditional_tasks(list(m = levels), B, gaussian = TRUE)
        Z <- .np_conditional_dispatch(tasks, list(factor = H, tile.label = "Categorical Gaussian process"), "gaussian", m)
      } else {
        Z <- matrix(0, m, B)
        prob <- rep.int(1/n, n)
        group <- as.integer(state$x[[1L]])
        for (first in seq.int(1L, B, by = wave)) {
          sz <- min(wave, B-first+1L)
          tasks <- lapply(seq.int(1L, sz, by = 64L), function(i) {
            count <- min(64L, sz-i+1L)
            sampled <- rmultinom(count, n, prob)
            list(start = i, bsz = count, value = rowsum(sampled, group, reorder = TRUE))
          })
          attr(tasks, "rng_final_state") <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
          Z[, first + seq_len(sz)-1L] <- .np_conditional_dispatch(tasks,
            list(factor = (J-mu)/n, tile.label = "Categorical pairs"), "gaussian", m)
        }
        cuts <- vapply(seq_len(m), function(i) mu[i]+quantile(Z[i, ], probs, type = 1L, names = FALSE), numeric(4L))
        score <- cbind(mu, mu)
        for (i in active) score[i, ] <- .np_udist_marginal_score(mu[i], n, 1L, alpha, range(J[i, ]))
      }
      raw <- unname(quantile(apply(abs(Z), 2L, max), 1-alpha, type = 1L))
      draws <- B
    }
  } else size <- 0L
  ints <- .np_marginal_nn_pairs_limits(mu, mu, cuts, raw, bands, alpha, score, structural)
  resolution <- if (!gaussian) .np_marginal_nn_resolution(B, size, alpha, bands, if (state$cdf) "CDF" else "mass")
  list(center = mu, original.center = drop(original %*% (state$counts/n)), se = se,
       bands = ints, intervals = ints, resolution = resolution,
       settings = list(construction = "categorical smoothing extrapolation", alpha = alpha, B = B,
         draws = draws, corrected = TRUE, calibration = state$plot.calibration, law = state$plot.law,
         correction = "twice the half-bandwidth categorical operator minus the fitted operator",
         critical = raw, critical.units = if (state$cdf) "CDF" else "mass",
         family = "requested finite categorical level grid", structural.endpoints = which(structural),
         endpoint.construction = if (gaussian) "normal marginal limits with a finite-level raw Gaussian maximum"
           else "forward iid percentiles with a signed-donor score hull and a finite-level raw pairs maximum"))
}
