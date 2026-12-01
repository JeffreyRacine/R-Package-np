# Conditional on the observed predictors, the LP level is a linear map of
# response kernels. Capture the accepted fit once at each distinct predictor.
.np_conditional_lp_response_rows <- function(bws, x, y, ex, ey, cdf) {
  quadratic <- bws$degree == 2L
  fit <- .npRmpi_with_local_regression(.np_conditional_eval_selected(bws, x, y, ex, ey, cdf = cdf,
    gradients = FALSE, categorical.effects = FALSE, se = !quadratic,
    projection.request = if (quadratic) "quadratic-conditional-hat" else 2L))
  if (quadratic) return(fit)
  capture <- attr(fit, ".np.conditional.projection", exact = TRUE)
  if (is.null(capture))
    stop("LP response bootstrap requires fitted Gaussian projection rows", call. = FALSE)
  # The fitted constant-kernel branch omits the donor weight multiplier.
  # Ordinary rows retain their original weights and donor order.
  flat <- capture$constant != 0L
  weights <- capture$weights
  if (all(flat)) weights <- NULL else if (any(flat)) weights[, flat] <- 1
  H <- .Call("C_np_plot_projection_apply", capture$basis, capture$projection,
             weights, PACKAGE = "npRmpi")
  replay <- rowSums(H * t(capture$responses)) * exp(capture$response.logscale)
  level <- fitted(fit)
  if (any(!is.finite(replay)) || any(abs(replay - level) > 1e-8 * (1 + abs(level))))
    stop("LP response bootstrap could not reproduce the fitted conditioning rows", call. = FALSE)
  H
}

# The conditional LP fit evaluates its Y kernel on the dense donor row even
# when the joint X/Y tree is active. Use the same native integral convention.
.np_conditional_lp_cdf_levels <- function(responses, plan) {
  op <- plan$response.operator
  targets <- data.frame(y = plan$gy)
  out <- matrix(0, length(plan$ix), ncol(responses))
  for (b in seq_len(ncol(responses))) {
    kernel <- .np_conditional_literal_kernel_weights(op$bws,
      data.frame(y = responses[, b]), targets, operator = op$operator,
      bandwidth.divide = op$bandwidth.divide, int.do.tree = DO_TREE_NO)
    levels <- plan$weights %*% (kernel / op$scale)
    out[, b] <- levels[plan$coordinates]
  }
  out
}

# The two members of the Gaussian convolution identity differ only in the
# response operator (density or distribution). Preserve the requested row order.
.np_conditional_lp_response_block <- function(task, plan) {
  responses <- task$value
  out <- matrix(0, nrow = length(plan$ix), ncol = ncol(responses))
  native <- if (!is.null(plan$response.operator)) .np_conditional_lp_cdf_levels(responses, plan)
  for (j in seq_along(plan$gy)) {
    rows <- plan$groups[[j]]
    dx <- plan$gy[j] - responses
    kernel <- if (plan$cdf) function(h) stats::pnorm(dx / h) else
      function(h) stats::dnorm(dx / h) / h
    if (is.null(native)) {
      corrected <- plan$weights %*% kernel(plan$main) -
        plan$convolved.weights %*% kernel(plan$convolution) +
        plan$pilot.weights %*% kernel(plan$pilot)
      out[rows, ] <- corrected[plan$ix[rows], , drop = FALSE]
    } else {
      adjustment <- plan$pilot.weights %*% kernel(plan$pilot) -
        plan$convolved.weights %*% kernel(plan$convolution)
      out[rows, ] <- native[rows, , drop = FALSE] + adjustment[plan$ix[rows], , drop = FALSE]
    }
  }
  t(out)
}

.np_conditional_lp_response <- function(bws, x, y, ex, ey, cdf, pilot, B, alpha) {
  B <- .np_plot_gaussian_integer(B, "conditional inference draws")
  if (B < 2L || !is.finite(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("invalid conditional-response draw count or tail probability", call. = FALSE)
  .np_conditional_runtime_admit(nrow(x), B)
  unique.x <- !duplicated(ex[[1L]])
  gx <- ex[[1L]][unique.x]
  gy <- unique(ey[[1L]])
  ix <- match(ex[[1L]], gx)
  iy <- match(ey[[1L]], gy)
  n <- nrow(x)
  m <- length(ix)
  hx <- .npcdhat_physical_bandwidth(bws, "x")
  hy <- .npcdhat_physical_bandwidth(bws, "y")
  # On a CDF surface the fitted predictor can switch to a constant kernel at
  # one target even when the full displayed range includes distant targets.
  # Restrict this option to nonflat training spans on both axes.
  .np_conditional_pairs_kernel_guard(bws, x, y, if (cdf) x else ex, if (cdf) y else ey,
    hx, hy, "LP response bootstrap", fitted.x = !cdf)
  # The task generator uses its existing 128-draw logical blocks. Training
  # donor probabilities are contracted 32 rows at a time, never held n by n.
  bytes <- 8 * (8 * as.double(n) * length(gx) + 8 * as.double(m) * B +
    5 * as.double(n) * B + 14 * n * min(128L, B) + 6 * n * min(32L, n) +
    8 * as.double(m) + 32 * n)
  if (cdf) bytes <- bytes + 8 * (6 * as.double(n) * length(gy) +
    3 * as.double(length(gx)) * length(gy) + m * as.double(min(B, 128L)))
  if (!is.finite(bytes) || bytes > 256 * 1024^2)
    stop("LP response bootstrap exceeds the 256 MiB numerical workspace; reduce draws or grid size", call. = FALSE)
  W <- .np_conditional_lp_response_rows(bws, x, y, ex[unique.x, , drop = FALSE],
                                         ey[unique.x, , drop = FALSE], cdf)
  if (!identical(dim(W), c(length(gx), n)) || any(!is.finite(W)))
    stop("undefined LP conditional-response fitted weights", call. = FALSE)
  z <- list(x = x[[1L]], y = y[[1L]], h = unname(pilot), n = n)
  WP <- matrix(0, nrow(W), ncol(W))
  for (start in seq.int(1L, n, by = 32L)) {
    ii <- seq.int(start, min(start + 31L, n))
    WP <- WP + W[, ii, drop = FALSE] %*% .np_conditional_den_probabilities(z, ii)
  }
  V <- stats::dnorm(outer(gx, z$x, "-") / (sqrt(2) * pilot[1L]))
  mass <- rowSums(V)
  if (any(!is.finite(mass) | mass <= 0))
    stop("undefined conditional-response pilot mass at the requested predictor", call. = FALSE)
  V <- V / mass
  g <- sqrt(2) * pilot[2L]
  plan <- list(weights = W, convolved.weights = WP, pilot.weights = V,
               main = hy, pilot = g, convolution = sqrt(hy^2 + g^2),
               cdf = cdf, ix = ix, gy = gy, groups = unname(split(seq_len(m),
                 factor(iy, levels = seq_along(gy)))),
               tile.label = "Conditional-response bootstrap")
  if (cdf) {
    plan$response.operator <- .np_operator_kernel_weight_scale(
      .npcdhat_make_ybw(bws, y), "integral", 1L, "conditional LP response CDF")
    plan$coordinates <- cbind(ix, iy)
  }
  center <- as.numeric(.np_conditional_lp_response_block(list(value = as.matrix(z$y)), plan))
  target <- original <- numeric(m)
  kernel <- if (cdf) function(d, h) stats::pnorm(d / h) else
    function(d, h) stats::dnorm(d / h) / h
  for (j in seq_along(gy)) {
    ii <- plan$groups[[j]]
    d <- gy[j] - z$y
    target[ii] <- (V %*% kernel(d, g))[ix[ii]]
    if (!cdf) original[ii] <- (W %*% kernel(d, hy))[ix[ii]]
  }
  if (cdf) original <- as.numeric(.np_conditional_lp_cdf_levels(as.matrix(z$y), plan))
  roots <- .np_conditional_dispatch(.np_conditional_tasks(z, B), plan, "lp-response", m) - target
  out <- .np_conditional_bootstrap_slice(center, roots, seq_len(m), "symmetric-sd", alpha)
  out$bands <- out$bands["simultaneous"]
  if (cdf) {
    by.x <- vapply(split(out$se, ix), max, 0)
    scale <- unname(by.x[as.character(ix)])
    cut <- unname(quantile(apply(abs(roots / scale), 2L, max), 1-alpha, type = 1L))
    out$settings <- list(critical.components = c(coordinate = out$critical, predictor = cut))
    out$critical <- NULL
    out$construction <- "lp-response"
    out$target <- "raw conditional CDF at the displayed coordinates"
    out$critical.units <- "standard deviations"
    out$coverage.status <- "experimental finite-grid confidence band"
    out$studentization <- "coordinate SD and maximum response-grid SD at each predictor"
    out$endpoint.construction <- "envelope of two whole-grid bootstrap maxima"
    radius <- cut * scale
    out$bands$simultaneous[, 1L] <- pmin(out$bands$simultaneous[, 1L], center - radius)
    out$bands$simultaneous[, 2L] <- pmax(out$bands$simultaneous[, 2L], center + radius)
  }
  out$original <- original
  out$grid <- data.frame(x = ex[[1L]], y = ey[[1L]])
  out$law <- "conditional-pilot"
  out$correction <- "lp-response"
  out$physical.bandwidth <- c(x = hx, y = hy)
  out$pilot.bandwidth <- pilot
  out$alpha <- alpha
  out$estimated.numerical.bytes <- bytes
  out
}
