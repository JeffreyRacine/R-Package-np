.np_conditional_lp_default_control <- function(x, y, perspective, neval, cdf) {
  if (isTRUE(perspective)) .np_conditional_lp_surface_size(neval)
  pilot <- .np_plot_corrected_activity_run("Selecting local-constant response pilot",
    .np_with_seed(42L, npcdensbw(xdat=x, ydat=y, regtype="lc")))
  np_conditional_bias_control("lp-response", pilot.bandwidth=pilot,
    simultaneous=if (cdf) "slice-bonferroni")
}

# Cubic fits may use different precision paths at adjacent coordinates.
# Slot one is the level direction of the accepted anchored solve. Ordinary
# and ridge rows use the stored adjoint. Never solve a second set of equations.
.np_conditional_lp_level_rows <- function(capture, n, m) {
  policy <- attr(capture, ".np.fit.precision", exact = TRUE)
  if (!is.matrix(policy) || nrow(policy) != m || ncol(policy) < 2L ||
      any(!is.finite(policy)) || any(policy[, 1L] < 0) ||
      length(capture$constant) != m || !all(capture$constant %in% 0:1) ||
      !is.matrix(capture$projection) || nrow(capture$projection) != m)
    stop("Invalid fitted conditional projection metadata", call. = FALSE)
  anchored <- policy[, 1L] == 0 & policy[, 2L] > 0
  stride <- nrow(capture$coordinate)
  if (any(anchored) && (length(stride) != 1L || stride < 1L ||
      length(capture$captured) != m || !isTRUE(all(capture$captured[anchored] >= 1L)) ||
      !is.matrix(capture$directions) ||
      ncol(capture$directions) < 1L + (max(which(anchored)) - 1L) * stride))
    stop("Missing fitted conditional level direction", call. = FALSE)
  H <- matrix(0, m, n)
  for (j in seq_len(m)) {
    if (anchored[j]) {
      P <- matrix(capture$directions[, 1L + (j - 1L) * stride], nrow = 1L)
      attr(P, ".np.fit.precision") <- policy[j, , drop = FALSE]
    } else P <- capture$projection[j, , drop = FALSE]
    H[j, ] <- .Call("C_np_plot_projection_apply", capture$basis, P,
                    if (capture$constant[j]) NULL else capture$weights[, j, drop = FALSE],
                    PACKAGE = "npRmpi")
  }
  attr(H, "fitted.rows") <- c(max.ridge = max(policy[, 1L]),
                              constant = as.numeric(any(capture$constant != 0L)),
                              anchored = as.numeric(any(anchored)))
  H
}

# Conditional on the observed predictors, the LP level is a linear map of
# response kernels. Capture the accepted fit once at each distinct predictor.
.np_conditional_lp_response_rows <- function(bws, x, y, ex, ey, cdf) {
  quadratic <- bws$degree == 2L
  fit <- .npRmpi_with_local_regression(.np_conditional_eval_selected(bws, x, y, ex, ey, cdf = cdf,
    gradients = FALSE, categorical.effects = FALSE, se = !quadratic,
    projection.request = if (quadratic) "quadratic-conditional-hat" else as.integer(bws$degree + 1L)))
  if (quadratic) return(fit)
  capture <- attr(fit, ".np.conditional.projection", exact = TRUE)
  if (is.null(capture))
    stop("LP response bootstrap requires fitted Gaussian projection rows", call. = FALSE)
  if (bws$degree > 2L) {
    H <- .np_conditional_lp_level_rows(capture, nrow(x), nrow(ex))
  } else {
    # The fitted constant-kernel branch omits the donor weight multiplier.
    # Ordinary rows retain their original weights and donor order.
    flat <- capture$constant != 0L
    weights <- capture$weights
    if (all(flat)) weights <- NULL else if (any(flat)) weights[, flat] <- 1
    H <- .Call("C_np_plot_projection_apply", capture$basis, capture$projection,
               weights, PACKAGE = "npRmpi")
  }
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

.np_conditional_lp_cdf_metadata <- function(out, common) {
  out$settings <- list(critical.components = c(coordinate = out$critical, predictor = common))
  out$critical <- NULL
  out$construction <- "lp-response"
  out$target <- "raw conditional CDF at the displayed coordinates"
  out$critical.units <- "standard deviations"
  out$coverage.status <- "experimental finite-grid confidence band"
  out$studentization <- "coordinate SD and maximum response-grid SD at each predictor"
  out$endpoint.construction <- "envelope of two whole-grid bootstrap maxima"
  out
}

# Each displayed ordinate needs grid coordinates, estimates, errors and endpoints.
# Check the irreducible return object before expanding either axis. Ordinary
# displays take the arithmetic-only path. A finite R heap limit is respected
# independently of the working-set targets used to batch the computation.
.np_conditional_lp_surface_size <- function(neval) {
  m <- as.double(neval)^2
  if (length(m) != 1L || !is.finite(m) || m > .Machine$integer.max)
    stop("the requested LP surface exceeds the native evaluation index range; reduce neval", call. = FALSE)
  output.bytes <- 8 * 16 * m
  if (output.bytes <= 256 * 1024^2) return(invisible(m))
  heap.limit <- get0("mem.maxVSize", baseenv(), mode = "function")
  heap.mb <- if (is.null(heap.limit)) Inf else heap.limit()
  if (is.finite(heap.mb)) {
    used.bytes <- gc(verbose = FALSE)["Vcells", "used"] * 8
    if (output.bytes >= heap.mb * 1024^2 - used.bytes)
      stop("the requested LP surface exceeds the available R vector heap; reduce neval", call. = FALSE)
  }
  invisible(m)
}

# Two passes over identical logical draw blocks give all coordinate SDs and
# whole-grid maxima without retaining B by grid roots. Group size also bounds
# the fitted rows and the native response-kernel matrix when neval is large.
.np_conditional_lp_tiled <- function(bws, x, y, ex, ey, cdf, pilot, B, alpha, band = "simultaneous", guarded = FALSE) {
  m <- nrow(ex)
  ix <- match(ex[[1L]], unique(ex[[1L]]))
  iy <- match(ey[[1L]], unique(ey[[1L]]))
  scope <- .np_rng_scope_capture()
  start <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  .np_bias_replay_check("gaussian", NULL, TRUE, seed = start)
  end <- NULL
  original <- center <- se <- root.mean <- slice.scale <- numeric(m)
  maxima <- slice.maxima <- numeric(B)
  # Marginal ranks need all draws for each ordinate. Retain at most 32 MiB
  # (or one ordinate) and reuse these roots instead of generating them twice.
  joint <- !band %in% c("pointwise", "pmzsd")
  marginal <- !band %in% c("simultaneous", "pmzsd")
  point <- NULL
  tile.size <- 4096L
  if (marginal) {
    tile.size <- max(1L, min(tile.size, floor(32 * 1024^2 / (8 * B))))
    point <- bonf <- numeric(m)
  }
  fitted.rows <- NULL
  for (at in split(seq_len(m), (ix - 1L) %/% 64L)) {
    xindex <- match(ix[at], unique(ix[at]))
    raw.max <- if (cdf && joint) matrix(0, max(xindex), B)
    for (y.group in split(seq_along(at), (iy[at] - 1L) %/% 64L)) {
      for (jj in split(y.group, (seq_along(y.group) - 1L) %/% tile.size)) {
        rows <- at[jj]
        prep <- .np_conditional_lp_prepare(bws,x,y,ex[rows,,drop=FALSE],
                                          ey[rows,,drop=FALSE],cdf,pilot)
        info <- attr(prep$plan$weights, "fitted.rows", exact = TRUE)
        if (!is.null(info))
          fitted.rows <- if (is.null(fitted.rows)) info else pmax(fitted.rows, info)
        original[rows] <- prep$original
        center[rows] <- prep$center
        mean <- ss <- numeric(length(rows))
        # One task draws 128 responses per donor. Boundary placement is part
        # of the archived stream. Several tasks can run concurrently on MPI.
        blocks <- max(1L,min(8L,floor(64*1024^2 / (8*4*128*max(nrow(x),length(rows))))))
        size <- 128L * blocks
        if (marginal) saved <- matrix(NA_real_, length(rows), B)
        for (pass in seq_len(if (joint && !guarded) 2L else 1L)) {
          reuse <- marginal && pass == 2L
          if (!reuse) .np_rng_scope_state(scope, start)
          for (i in seq.int(1L,B,by=size)) {
            cols <- seq.int(i,min(B,as.double(i)+size-1))
            roots <- if (reuse) saved[, cols, drop = FALSE] else
              .np_conditional_lp_draws(prep,length(cols))
            if (pass == 1L) {
              if (marginal) saved[, cols] <- roots
              avg <- rowMeans(roots)
              change <- avg - mean
              ss <- ss + rowSums((roots - avg)^2) +
                change^2 * ((i-1) * length(cols) / cols[length(cols)])
              mean <- mean + change * (length(cols) / cols[length(cols)])
            } else {
              roots <- abs(roots)
              maxima[cols] <- pmax(maxima[cols],apply(roots/se[rows],2L,max))
            }
            # The slice maximum uses unscaled absolute errors. The guarded
            # variant therefore needs only one pass, even for large grids.
            if (cdf && joint && pass == (if (guarded) 1L else 2L)) {
              if (guarded) roots <- abs(roots)
              for (j in unique(xindex[jj])) {
                r <- xindex[jj] == j
                raw.max[j,cols] <- pmax(raw.max[j,cols],apply(roots[r,,drop=FALSE],2L,max))
              }
            }
          }
          state <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
          if (!is.null(end) && !identical(end,state))
            stop("conditional-response bootstrap passes consumed different draws",call.=FALSE)
          end <- state
          if (pass == 1L) {
            root.mean[rows] <- mean
            se[rows] <- sqrt(ss/(B-1L))
            if (joint && any(!is.finite(se[rows]) | (!guarded & se[rows] <= 0)))
              stop("LP response joint band has undefined bootstrap scale at a grid coordinate",call.=FALSE)
          }
        }
        if (marginal) {
          widths <- .np_conditional_absolute_widths(saved, alpha, m)
          point[rows] <- widths$point
          bonf[rows] <- widths$bonf
        }
      }
    }
    if (cdf && joint) {
      scale <- vapply(seq_len(nrow(raw.max)), function(j) max(se[at[xindex==j]]),0)
      if (any(!is.finite(scale) | scale <= 0))
        stop("LP response joint band requires a positive scale in every predictor slice", call.=FALSE)
      slice.scale[at] <- scale[xindex]
      slice.maxima <- pmax(slice.maxima,apply(raw.max/scale,2L,max))
    }
  }
  if (!joint)
    return(.np_conditional_lp_marginal(original, center, se, root.mean, B, alpha, band, point, fitted.rows))
  cut <- if (guarded) stats::qnorm(alpha/(2*m),lower.tail=FALSE) else
    unname(stats::quantile(maxima,1-alpha,type=1L))
  radius <- cut*se
  out <- list(center=center,se=se,scale=se,root_mean=root.mean,critical=cut,
              calibration="symmetric-sd",B=B)
  out$fitted.rows <- fitted.rows
  if (cdf) {
    common <- unname(stats::quantile(slice.maxima,1-alpha,type=1L))
    out <- .np_conditional_lp_cdf_metadata(out,common)
    if (guarded) {
      out$endpoint.construction <- "whole-grid bootstrap slice maximum enclosing Gaussian Bonferroni radii"
      if (any(se == 0))
        .np_warning("Some coordinates have zero response SD. Joint limits retain slice protection. Marginal ranks can miss tail uncertainty.")
    }
    radius <- pmax(radius,common*slice.scale)
  }
  out$bands <- list(simultaneous=cbind(lower=center-radius,upper=center+radius))
  if (marginal) {
    out$bands$pointwise <- cbind(lower = center - point, upper = center + point)
    out$bands$bonferroni <- cbind(lower = center - bonf, upper = center + bonf)
  }
  out$original <- original
  .np_conditional_lp_scopes(out, band, alpha)
}

.np_conditional_lp_prepare <- function(bws, x, y, ex, ey, cdf, pilot) {
  unique.x <- !duplicated(ex[[1L]])
  gx <- ex[[1L]][unique.x]
  gy <- unique(ey[[1L]])
  ix <- match(ex[[1L]], gx)
  iy <- match(ey[[1L]], gy)
  n <- nrow(x)
  m <- length(ix)
  hy <- .npcdhat_physical_bandwidth(bws, "y")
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
  list(z = z, plan = plan, target = target, center = center, original = original)
}

.np_conditional_lp_draws <- function(prep, B) {
  .np_conditional_dispatch(.np_conditional_tasks(prep$z, B), prep$plan,
                           "lp-response", length(prep$target)) - prep$target
}

# Marginal ranks and normal limits need no standardized whole-grid maximum.
# Both storage paths publish the same corrected scale and endpoint provenance.
.np_conditional_lp_marginal <- function(original, center, se, mean, B, alpha, band, point, fitted.rows = NULL) {
  if (any(!is.finite(se)))
    stop("LP response has nonfinite bootstrap scale at a grid coordinate", call. = FALSE)
  out <- list(original = original, center = center, se = se, scale = se,
              root_mean = mean, B = B, calibration = "symmetric-sd")
  out$fitted.rows <- fitted.rows
  if (band == "pmzsd") {
    if (any(se <= 0))
      stop("LP response normal-sd requires positive bootstrap scale at every coordinate", call. = FALSE)
    out$critical <- stats::qnorm(1 - alpha / 2)
    radius <- out$critical * se
    out$bands <- list(pmzsd = cbind(lower = center - radius, upper = center + radius))
    out$calibration <- "normal-sd"
    out$endpoint.construction <- "normal critical value times conditional-response bootstrap SD"
    return(out)
  }
  if (any(se == 0))
    .np_warning("LP response has zero bootstrap SD at some coordinates. Marginal absolute ranks remain defined but can miss tail uncertainty.")
  out$bands <- list(pointwise = cbind(lower = center - point, upper = center + point))
  .np_conditional_lp_scopes(out, band, alpha)
}

.np_conditional_lp_tile <- function(bws, x, y, ex, ey, cdf, pilot, B, alpha, band = "simultaneous") {
  prep <- .np_conditional_lp_prepare(bws, x, y, ex, ey, cdf, pilot)
  m <- nrow(ex)
  ix <- prep$plan$ix
  original <- prep$original
  center <- prep$center
  roots <- .np_conditional_lp_draws(prep, B)
  if (band %in% c("pointwise", "pmzsd")) {
    avg <- rowMeans(roots)
    se <- sqrt(rowSums((roots - avg)^2) / (B - 1L))
    return(.np_conditional_lp_marginal(original, center, se, avg, B, alpha, band,
      .np_conditional_absolute_widths(roots, alpha, m)$point))
  }
  out <- .np_conditional_bootstrap_slice(center, roots, seq_len(m), "symmetric-sd", alpha,
    scale.error="LP response joint band has undefined bootstrap scale at a grid coordinate")
  if (cdf) {
    by.x <- vapply(split(out$se, ix), max, 0)
    scale <- unname(by.x[as.character(ix)])
    cut <- unname(quantile(apply(abs(roots / scale), 2L, max), 1-alpha, type = 1L))
    out <- .np_conditional_lp_cdf_metadata(out, cut)
    radius <- cut * scale
    out$bands$simultaneous[, 1L] <- pmin(out$bands$simultaneous[, 1L], center - radius)
    out$bands$simultaneous[, 2L] <- pmax(out$bands$simultaneous[, 2L], center + radius)
  }
  out$original <- original
  .np_conditional_lp_scopes(out, band, alpha)
}

# Apply the final whole-panel envelope after both CDF maxima are known.
# Marginal limits never inherit a maximum or its critical value.
.np_conditional_lp_scopes <- function(out, band, alpha) {
  if (band == "simultaneous") {
    out$bands <- out$bands["simultaneous"]
    return(out)
  }
  m <- length(out$center)
  scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
  if ("bonferroni" %in% scopes) {
    joint <- out$bands$simultaneous
    b <- out$bands$bonferroni
    out$bands$bonferroni <- cbind(lower = pmin(b[, 1L], joint[, 1L]),
                                  upper = pmax(b[, 2L], joint[, 2L]))
  }
  out$bands <- out$bands[scopes]
  tail <- ifelse(scopes == "bonferroni", alpha / m, alpha)
  order <- stats::quantile(seq_len(out$B), 1 - tail, type = 1L, names = FALSE)
  out$resolution <- data.frame(band = scopes, family.size = m, B = out$B,
                               tail = tail, order.index = order,
                               limited = (as.double(out$B) + 1) * tail < 1)
  out$resolution.limited <- any(out$resolution$limited)
  joint <- if (is.null(out$endpoint.construction))
    "studentized whole-grid bootstrap maximum" else out$endpoint.construction
  descriptions <- c(pointwise = "marginal absolute conditional-response errors",
                    simultaneous = joint,
                    bonferroni = paste("Bonferroni absolute errors enclosing the", joint))
  out$resolution$endpoint <- unname(descriptions[scopes])
  out$endpoint.construction <- if (band == "all")
    "conditional-response limits by scope" else out$resolution$endpoint
  if (band == "pointwise") {
    out$critical <- out$settings <- out$critical.units <- out$studentization <- NULL
  }
  out
}

.np_conditional_lp_response <- function(bws, x, y, ex, ey, cdf, pilot, B, alpha, band = "simultaneous",
                                        guarded = FALSE, calibration = "default") {
  B <- .np_plot_gaussian_integer(B, "conditional inference draws")
  if (B < 2L || !is.finite(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("invalid conditional-response draw count or tail probability", call. = FALSE)
  .np_conditional_runtime_admit(nrow(x), B)
  unique.x <- !duplicated(ex[[1L]])
  gx <- ex[[1L]][unique.x]
  gy <- unique(ey[[1L]])
  n <- nrow(x)
  m <- nrow(ex)
  hx <- .npcdhat_physical_bandwidth(bws, "x")
  hy <- .npcdhat_physical_bandwidth(bws, "y")
  # The slice construction uses the fitted predictor row, including any
  # target-specific constant substitution, in both main and convolved terms.
  # Keep the response check and the original two-maximum admission unchanged.
  .np_conditional_pairs_kernel_guard(bws, x, y, if (cdf) x else ex, if (cdf) y else ey,
    hx, hy, "LP response bootstrap", fitted.x = !cdf || guarded)
  if (isTRUE(calibration %in% c("response-sd","response-percentile"))) {
    result <- .np_conditional_lp_draw_intervals(bws,x,y,ex,ey,cdf,pilot,B,alpha,band,
      if (calibration == "response-sd") "sd" else "percentile")
    result$physical.bandwidth <- c(x=hx, y=hy)
    return(result)
  }
  # The task generator uses its existing 128-draw logical blocks. Training
  # donor probabilities are contracted 32 rows at a time, never held n by n.
  bytes <- 8 * (8 * as.double(n) * length(gx) + 8 * as.double(m) * B +
    5 * as.double(n) * B + 14 * n * min(128L, B) + 6 * n * min(32L, n) +
    8 * as.double(m) + 32 * n)
  if (cdf) bytes <- bytes + 8 * (6 * as.double(n) * length(gy) +
    3 * as.double(length(gx)) * length(gy) + m * as.double(min(B, 128L)))
  tiled <- guarded || bytes > 256 * 1024^2
  out <- if (tiled)
    .np_conditional_lp_tiled(bws, x, y, ex, ey, cdf, pilot, B, alpha, band, guarded)
  else .np_conditional_lp_tile(bws, x, y, ex, ey, cdf, pilot, B, alpha, band)
  out$grid <- data.frame(x = ex[[1L]], y = ey[[1L]])
  if (cdf && band %in% c("pointwise", "pmzsd")) {
    out$construction <- "lp-response"
    out$target <- "raw conditional CDF at the displayed coordinates"
  }
  out$law <- "conditional-pilot"
  out$correction <- "lp-response"
  out$physical.bandwidth <- c(x = hx, y = hy)
  out$pilot.bandwidth <- pilot
  out$alpha <- alpha
  if (!tiled) out$estimated.numerical.bytes <- bytes
  out
}
