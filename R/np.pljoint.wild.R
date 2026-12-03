# The training and evaluation operators include the estimated slope. All
# preparations are local to a single request for fixed-tuning uncertainty.
.np_pljoint_hc3_training <- function(fit, map, width, cache = FALSE) {
  d <- fit$bws$training
  n <- length(d$y)
  hat <- if (cache && !.np_plot_wild_operator_exceeds_budget(n, n)) matrix(0, n, n)
  leverage <- fitted <- numeric(n)
  for (rows in .np_pljoint_blocks(n, width)) {
    h <- .np_pljoint_mean_rows(fit, map, d$x, d$z, rows, TRUE)
    leverage[rows] <- h[cbind(seq_along(rows), rows)]
    fitted[rows] <- drop(h %*% d$y)
    if (!is.null(hat)) hat[rows, ] <- h
  }
  complement <- 1 - leverage
  if (any(!is.finite(complement)) || any(abs(complement) <= sqrt(.Machine$double.eps)))
    stop("HC3 requires finite training weights and leverage distinct from one", call. = FALSE)
  list(hat = hat, complement = complement, residual = (d$y - fitted) / complement)
}

.np_pljoint_wild_setup <- function(fit) {
  .np_shape_guard(fit)
  .np_pljoint_tuning_provenance(fit$bws)
  d <- fit$bws$training
  n <- length(d$y)
  width <- .np_plot_wild_hat_block_rows(n, n)
  if (isTRUE(fit$diagnostics$saturated) || fit$diagnostics$rank.without.ridge < length(fit$coef) ||
      fit$diagnostics$identification.ratio <= sqrt(.Machine$double.eps))
    stop("joint inference requires identified slopes and residual information", call. = FALSE)
  map <- fit$inference$map
  if (is.null(map)) map <- .np_pljoint_coef_map(fit, width)
  train <- .np_pljoint_hc3_training(fit, map, width, cache = TRUE)
  c(train, list(map = map, fit = fit, x = scale(toMatrix(d$x), scale = FALSE)))
}

.np_pljoint_wild_training_draw <- function(state, disturbance) {
  if (!is.null(state$hat)) return(state$hat %*% disturbance)
  d <- state$fit$bws$training
  slope <- state$map %*% disturbance
  linear <- state$x %*% slope
  centered <- scale(disturbance, center = TRUE, scale = FALSE)
  smooth <- .np_pljoint_hat_apply_rows(state$fit$bws$smoother, d$z, d$z,
                                       seq_along(d$y), TRUE, centered - linear)
  sweep(smooth + linear, 2L, attr(centered, "scaled:center"), "+")
}

.np_pljoint_wild_interval <- function(state, ex, ez, t0, B, wild, band, alpha,
                                      label, coefficients = FALSE, boxes = FALSE) {
  n <- length(state$residual)
  m <- length(t0)
  supported <- which(is.finite(t0))
  if (length(supported) < m) {
    # Point prediction already publishes the reason for undefined rows. Keep
    # their positions, and calibrate the family on the displayed finite rows.
    limits <- matrix(NA_real_, m, 2L)
    result <- list(boot.err = cbind(limits, center = t0), se = rep(NA_real_, m),
                   draws = if (boxes) matrix(NA_real_, B, m))
    if (band == "all") result$boot.all.err <- list(pointwise = limits, simultaneous = limits, bonferroni = limits)
    if (length(supported)) {
      part <- .np_pljoint_wild_interval(state, ex[supported, , drop = FALSE],
        ez[supported, , drop = FALSE], t0[supported], B, wild, band, alpha, label, boxes = boxes)
      result$boot.err[supported, ] <- part$boot.err
      result$resolution <- part$resolution
      result$se[supported] <- part$se
      for (name in names(part$boot.all.err)) result$boot.all.err[[name]][supported, ] <- part$boot.all.err[[name]]
      if (boxes) result$draws[, supported] <- part$draws
    }
    return(result)
  }
  width <- .np_plot_wild_hat_block_rows(n, m)
  blocks <- .np_pljoint_blocks(m, width)
  operator <- function(rows) {
    if (coefficients) return(state$map[rows, , drop = FALSE])
    .np_pljoint_mean_rows(state$fit, state$map, ex, ez, rows, FALSE)
  }
  cached <- if (!.np_plot_wild_operator_exceeds_budget(n, m)) lapply(blocks, operator)
  rows.for <- function(i) if (is.null(cached)) operator(blocks[[i]]) else cached[[i]]
  se <- numeric(m)
  for (i in seq_along(blocks)) se[blocks[[i]]] <- sqrt(drop(rows.for(i)^2 %*% state$residual^2))
  if (any(!is.finite(se)) || any(se <= 0))
    stop("joint wild bootstrap requires finite positive standard errors throughout the requested grid", call. = FALSE)
  draw <- if (identical(wild, "mammen")) .np_mammen_draws else .np_rademacher_draws
  student <- band != "pmzsd"
  value <- if (boxes) matrix(0, B, m)
  point.pivots <- student && band != "simultaneous"
  pivot <- if (point.pivots) matrix(0, B, m)
  maximum <- if (band %in% c("simultaneous", "all")) numeric(B)
  if (!student) {
    average <- numeric(m)
    sum.squares <- numeric(m)
  }
  chunk <- .np_wild_chunk_size(5 * as.double(n), B)
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = label)
  on.exit(.np_plot_progress_end(progress))
  for (j in seq.int(1L, B, by = chunk)) {
    idx <- j:min(B, j + chunk - 1L)
    disturbance <- state$residual * draw(n, length(idx))
    if (student) {
      response <- .np_pljoint_wild_training_draw(state, disturbance)
      scale2 <- ((disturbance - response) / state$complement)^2
    }
    for (i in seq_along(blocks)) {
      at <- blocks[[i]]
      h <- rows.for(i)
      delta <- h %*% disturbance
      if (!is.null(value)) value[idx, at] <- t(delta)
      if (student) {
        sd <- sqrt((h*h) %*% scale2)
        if (any(!is.finite(sd)) || any(sd <= 0))
          stop("a joint wild bootstrap draw has undefined studentization", call. = FALSE)
        statistic <- abs(delta / sd)
        if (point.pivots) pivot[idx, at] <- t(statistic)
        if (!is.null(maximum))
          maximum[idx] <- pmax(maximum[idx], apply(statistic, 2L, max))
      } else {
        # Combine the centred sums of squares of consecutive draw blocks.
        block.mean <- rowMeans(delta)
        shift <- block.mean - average[at]
        count <- tail(idx, 1L)
        sum.squares[at] <- sum.squares[at] + rowSums((delta - block.mean)^2) +
          shift^2 * (j-1L) * length(idx) / count
        average[at] <- average[at] + shift * length(idx) / count
      }
    }
    progress <- .np_plot_progress_tick(progress, done = tail(idx, 1L))
  }
  half <- function(x) cbind(x, x, deparse.level = 0L)
  many <- resolution <- NULL
  if (!student) {
    interval <- half(qnorm(1-alpha/2) * sqrt(sum.squares / (B-1L)))
  } else {
    quant <- function(x, p) unname(quantile(x, p, type = 1L))
    scopes <- if (band == "all") c("pointwise","simultaneous","bonferroni") else band
    resolution <- .np_band_resolution(B, rep(label, m), alpha, rep(TRUE, m), scopes)
    many <- lapply(setNames(scopes, scopes), function(s) {
      critical <- if (s == "simultaneous") quant(maximum, 1-alpha) else
        apply(pivot, 2L, quant, p = 1-alpha / if (s == "bonferroni") m else 1)
      half(se * critical)
    })
    interval <- many[[1L]]
    if (band != "all") many <- NULL
  }
  .np_band_resolution_warn(resolution)
  list(boot.err = cbind(interval, center = t0), boot.all.err = many, se = se, resolution = resolution,
       draws = if (boxes) sweep(value, 2L, t0, "+"))
}

compute.bootstrap.errors.pljointbandwidth <- function(..., bws, exdat, ezdat, t0.override,
    slice.index, progress.target = NULL, plot.errors.boot.num, plot.errors.boot.wild,
    plot.errors.type, plot.errors.alpha) {
  state <- attr(bws, "np.plot.joint.wild", exact = TRUE)
  if (is.null(state)) stop("joint bootstrap requires a prepared fixed-tuning fit")
  on.x <- slice.index <= bws$xndim
  index <- if (on.x) slice.index else slice.index - bws$xndim
  data <- if (on.x) exdat else ezdat
  info <- if (on.x) bws$xdati else bws$zdati
  boxes <- index > 0L && (info$iuno[index] || info$iord[index])
  label <- .np_plot_bootstrap_stage_label("Plot bootstrap", target_label = progress.target)
  result <- .np_pljoint_wild_interval(state, exdat, ezdat, t0.override, plot.errors.boot.num,
              plot.errors.boot.wild, plot.errors.type, plot.errors.alpha, label, boxes = boxes)
  if (boxes) result$bxp <- .np_plot_boot_factor_boxplots(result$draws, info, index,
                                           plot.errors.boot.num, eval.values = data[[index]])
  result$draws <- NULL
  result
}
