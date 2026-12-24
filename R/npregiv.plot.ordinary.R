# Ordered pairs retain the complete changing local system. Use the
# selected path and one requested response action, without constructing
# case derivatives or unused output panels. Historical tuning objects
# follow their own estimator replay, including all original ridge rules.
.np_iv_ordinary_value <- function(s, at, gradient) {
  .np_iv_ad_local({
    if (!is.null(s[["selection"]])) {
      owner <- .np_iv_ad_build(s, actions.only = TRUE)
      sites <- data.frame(z = at)
      names(sites) <- names(owner$z)
      target <- .np_iv_ad_target(owner, sites, as.integer(gradient))
      path <- .np_iv_ad_selected(s, owner)
      value <- .np_iv_ad_evaluate(owner, path$inputs, path$states[[1L]]$u, target)
    } else {
      fit <- .np_iv_refit(s, s$family, args = list(zeval = at), call = sys.call())
      key <- if (!gradient) "phi.eval" else if (s$family == "npregivderiv")
        "phi.prime.eval" else "phi.deriv.eval.1"
      value <- fit[[key]]
    }
    if (length(value) != length(at) || any(!is.finite(value)))
      stop("The ordered IV refit failed to reproduce all requested sites", call. = FALSE)
    as.numeric(value)
  })
}

.np_iv_ordinary_chunk <- function(tuning, at, gradient, indices, first, offset) {
  out <- matrix(0, ncol(indices), length(at))
  for (j in seq_len(ncol(indices))) {
    .np_iv_hat_pulse()
    sample <- .np_iv_plot_subset(tuning, indices[,j])
    out[j,] <- tryCatch(.np_iv_ordinary_value(sample, at, gradient),
      error=function(e) stop(sprintf("IV resample %d: %s", offset+first+j-1L,
        conditionMessage(e)), call.=FALSE))
  }
  out
}

.np_iv_ordinary_match <- function(x, y) {
  length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) &&
    all(abs(x - y) <= 1e-12 * (1 + abs(y)))
}

# Bound local display storage separately from the fitted IV operator.
# Allow room for the sampler, replay seeds and task results, assembly
# and tail ranks, including the common IV bank and scratch reserves.
.np_iv_ordinary_span <- function(n, m, displayed, B, interval) {
  room <- 64 * 1024^2 / 8 - .np_iv_ad_bank_limit() - 8 * 32768 -
    64 * as.double(n) - 48 * as.double(displayed)
  # The refit owner attaches one replay state per task. For a
  # streamed panel allow even a singleton task for every draw.
  chunk <- min(16L, .np_wild_chunk_size(n, B))
  span <- if (6 * as.double(m) * B + 1024 * ceiling(B / chunk) <= room) B else
    floor(room / (6 * as.double(m) + 1024))
  if (span < B && interval != "normal-sd") {
    # Keep one bank in draw order and allow one extra full copy. The
    # local assembly budget includes a complete task stream per panel,
    # plus per-replicate ranks, sort buffers and maxima for calibration.
    left <- room - (2 * as.double(m) + 32) * B
    span <- floor(left / (6 * as.double(m) + 1024))
    if (span >= chunk) span <- chunk * floor(span / chunk)
  }
  if (span < 2)
    stop("IV bootstrap display exceeds its memory budget. Specify fewer sites or draws.",
         call. = FALSE)
  min(B, span)
}

# For wider grids keep all paired draws together. Quantiles, including
# simultaneous ranks, already visit columns. Standardize a bounded set
# of sites at a time and carry the joint maximum for every replicate.
.np_iv_ordinary_empirical <- function(values, mu, req, width) {
  m <- length(mu)
  B <- nrow(values)
  se <- vapply(seq_len(m), function(j) stats::sd(values[, j]), numeric(1))
  if (any(!is.finite(se)) || any(se <= 0))
    stop("structural bootstrap needs positive resampled variation", call. = FALSE)
  band <- req$band
  alpha <- req$alpha
  resolution <- NULL
  if (req$interval == "percentile") {
    ci <- compute.bootstrap.quantile.bounds(values, alpha, band)
    bands <- if (band == "all") ci else setNames(list(ci), band)
  } else {
    groups <- rep.int(1L, m)
    scopes <- if (band == "all") c("pointwise", "simultaneous", "bonferroni") else band
    state <- .np_bias_limits_prepare(groups, alpha, FALSE, B)
    for (first in seq.int(1L, m, by = width)) {
      j <- seq.int(first, min(m, first + width - 1L))
      pivots <- (t(values[, j, drop = FALSE]) - mu[j]) / se[j]
      state <- .np_bias_limits_update(state, abs(pivots), j)
    }
    lim <- .np_bias_limits_finish(state)$limits
    resolution <- .np_band_resolution(B, groups, alpha, rep.int(TRUE, m), scopes,
                                      signed = FALSE, simultaneous.index = NULL)
    bands <- lapply(.np_band_rank_invert(mu, se, lim[scopes]), function(x)
      cbind(lower = x[, 1L, 1L], upper = x[, 2L, 1L]))
  }
  list(center = mu, se = se, bands = bands, resolution = resolution)
}

.np_iv_ordinary_limits <- function(s, at, mu, gradient, req, span) {
  check <- .np_iv_ordinary_value(s, at, gradient)
  if (!.np_iv_ordinary_match(check, mu))
    stop("Frozen IV refit cannot reproduce the displayed curve", call. = FALSE)
  draw <- function(count, offset) {
    .np_plot_structural_refit_draws(length(s$response), length(at), count, "inid", 1L,
      .np_iv_ordinary_chunk, list(tuning = s, at = at, gradient = gradient, offset = offset),
      "Refitting ordered IV pairs")
  }
  if (span == req$B) {
    values <- draw(req$B, 0L)
    .np_plot_progress_notify("Constructing IV intervals")
    return(.np_plot_structural_boot_bounds(values, mu, req$band,
      if (req$interval == "sd") "symmetric-sd" else req$interval, req$alpha))
  }
  if (req$interval != "normal-sd") {
    values <- matrix(0, req$B, length(at))
    for (first in seq.int(1L, req$B, by = span)) {
      last <- min(req$B, first + span - 1L)
      values[first:last, ] <- draw(as.integer(last - first + 1L), as.integer(first - 1L))
    }
    .np_plot_progress_notify("Constructing IV intervals")
    # Six tiles fit in the panel allowance. A singleton column always
    # fits in the independently reserved replicate workspace.
    width <- max(1, floor(as.double(length(at)) * span / req$B))
    return(.np_iv_ordinary_empirical(values, mu, req, width))
  }
  # Only normal times SD needs no order statistics. Merge centered
  # finite-sample sums of squares in draw order without resampling.
  count <- 0L
  total <- avg <- numeric(length(at))
  while (count < req$B) {
    size <- min(span, req$B - count)
    if (size > 2 && req$B - count == size + 1) size <- size - 1
    x <- draw(as.integer(size), as.integer(count))
    if (!count) origin <- x[1L, ]
    x <- sweep(x, 2L, origin)
    local.mean <- colMeans(x)
    delta <- local.mean - avg
    total <- total + colSums(sweep(x, 2L, local.mean)^2) +
      delta^2 * count * size / (count + size)
    avg <- avg + delta * size / (count + size)
    count <- count + size
    x <- NULL
  }
  .np_plot_progress_notify("Constructing IV intervals")
  se <- sqrt(total / (count - 1))
  if (any(!is.finite(se)) || any(se <= 0))
    stop("structural bootstrap needs positive resampled variation", call. = FALSE)
  width <- stats::qnorm(req$alpha / 2, lower.tail = FALSE) * se
  list(se = se, bands = list(pointwise = cbind(lower = mu - width, upper = mu + width)))
}

.np_iv_ordinary_bands <- function(object, family, gradient, supplied, graphics,
                                  output, data.overlay, data.rug, neval, plot.vars, slope.method) {
  law <- supplied[["bootstrap"]]
  if (!identical(law,"inid"))
    stop('Ordinary continuous IV bands require explicit bootstrap="inid".', call.=FALSE)
  if (!is.null(object[["iv.shape.display"]]) || !is.null(object[["iv.conditioning"]]))
    stop("Ordinary IV bands require an unrestricted continuous fit", call.=FALSE)
  if ("gaussian.draws" %in% names(supplied) ||
      (!is.null(supplied[["boot.control"]]) && !identical(supplied$boot.control,np_boot_control())))
    stop("Ordinary IV bands require independent observations and default bootstrap controls",call.=FALSE)
  if (identical(slope.method,"differentiated"))
    stop("Ordinary IV uncertainty is available for the reported slope only",call.=FALSE)
  for (key in intersect(c("interval","band","alpha","B"),names(supplied)))
    if (length(supplied[[key]])!=1L || anyNA(supplied[[key]]) ||
        !is.null(dim(supplied[[key]])) || is.object(supplied[[key]]))
      stop(key," must specify one value",call.=FALSE)
  req <- .np_plot_data_request(supplied)
  req$gaussian_draws <- NULL
  req$gradients <- gradient <- npValidateScalarLogical(gradient,"gradients")
  req$B <- .np_iv_validate_integer(req$B,"B",2L)
  if (!is.numeric(req$alpha) || !is.finite(req$alpha) || req$alpha<=0 || req$alpha>=1)
    stop("alpha must lie strictly between zero and one",call.=FALSE)
  req$band <- if (is.null(supplied$band)) "pointwise" else
    match.arg(supplied$band,c("pointwise","simultaneous","bonferroni","all"))
  req$interval <- if (is.null(supplied$interval)) "sd" else
    match.arg(supplied$interval,c("sd","normal-sd","percentile"))
  if (req$interval=="normal-sd" && req$band!="pointwise")
    stop("normal-SD bootstrap requires a pointwise scope",call.=FALSE)
  if (!is.null(slope.method)) {
    req$slope_method <- slope.method
    req$supplied <- c(req$supplied,"slope.method")
  }
  req$argument_origin <- list(version=1L,supplied=req$supplied)
  seed <- if ("random.seed" %in% names(supplied)) supplied[["random.seed"]] else 42L
  if (!is.null(seed)) seed <- .np_iv_validate_integer(seed,"random.seed",0L)
  req["random_seed"] <- list(seed)
  s <- .np_iv_tuning(object,family)
  scalar <- function(z) NCOL(z)==1L && is.numeric(as.data.frame(z)[[1L]])
  if (!scalar(s$design$z) || !scalar(s$design$w) || !is.null(s$design$x) ||
      !is.null(s[["strata"]]) || !is.null(s[["conditional"]]) || !is.null(s[["finite"]]))
    stop("Ordinary IV bands require scalar continuous Z and W without exogenous predictors",call.=FALSE)
  direct <- identical(family,"npregivderiv")
  if (!is.null(s$controls$starting.values))
    stop("This IV band is unavailable for a supplied starting curve",call.=FALSE)
  if (!direct && gradient && .np_iv_if_last_slope(s,object))
    stop("The stored IV slope and the selected level come from different updates",call.=FALSE)
  spec <- if (direct) .np_iv_direct_band_spec(object,gradient,data.overlay,data.rug,graphics,neval) else
    .np_iv_plot_spec(object,family,gradient,data.overlay,data.rug,graphics,plot.vars,neval,keep.sites=TRUE)
  x <- as.numeric(spec$curve.args$x)
  values <- as.numeric(spec$curve.args$y)
  unique <- !duplicated(x)
  at <- x[unique]
  idx <- match(x,at)
  mu <- values[unique]
  if (!length(at) || any(!is.finite(at)) || !.np_iv_ordinary_match(mu[idx],values))
    stop("Repeated IV sites need identical fitted targets",call.=FALSE)
  n <- length(s$response)
  m <- length(at)
  span <- .np_iv_ordinary_span(n, m, length(x), req$B, req$interval)
  limits <- .np_with_seed(seed, .np_iv_ordinary_limits(s, at, mu, gradient, req, span))
  scopes <- names(limits$bands)
  if (req$interval=="sd") .np_band_resolution_warn(limits$resolution)
  if (req$interval=="percentile") {
    minimum <- ceiling(2*ifelse(scopes=="pointwise",1L,m)/req$alpha-1)
    limits$resolution <- data.frame(band=scopes,B=req$B,m=m,alpha=req$alpha,
      minimum_recommended=minimum,resolution_limited=req$B<minimum,computed=TRUE,
      calibration=ifelse(scopes=="simultaneous","joint bootstrap ranks","type 7 quantiles"))
  }
  saved <- .np_iv_saved_slice(spec)
  target <- saved$targets
  target$inference_id <- "iv_ordinary"
  target$label <- if (direct) {
    if (gradient) "Regularized direct IV slope" else "Integrated regularized IV level"
  } else if (gradient) "Slope of the regularized IV fit" else "Regularized IV level"
  panel <- saved$panels[[1L]]
  panel$values <- .np_plot_data_values(values,target$target_id,rep(NA_real_,length(x)),limits$se[idx])
  panel$intervals <- .np_plot_data_intervals(lapply(limits$bands,function(v) v[idx,,drop=FALSE]),
    target$target_id,req$alpha)
  defaults <- list(xlab=spec$variable,ylab=spec$curve.args$ylab,main="")
  panel$display <- list(kind="curve",columns=1L,graphics_defaults=defaults,
    graphics=utils::modifyList(defaults,graphics[setdiff(names(graphics),"legend")]),
    legend=if ("legend" %in% names(graphics)) graphics$legend else TRUE,
    caption=.np_iv_ordinary_caption(req,graphics),
    overlay=if (spec$overlay) list(grid=data.frame(z=spec$overlay.x),value=spec$overlay.y),
    points_args=spec$overlay.args,rug=if (spec$rug) data.frame(z=spec$rug.x))
  if (length(spec$conditioning)) req$conditioning <- spec$conditioning
  description <- "Ordered independent complete-case refits"
  component <- function(scope) list(interval=req$interval,calibration=switch(req$interval,
    sd="empirical absolute standardized deviations",
    "normal-sd"="normal critical value times bootstrap SD",
    percentile=if (scope=="simultaneous") "simultaneous bootstrap ranks" else "bootstrap quantiles"),
    resolution=if (!is.null(limits$resolution))
      limits$resolution[limits$resolution$band==scope,,drop=FALSE])
  owner <- list(experimental=TRUE,errors="bootstrap",center="estimate",target=target$label,
    construction=description,reference_law=description,resampling_law=law,law_source="explicit",
    conditioning="Independent cases with fixed bandwidths, regularization path and display sites",
    draws=req$B,sites=at,calibration=req$interval,resolution=limits$resolution,
    components=stats::setNames(lapply(scopes,component),scopes))
  out <- .np_plot_data(family,req,list(panel_1=panel),target,list(iv_ordinary=owner))
  if (output!="data") plot(out)
  if (output=="plot") invisible(NULL) else out
}

# A subtitle suppresses annotation, but a replayed legend still needs the
# calibration. None of these estimated curves uses a corrected center.
.np_iv_ordinary_caption <- function(req, graphics) {
  caption <- list(band=req$band, construction=paste0("iv-pairs-",req$interval))
  if ("sub" %in% names(graphics)) caption$suppressed <- TRUE
  caption
}
