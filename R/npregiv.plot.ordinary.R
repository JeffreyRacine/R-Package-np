# Ordered pairs retain the complete changing local system. Use the
# selected path and one requested response action, without constructing
# case derivatives or unused output panels. Historical tuning objects
# follow their own estimator replay, including all original ridge rules.
.np_iv_ordinary_value <- function(s, at, gradient, sites = NULL, step = NULL) {
  if (!is.null(step)) {
    value <- .np_iv_ordinary_value(s, c(at - step, at + step), FALSE)
    return(.np_iv_difference(value, step))
  }
  .np_iv_ad_local({
    if (!is.null(s[["conditional"]])) {
      value <- .np_iv_x_plot(s,sites,gradient)
    } else if (!is.null(s[["selection"]])) {
      owner <- .np_iv_ad_build(s, actions.only = TRUE)
      points <- if (is.null(sites)) data.frame(z = at) else
        .np_iv_plot_columns(sites$zeval,sites$xeval)
      names(points) <- names(owner$z)
      order <- if (!gradient) 0L else if (is.null(sites)) 1L else sites$partial
      target <- .np_iv_ad_target(owner, points, order)
      path <- .np_iv_ad_selected(s, owner)
      value <- .np_iv_ad_evaluate(owner, path$inputs, path$states[[1L]]$u, target)
    } else {
      args <- if (is.null(sites)) list(zeval=at) else sites[c("zeval","xeval")]
      fit <- .np_iv_refit(s, s$family, args = args, call = sys.call())
      key <- if (!gradient) "phi.eval" else if (s$family == "npregivderiv")
        "phi.prime.eval" else "phi.deriv.eval.1"
      value <- fit[[key]]
      if (is.matrix(value) && !is.null(sites) && gradient) value <- value[,sites$partial]
    }
    if (length(value) != length(at) || any(!is.finite(value)))
      stop("The ordered IV refit failed to reproduce all requested sites", call. = FALSE)
    as.numeric(value)
  })
}

.np_iv_ordinary_chunk <- function(tuning, at, gradient, indices, first, offset, sites = NULL, step = NULL) {
  if (tuning$family == "npregivderiv" && is.null(sites) && !is.null(tuning[["selection"]]))
    return(.np_iv_plot_resample_chunk(tuning,at,gradient,NULL,indices,first+offset))
  out <- matrix(0, ncol(indices), length(at))
  for (j in seq_len(ncol(indices))) {
    .np_iv_hat_pulse()
    sample <- .np_iv_plot_subset(tuning, indices[,j])
    out[j,] <- tryCatch(.np_iv_ordinary_value(sample, at, gradient, sites, step),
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
.np_iv_ordinary_span <- function(n, m, displayed, B, interval, band=NULL, alpha=NULL) {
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
  if (span < 2 && interval == "sd" && identical(band, "pointwise") &&
      length(alpha)==1L && room > 32*as.double(B)) {
    # A type-one marginal order is unchanged by division by a common
    # positive SD. Keep the shorter tail, including its boundary. Ask
    # quantile for the rank so its endpoint and rounding rules agree.
    rank <- as.integer(stats::quantile(seq_len(B), 1-alpha, type=1L, names=FALSE))
    upper <- B-rank+1L
    keep <- min(rank,upper)
    left <- room-32*as.double(B)-2*as.double(m)*keep
    span <- floor(left/(6*as.double(m)+1024))
    if (span >= chunk) span <- chunk*floor(span/chunk)
    if (span >= 2) {
      span <- min(B-1,span)
      if (span >= 2)
        return(structure(span, retained=keep, direction=if (upper<=rank) 1 else -1))
    }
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

.np_iv_ordinary_limits <- function(s, at, mu, gradient, req, span, sites, step, block) {
  check <- if (!is.null(step)) mu else .np_iv_ordinary_value(s, at, gradient, sites)
  if (!.np_iv_ordinary_match(check, mu))
    stop("Frozen IV refit cannot reproduce the displayed curve", call. = FALSE)
  draw <- function(count, offset) {
    .np_plot_structural_refit_draws(length(s$response), length(at), count, req$bootstrap, block,
      .np_iv_ordinary_chunk, list(tuning = s, at = at, gradient = gradient, offset = offset,
        sites = sites, step = step),
      "Refitting ordered IV pairs")
  }
  if (span == req$B) {
    values <- draw(req$B, 0L)
    .np_plot_progress_notify("Constructing IV intervals")
    return(.np_plot_structural_boot_bounds(values, mu, req$band,
      if (req$interval == "sd") "symmetric-sd" else req$interval, req$alpha))
  }
  keep <- attr(span,"retained",exact=TRUE)
  if (!is.null(keep)) {
    direction <- attr(span,"direction",exact=TRUE)
    span <- as.integer(span)
    tails <- vector("list",length(at))
    boundary <- rep(-Inf,length(at))
  }
  if (req$interval != "normal-sd" && is.null(keep)) {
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
  # Both the normal multiple and the marginal empirical interval
  # admit one pass in draw order. Keep the actual ranked distances
  # for the latter and merge centered sums of squares for both.
  count <- 0L
  total <- avg <- numeric(length(at))
  while (count < req$B) {
    size <- min(span, req$B - count)
    if (size > 2 && req$B - count == size + 1) size <- size - 1
    x <- draw(as.integer(size), as.integer(count))
    if (!is.null(keep)) {
      for (j in seq_along(mu)) {
        values <- direction*abs(x[,j]-mu[j])
        if (any(!is.finite(values)))
          stop("Nonfinite IV bootstrap deviation",call.=FALSE)
        if (max(values)<=boundary[j]) next
        v <- c(tails[[j]],values)
        start <- length(v)-keep+1L
        tails[[j]] <- if (start>1L)
          sort.int(v,partial=start)[start:length(v)] else v
        if (start>=1L) boundary[j] <- min(tails[[j]])
      }
    }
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
  if (!is.null(keep)) {
    if (any(lengths(tails)!=keep)) stop("Incomplete IV bootstrap ranks",call.=FALSE)
    critical <- direction*boundary/se
    lim <- list(pointwise=array(c(-critical,critical),c(length(mu),2L,1L)))
    bands <- lapply(.np_band_rank_invert(mu,se,lim),function(x)
      cbind(lower=x[,1L,1L],upper=x[,2L,1L]))
    resolution <- .np_band_resolution(req$B,rep.int(1L,length(mu)),req$alpha,
      rep.int(TRUE,length(mu)),"pointwise",signed=FALSE,simultaneous.index=NULL)
    return(list(center=mu,se=se,bands=bands,resolution=resolution))
  }
  width <- stats::qnorm(req$alpha / 2, lower.tail = FALSE) * se
  list(se = se, bands = list(pointwise = cbind(lower = mu - width, upper = mu + width)))
}

.np_iv_ordinary_bands <- function(object, family, gradient, supplied, graphics,
                                  output, data.overlay, data.rug, neval, plot.vars, slope.method, spec = NULL) {
  law <- .np_iv_bootstrap_law(supplied)
  if (!any(vapply(c("inid","fixed","geom"),identical,logical(1L),law)))
    stop('For an explicit bootstrap law, choose bootstrap="inid", "fixed" or "geom".',call.=FALSE)
  if (!is.null(object[["iv.shape.display"]]))
    stop("Ordinary IV bands require an unrestricted fit",call.=FALSE)
  ctrl <- supplied[["boot.control"]]
  if (is.null(ctrl)) ctrl <- np_boot_control()
  if ("gaussian.draws" %in% names(supplied) ||
      !inherits(ctrl, "np_boot_control") ||
      !identical(ctrl, np_boot_control(blocklen=if (law!="inid") ctrl[["blocklen"]])))
    stop("Incompatible controls for IV pairs resampling",call.=FALSE)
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
  direct <- identical(family,"npregivderiv")
  conditional <- !is.null(s[["conditional"]])
  n <- length(s$response)
  req$bootstrap <- law
  block <- 1L
  if (law!="inid") {
    block <- if (is.null(ctrl$blocklen)) as.integer(ceiling(n^(1/3))) else
      .np_iv_validate_integer(ctrl$blocklen,"blocklen",1L,n)
    if (law=="fixed" && block==n)
      stop("A full-length IV block only rotates the observations",call.=FALSE)
    req$block_length <- block
  }
  if (!is.null(s$controls$starting.values))
    stop("This IV band is unavailable for a supplied starting curve",call.=FALSE)
  if (!direct && gradient && .np_iv_if_last_slope(s,object))
    stop("The stored IV slope and the selected level come from different updates",call.=FALSE)
  if (is.null(spec)) spec <- if (direct && !conditional) .np_iv_direct_band_spec(object,gradient,data.overlay,data.rug,graphics,neval) else
    .np_iv_plot_spec(object,family,gradient,data.overlay,data.rug,graphics,plot.vars,neval,keep.sites=TRUE)
  x <- spec$curve.args$x
  if (is.numeric(x)) x <- as.numeric(x)
  values <- as.numeric(spec$curve.args$y)
  unique <- !duplicated(x)
  at <- x[unique]
  idx <- match(x,at)
  sites <- .np_iv_display_sites(spec$sites,which(unique))
  step <- NULL
  if (identical(slope.method,"differentiated")) {
    step <- .np_iv_difference_step(s,at,gradient)
    sites <- NULL
    values <- .np_iv_ordinary_value(s,at,TRUE,step=step)[idx]
  }
  mu <- values[unique]
  if (!length(at) || any(!is.finite(at)) || !.np_iv_ordinary_match(mu[idx],values))
    stop("Repeated IV sites need identical fitted targets",call.=FALSE)
  m <- length(at)
  span <- .np_iv_ordinary_span(n, m, length(x), req$B, req$interval, req$band, req$alpha)
  limits <- .np_with_seed(seed, .np_iv_ordinary_limits(s, at, mu, gradient, req, span, sites, step, block))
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
  if (conditional) target$label <- if (gradient)
    "Conditional regularized IV slope" else "Conditional regularized IV level"
  if (!is.null(step)) target$label <- "Differentiated regularized IV level"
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
  if (!spec$continuous) {
    display <- .np_iv_effect_display(spec, graphics)
    display <- .np_iv_factor_room(display, panel)
    display$caption <- panel$display$caption
    panel$display <- display
  }
  description <- switch(law, inid="Ordered independent complete-case refits",
    fixed="Fixed-length chronological block refits", geom="Geometric-length chronological block refits")
  component <- function(scope) list(interval=req$interval,calibration=switch(req$interval,
    sd="empirical absolute standardized deviations",
    "normal-sd"="normal critical value times bootstrap SD",
    percentile=if (scope=="simultaneous") "simultaneous bootstrap ranks" else "bootstrap quantiles"),
    resolution=if (!is.null(limits$resolution))
      limits$resolution[limits$resolution$band==scope,,drop=FALSE])
  owner <- list(experimental=TRUE,errors="bootstrap",center="estimate",target=target$label,
    construction=description,reference_law=description,resampling_law=law,law_source="explicit",
    conditioning="Bandwidths, regularization path and display sites held fixed",
    draws=req$B,sites=at,calibration=req$interval,resolution=limits$resolution,
    components=stats::setNames(lapply(scopes,component),scopes))
  if (!is.null(step)) owner$derivative_step <- step
  if (law!="inid") owner$block_length <- block
  out <- .np_plot_data(family,req,list(panel_1=panel),target,list(iv_ordinary=owner))
  if (output!="data") plot(out)
  if (output=="plot") invisible(NULL) else out
}

# A subtitle suppresses annotation, but a replayed legend still needs the
# calibration. None of these estimated curves uses a corrected center.
.np_iv_ordinary_caption <- function(req, graphics) {
  caption <- list(band=req$band, construction=paste0("iv-pairs-",req$interval))
  if (identical(req$bootstrap,"fixed") || identical(req$bootstrap,"geom"))
    caption$construction <- paste0("iv-",req$bootstrap,"-",req$interval)
  if ("sub" %in% names(graphics)) caption$suppressed <- TRUE
  caption
}
