# One clock for the entire request, including preparation and rendering.
# A nested operator advances time only. Its iteration count is local to
# that solve and must never replace completed sites or replications.
.np_iv_plot_progress <- function(errors, expr) {
  if (!.np_plot_progress_enabled()) return(force(expr))
  .np_plot_progress_run({
    context <- .np_plot_progress_runtime$context
    if (!is.null(context)) context$waiting <- .np_plot_progress_notify
    previous <- .np_progress_runtime$iv_hat
    on.exit(.np_progress_runtime$iv_hat <- previous, add = TRUE)
    .np_progress_runtime$iv_hat <- function(...) .np_plot_progress_notify()
    .np_plot_progress_notify(if (identical(errors, "asymptotic"))
      "IV standard errors" else "Preparing IV refits")
    force(expr)
  }, enabled = TRUE, label = "IV inference", defer = TRUE)
}

.np_iv_asymptotic_bands <- function(object, spec, supplied, graphics, output, slope.method = NULL) {
  if (!is.null(object[["iv.shape.display"]]))
    stop("IV asymptotic standard errors require an unrestricted fit", call. = FALSE)
  if (any(c("bootstrap", "interval", "B", "boot.control", "wild") %in% names(supplied)))
    stop("Bootstrap controls require bootstrap errors", call. = FALSE)
  for (key in intersect(names(supplied), c("band", "alpha", "center", "gaussian.draws")))
    if (length(supplied[[key]]) != 1L || anyNA(supplied[[key]]))
      stop(key, " must specify one value", call. = FALSE)
  req <- .np_plot_data_request(supplied)
  req$band <- if (is.null(supplied$band)) "pointwise" else
    match.arg(supplied$band, c("pointwise", "simultaneous", "bonferroni", "all"))
  req$center <- match.arg(req$center, c("estimate", "bias-corrected"))
  if (!is.numeric(req$alpha) || !is.finite(req$alpha) || req$alpha <= 0 || req$alpha >= 1)
    stop("alpha must lie strictly between zero and one", call. = FALSE)
  joint <- req$band %in% c("simultaneous", "all")
  if (!joint && "gaussian.draws" %in% names(supplied))
    stop("gaussian.draws requires simultaneous or all asymptotic bands", call. = FALSE)
  draws <- .np_iv_validate_integer(req$gaussian_draws, "gaussian.draws", 2L)
  s <- .np_iv_tuning(object, spec$family)
  if (!is.null(s[["selection"]])) .np_iv_ad_check_support(s$dots)
  finite <- !is.null(s[["finite"]])
  direct <- identical(spec$family,"npregivderiv") && !finite
  if (!direct && spec$gradients && is.null(spec$sites) && .np_iv_if_last_slope(s, object))
    stop("The stored IV slope and the selected level come from different Landweber updates", call.=FALSE)
  at <- spec$curve.args$x
  site <- spec$sites
  coordinate <- 1L
  partial <- as.integer(spec$gradients)
  marginal <- length(at)>512L && !joint && is.null(site) && !isTRUE(spec$evaluated) &&
    req$center=="estimate" && is.null(slope.method) && !anyDuplicated(at) &&
    (!is.null(s[["selection"]]) || direct || identical(s$method,"Landweber-Fridman")) &&
    is.null(s$grid$zeval) && is.null(s$grid$xeval) &&
    is.null(s$design$x) && NCOL(s$design$z)==1L
  tied <- if (!marginal && length(at) > 512L && !joint && is.null(site) &&
              !isTRUE(spec$evaluated) && req$center == "estimate" && is.null(slope.method))
    .np_iv_tied_plan(s, at, direct, spec$gradients)
  if (!is.null(tied) && !.np_iv_tied_compatible()) tied <- NULL
  if (finite) calc <- .np_iv_fd_scores(s) else if (!direct && !marginal && is.null(tied)) calc <- .np_iv_if_plot_prepare(s)
  contrast <- !is.null(spec[["contrast"]])
  conditional <- direct && !is.null(s[["conditional"]])
  difference <- identical(slope.method, "differentiated") && req$center == "estimate"
  if (conditional || difference) {
    corrected <- differentiated <- FALSE
    pilot <- NULL
    seed <- if ("random.seed" %in% names(supplied)) supplied[["random.seed"]] else 42L
    if (difference) {
      step <- .np_iv_difference_step(s,at,spec$gradients)
      req$slope_method <- slope.method
      req$supplied <- c(req$supplied,"slope.method")
    }
    if (conditional) profile <- .np_iv_display_sites(site,seq_along(at))
    panel <- function(i) {
      if (difference) {
        z <- at[i]
        rows <- calc(c(z-step,z+step), FALSE)
        return(list(value=.np_iv_difference(rows$value,step),
                    scores=.np_iv_difference(rows$scores,step)))
      }
      sites <- list(zeval=profile$zeval[i,,drop=FALSE],xeval=profile$xeval[i,,drop=FALSE])
      result <- .np_iv_x_plot_scores(s,sites,spec$gradients,spec$curve.args$y[i])
      if (!.np_iv_if_match(result$value,spec$curve.args$y[i]))
        stop("Conditional IV scores do not reproduce the displayed curve",call.=FALSE)
      result
    }
    grid <- .np_iv_grid_limits(at,length(s$response),panel,req$alpha,req$band,draws,seed)
    raw <- center <- list(value=grid$value)
    distinct <- grid$distinct
    lookup <- grid$lookup
    limits <- grid$limits
  } else if (contrast) {
    corrected <- differentiated <- FALSE
    pilot <- NULL
    seed <- if ("random.seed" %in% names(supplied)) supplied[["random.seed"]] else 42L
    # The deterministic case fan-out can advance the coordinator stream,
    # including a single-task panel without Gaussian simulation.
    grid <- .np_plot_structural_same_draws(
      .np_iv_effect_grid(spec, calc, length(s$response), req, draws, seed))
    raw <- center <- list(value=grid$value)
    distinct <- grid$distinct
    lookup <- grid$lookup
    limits <- grid$limits
    if (is.null(limits$settings$draws)) joint <- FALSE
  } else if (!is.null(tied)) {
    corrected <- differentiated <- FALSE
    pilot <- NULL
    grid <- .np_iv_tied_grid(s, tied, spec$curve.args$y, req, draws)
    raw <- center <- list(value = grid$value)
    limits <- grid$limits
    distinct <- grid$distinct
    lookup <- grid$lookup
  } else if (marginal) {
    corrected <- differentiated <- FALSE
    pilot <- NULL
    field <- if (!spec$gradients) "phi" else if (direct) "phi.prime" else "phi.deriv.1"
    target <- list(phi=object[["phi"]])
    if (spec$gradients) target[[field]] <- object[[field]]
    variance <- .np_iv_training_marginal(s,target,field,direct)
    ord <- order(as.data.frame(s$design$z)[[1L]])
    primal <- attr(variance,"primal")
    if (is.null(primal)) primal <- as.numeric(target[[field]])
    raw <- center <- list(value=primal[ord])
    if (!.np_iv_if_match(raw$value,spec$curve.args$y))
      stop("The influence calculation could not reproduce this displayed IV target",call.=FALSE)
    distinct <- rep(TRUE,length(at))
    lookup <- seq_along(at)
    process <- list(center=raw$value,rows=matrix(sqrt(variance[ord]),ncol=1L),residual=1)
    limits <- .np_plot_structural_gaussian(process,req$alpha,req$band,draws)
  } else if (length(at)>512L && req$center=="estimate" &&
             (is.null(slope.method) || .np_iv_mf_selected(s))) {
    if (identical(slope.method,"differentiated"))
      stop("Differentiated asymptotic IV slopes require a scalar bias-corrected simultaneous slope band",call.=FALSE)
    if (!is.null(slope.method)) {
      req$slope_method <- slope.method
      req$supplied <- c(req$supplied,"slope.method")
    }
    corrected <- differentiated <- FALSE
    pilot <- NULL
    seed <- if ("random.seed" %in% names(supplied)) supplied[["random.seed"]] else 42L
    training <- is.null(site) && !isTRUE(spec$evaluated)
    if (!is.null(site)) {
      points <- .np_iv_plot_columns(site$z,site$x)
      ord <- order(points[[site$variable]])
      points <- points[ord,,drop=FALSE]
      if (spec$gradients) partial <- site$partial
    } else if (training) {
      z <- as.data.frame(s$design$z)
      ord <- order(z[[1L]])
      points <- z[ord,,drop=FALSE]
    } else points <- as.data.frame(at)
    panel <- function(i) {
      if (direct) {
        local <- spec
        local$evaluated <- TRUE
        local$curve.args$x <- at[i]
        local$curve.args$y <- spec$curve.args$y[i]
        if (training) local$training.rows <- ord[i]
        result <- .np_iv_direct_plot_scores(s,local)
      } else {
        result <- calc(points[i,,drop=FALSE],partial,training=training,
                       training.rows=if (training) ord[i])
      }
      if (!.np_iv_if_match(result$value,spec$curve.args$y[i]))
        stop("The influence calculation could not reproduce this displayed IV target",call.=FALSE)
      result
    }
    grid <- .np_iv_grid_limits(at,length(s$response),panel,req$alpha,req$band,draws,seed)
    raw <- center <- list(value=grid$value)
    limits <- grid$limits
    distinct <- grid$distinct
    lookup <- grid$lookup
  } else {
    if (direct) {
      raw <- .np_iv_direct_plot_scores(s,spec)
    } else if (!is.null(site)) {
      points <- .np_iv_plot_columns(site$z,site$x)
      ord <- order(points[[site$variable]])
      points <- points[ord,,drop=FALSE]
      coordinate <- site$variable
      if (spec$gradients) partial <- site$partial
      raw <- calc(points, partial)
    } else if (isTRUE(spec$evaluated)) {
      points <- as.data.frame(at)
      raw <- calc(points, partial)
    } else {
      z <- as.data.frame(s$design$z)
      raw <- calc(z, partial, training = TRUE)
      ord <- order(z[[1L]])
      raw <- list(value = raw$value[ord], scores = raw$scores[ord,,drop = FALSE])
      points <- z[ord,,drop=FALSE]
    }
    if (!.np_iv_if_match(raw$value, spec$curve.args$y))
      stop("The influence calculation could not reproduce this displayed IV target", call. = FALSE)
    corrected <- identical(req$center, "bias-corrected")
    pilot <- NULL
    center <- raw
    differentiated <- identical(slope.method, "differentiated")
    if (differentiated && (!corrected || !spec$gradients || req$band != "simultaneous" ||
        NCOL(s$design$z) != 1L || !is.null(s$design$x)))
      stop("Differentiated asymptotic IV slopes require a scalar bias-corrected simultaneous slope band", call.=FALSE)
    if (!is.null(slope.method)) {
      req$slope_method <- slope.method
      req$supplied <- c(req$supplied, "slope.method")
    }
    if (corrected) {
      pilot <- list(z = .np_iv_plot_dictionary_spec(.np_iv_plot_columns(s$design$z, s$design$x), c(-.4,.4)),
                    w = .np_iv_plot_dictionary_spec(.np_iv_plot_columns(s$design$w, s$design$x), seq(-.72,.72,length.out=4L)))
      if (differentiated) {
        step <- .001 * pilot$z[[1L]]$scale
        if (any(at+step <= at-step)) stop("IV slope step cannot distinguish these sites", call.=FALSE)
        value <- calc(c(at-step,at+step),FALSE)
        i <- seq_along(at)
        center <- list(value=(value$value[i+length(i)]-value$value[i])/(2*step),
          scores=(value$scores[i+length(i),,drop=FALSE]-value$scores[i,,drop=FALSE])/(2*step))
        pilot$slope_step <- step
      }
      center <- .np_iv_if_correct(s, points, if (spec$gradients) coordinate else 0L, pilot, center, calc, object$phi)
    }
    # A duplicate coordinate contributes only once to the finite comparison
    # family if it has the same center and influence row.
    distinct <- !duplicated(at)
    lookup <- match(at, at[distinct])
    if (any(!distinct) && !isTRUE(all.equal(unname(center$scores),
        unname(center$scores[which(distinct)[lookup],,drop=FALSE]), tolerance=1e-10)))
      stop("The same IV plot coordinate has distinct case contributions", call. = FALSE)
    process <- list(center = center$value[distinct], rows = center$scores[distinct,,drop = FALSE],
                    residual = rep(1, length(s$response)))
    seed <- if ("random.seed" %in% names(supplied)) supplied[["random.seed"]] else 42L
    run <- function() .np_plot_structural_gaussian(process, req$alpha, req$band, draws)
    limits <- if (joint) .np_with_seed(seed, run()) else run()
  }
  saved <- .np_iv_saved_slice(spec)
  target <- saved$targets
  target$inference_id <- "iv_asymptotic"
  target$label <- if (spec$gradients) "Slope of the regularized IV fit" else "Regularized IV level"
  if (direct) target$label <- if (spec$gradients) "Regularized direct IV slope" else "Integrated regularized IV level"
  if (contrast) target$label <- saved$targets$label
  if (finite) target$label <- if (spec$gradients) "Direct IV first difference" else "Reconstructed IV level"
  if (conditional) target$label <- if (spec$gradients)
    "Conditional regularized IV slope" else "Conditional regularized IV level"
  if (difference) target$label <- "Differentiated regularized IV level"
  if (corrected) target$label <- paste("Moment-corrected", tolower(target$label))
  panel <- saved$panels[[1L]]
  panel$values <- .np_plot_data_values(raw$value, target$target_id,
    if (corrected) center$value else rep(NA_real_, length(at)), limits$se[lookup])
  panel$intervals <- .np_plot_data_intervals(lapply(limits$bands, function(x) x[lookup,,drop=FALSE]),
    target$target_id, req$alpha)
  defaults <- list(xlab = spec$variable, ylab = spec$curve.args$ylab, main = "")
  panel$display <- list(kind = "curve", columns = 1L, graphics_defaults = defaults,
    graphics = utils::modifyList(defaults, graphics[setdiff(names(graphics), "legend")]),
    legend = if ("legend" %in% names(graphics)) graphics$legend else TRUE,
    caption = .np_plot_saved_band_caption("asymptotic", req$band, NULL, "sub" %in% names(graphics)),
    overlay = if (spec$overlay) list(grid = data.frame(z = spec$overlay.x), value = spec$overlay.y),
    points_args = spec$overlay.args, rug = if (spec$rug) data.frame(z = spec$rug.x))
  if (contrast) {
    req$contrast <- saved$request$contrast
  }
  if (contrast || finite || !spec$continuous) {
    display <- .np_iv_effect_display(spec, graphics)
    if (!contrast && !finite) display <- .np_iv_factor_room(display, panel)
    display$caption <- panel$display$caption
    panel$display <- display
  }
  req$bootstrap <- req$interval <- req$B <- NULL
  req$gradients <- spec$gradients
  if (length(spec$conditioning)) req$conditioning <- spec$conditioning
  req$argument_origin <- list(version=1L, supplied=req$supplied)
  if (!joint) req$gaussian_draws <- NULL else req["random_seed"] <- list(seed)
  critical <- vapply(names(limits$bands), function(scope)
    switch(scope, pointwise = stats::qnorm(req$alpha/2, lower.tail=FALSE),
      bonferroni = stats::qnorm(req$alpha/(2*sum(distinct)), lower.tail=FALSE),
      simultaneous = limits$settings$critical), numeric(1))
  owner <- list(center = req$center, errors = "asymptotic", tuning = s$path,
    construction = "Complete-case covariance for the fitted regularized IV curve",
    target = if (direct) target$label else if (differentiated) "differentiated corrected level" else if (spec$gradients) "reported slope" else "level",
    sampling = "independent observations, fixed tuning and evaluation sites",
    pilot_coordinates = pilot, settings = limits$settings, sites = at,
    critical = critical)
  if (difference) {
    owner$target <- target$label
    owner$derivative_step <- step
  }
  if (contrast) {
    owner$target <- target$label
    owner$contrast <- spec$contrast
  }
  out <- .np_plot_data(spec$family, req, list(panel_1=panel), target, list(iv_asymptotic=owner))
  if (output != "data") plot(out)
  if (output == "plot") invisible(NULL) else out
}

.np_iv_if_plot_chunk <- function(task, s, shared, sites, gradient, training, left, training.rows=NULL) {
  previous <- options(npRmpi.autodispatch.context=TRUE)
  on.exit(options(previous),add=TRUE)
  .np_plot_with_local_compiled_eval({
    calculate <- if (is.null(s[["selection"]])) .np_iv_if_prepare(s, shared=shared) else .np_iv_ad_influence(s)
    rows <- seq.int(task$start, length.out=task$bsz)
    if (is.null(left)) {
      at <- as.data.frame(sites)[rows,,drop=FALSE]
      result <- calculate(at,gradient,training,training.rows=if(training) { if (is.null(training.rows)) rows else training.rows[rows] })
    } else result <- calculate(sites,gradient,training,left=left[rows,,drop=FALSE])
    cbind(result$value,result$scores)
  })
}

.np_iv_if_plot_prepare <- function(s) {
  prepared <- if (is.null(s[["selection"]])) .np_iv_if_prepare(s)
  shared <- attr(prepared,"shared")
  function(at, gradient, training=FALSE, left=NULL, training.rows=NULL) {
    m <- if (is.null(left)) NROW(at) else nrow(left)
    workers <- .npRmpi_bootstrap_worker_count(comm=1L)
    chunk <- max(1L, as.integer(ceiling(m/(workers+1L))))
    label <- "Evaluating IV case contributions"
    .npRmpi_bootstrap_fanout_enabled(n=length(s$response),B=m,chunk.size=chunk,what=label)
    tasks <- .npRmpi_bootstrap_chunk_tasks(m,chunk,with.seeds=FALSE)
    # The one-task scatter uses a random transport tag. These unseeded
    # score tasks are deterministic, including the final one-site panel.
    if (length(tasks)==1L) {
      rng <- .np_rng_scope_capture(uniform.only=TRUE)
      on.exit(.np_rng_scope_restore(rng),add=TRUE)
    }
    M <- .npRmpi_bootstrap_run_fanout(tasks,.np_iv_if_plot_chunk,
      ncol.out=1L+length(s$response),what=label,progress.label=label,
      profile.where="mpi.applyLB:iv-case-scores",s=s,shared=shared,sites=at,
      gradient=gradient,training=training,left=left,training.rows=training.rows,progress.unit="site")
    list(value=M[,1L],scores=M[,-1L,drop=FALSE])
  }
}
