# Use the normal IV reader for stored curves. A categorical first difference
# carries its actual endpoint labels, including the first ordered edge.
.np_iv_saved_slice <- function(spec) {
  out <- .np_plot_data_from_iv(spec, spec$variable)
  if (isTRUE(spec[["exogenous"]])) out$panels[[1L]]$variables$role <- "X"
  if (!is.null(spec[["contrast"]])) {
    out$targets$quantity <- "contrast"
    out$targets$label <- "First difference of the regularized IV fit"
    out$targets$order <- NA_integer_
    out$request$contrast <- if (is.ordered(spec$curve.args$x)) "adjacent" else "reference"
  }
  out
}

.np_iv_effect_display <- function(spec, graphics) {
  defaults <- list(xlab=spec$variable, ylab=spec$curve.args$ylab, main="")
  style <- utils::modifyList(defaults, graphics[setdiff(names(graphics), "legend")])
  if (!"zlab" %in% names(graphics)) style$zlab <- style$xlab
  if (!"zlim" %in% names(graphics)) style$zlim <- style$xlim
  list(kind="curve", columns=1L, iv_factor_levels=TRUE, graphics=style, contrast=spec$contrast,
       graphics_defaults=defaults, legend=if ("legend" %in% names(graphics)) graphics$legend else TRUE)
}

# The bottom ordered level repeats the first edge. The nominal reference is
# an exact zero. Neither row adds a comparison to the simultaneous family.
.np_iv_effect_family <- function(spec) {
  at <- spec$curve.args$x
  if (anyNA(at) || !identical(as.integer(at), seq_along(levels(at))))
    stop("IV contrast grids must preserve the fitted ordering of the levels", call.=FALSE)
  index <- seq_along(at)[-1L]
  if (!length(index))
    stop("An IV comparison family requires two observed levels", call.=FALSE)
  sites <- spec$sites
  points <- .np_iv_plot_columns(sites$z, sites$x)
  i <- order(points[[sites$variable]])[index]
  list(points=points[i,,drop=FALSE], partial=sites$partial,
       index=index, repeat.first=is.ordered(at))
}

.np_iv_effect_expand <- function(result, family) {
  first <- if (family$repeat.first) 1L else 0L
  result$se <- c(first*result$se[1L], result$se)
  result$bands <- lapply(result$bands, function(b) rbind(first*b[1L,,drop=FALSE], b))
  result
}

.np_iv_effect_grid <- function(spec, calc, n, req, draws, seed) {
  family <- .np_iv_effect_family(spec)
  at <- spec$curve.args$x
  panel <- function(i) {
    ans <- calc(family$points[i,,drop=FALSE], family$partial)
    if (!.np_iv_if_match(ans$value, spec$curve.args$y[family$index[i]]))
      stop("The case scores could not reproduce the plotted IV contrast", call.=FALSE)
    ans
  }
  if (length(family$index)==1L) {
    # All scopes reduce to the marginal interval for a single comparison.
    grid <- .np_iv_grid_limits(at[-1L], n, panel, req$alpha, "pointwise", draws, seed)
    scopes <- if (req$band=="all") c("pointwise","simultaneous","bonferroni") else req$band
    grid$limits$bands <- setNames(rep(grid$limits$bands,length(scopes)),scopes)
    grid$limits$settings$critical <- stats::qnorm(req$alpha/2,lower.tail=FALSE)
  } else {
    grid <- .np_iv_grid_limits(at[-1L], n, panel, req$alpha, req$band, draws, seed)
  }
  grid$limits <- .np_iv_effect_expand(grid$limits,family)
  grid$distinct <- c(FALSE, grid$distinct)
  grid$lookup <- seq_along(at)
  grid$value <- c(if (family$repeat.first) grid$value[1L] else 0, grid$value)
  if (!.np_iv_if_match(grid$value,spec$curve.args$y))
    stop("Inconsistent IV first difference at the reference level",call.=FALSE)
  grid
}

.np_iv_effect_score_owner <- function(s) .np_iv_if_plot_prepare(s)

.np_iv_effect_wild <- function(s, family, center, request) {
  .np_iv_ad_check_support(s$dots)
  n <- length(s$response)
  calc <- if (!is.null(s[["finite"]])) .np_iv_fd_scores(s) else .np_iv_effect_score_owner(s)
  draws <- matrix(0,request$B,length(center))
  initial <- .np_rng_scope_capture()
  for (i in .np_iv_chunks(seq_along(center),512L)) {
    item <- calc(family$points[i,,drop=FALSE],family$partial)
    if (!.np_iv_if_match(item$value,center[i]))
      stop("The case scores could not reproduce the plotted IV difference",call.=FALSE)
    # Identical observation multipliers in every site panel.
    .np_rng_scope_restore(initial)
    draws[,i] <- .np_wild_boot_t(item$scores,numeric(n),rep(1,n),request$B,request$wild)
  }
  sweep(draws,2L,center,"+")
}

.np_iv_effect_boot <- function(object, spec, supplied, graphics, output) {
  if ("gaussian.draws" %in% names(supplied))
    stop("gaussian.draws requires asymptotic errors",call.=FALSE)
  for (key in intersect(c("interval","bootstrap","band","alpha","B"),names(supplied)))
    if (length(supplied[[key]])!=1L || anyNA(supplied[[key]]))
      stop(key," must specify one value",call.=FALSE)
  s <- .np_iv_tuning(object,spec$family)
  difference <- isTRUE(spec$gradients)
  if (difference) family <- .np_iv_effect_family(spec)
  else {
    sites <- spec$sites
    points <- .np_iv_plot_columns(sites$z,sites$x)
    family <- list(points=points[order(points[[sites$variable]]),,drop=FALSE],
                   partial=0L,index=seq_len(nrow(points)))
  }
  at <- spec$curve.args$x[family$index]
  center <- spec$curve.args$y[family$index]
  n <- length(s$response)
  req <- .np_plot_data_request(supplied)
  req$gradients <- difference
  req$argument_origin <- list(version=1L,supplied=req$supplied)
  req$gaussian_draws <- NULL
  req$alpha <- .np_iv_validate_number(req$alpha,"alpha",0,1,TRUE,TRUE)
  req$band <- if (is.null(supplied$band)) "pointwise" else
    match.arg(supplied$band,c("pointwise","simultaneous","bonferroni","all"))
  req$interval <- if (is.null(supplied$interval)) "sd" else
    match.arg(supplied$interval,c("sd","percentile"))
  req$B <- .np_iv_validate_integer(req$B,"B",2L)
  law <- if (is.null(supplied$bootstrap)) "wild" else supplied$bootstrap
  if (!law %in% c("wild","inid","fixed","geom"))
    stop("categorical IV bootstrap must be wild, inid, fixed or geom",call.=FALSE)
  req$bootstrap <- law
  seed <- if ("random.seed" %in% names(supplied)) supplied$random.seed else 42L
  req["random_seed"] <- list(seed)
  if (length(spec$conditioning)) req$conditioning <- spec$conditioning
  block <- law %in% c("fixed","geom")
  ctrl <- if (is.null(supplied$boot.control)) np_boot_control() else supplied$boot.control
  if (!identical(.np_plot_boot_calibration(ctrl),"default"))
    stop("categorical IV inference requires the default calibration",call.=FALSE)
  if (!block && !is.null(ctrl$blocklen))
    stop("categorical IV independent inference does not use block controls",call.=FALSE)
  if (law!="wild" && !identical(ctrl$wild,"mammen"))
    stop("a wild multiplier requires bootstrap = 'wild'",call.=FALSE)
  if (law=="wild") req$wild <- match.arg(ctrl$wild,c("mammen","rademacher"))
  blocklen <- 1L
  if (block) {
    blocklen <- if (is.null(ctrl$blocklen)) ceiling(n^(1/3)) else
      .np_iv_validate_integer(ctrl$blocklen,"blocklen",1L,n)
    if (law=="fixed" && blocklen==n)
      stop("a full-length IV block only rotates the observations",call.=FALSE)
    req$block_length <- blocklen
  }
  if (as.double(req$B)*length(center)*8 > 64*1024^2)
    .np_plot_joint_unavailable("IV difference draws exceed the plot memory budget",call.=FALSE)
  sites <- spec$sites
  slice <- list(zeval=sites$z[family$index,,drop=FALSE],
                xeval=if (!is.null(sites$x)) sites$x[family$index,,drop=FALSE],
                partial=family$partial)
  sd <- req$interval=="sd"
  result <- .np_with_seed(seed,{
    draws <- if (law=="wild") .np_iv_effect_wild(s,family,center,req) else
      .np_plot_structural_refit_draws(n,length(center),req$B,law,blocklen,
        .np_iv_plot_resample_chunk,list(tuning=s,at=at,gradient=difference,pilot=NULL,slice=slice),
        if (difference) "Refitting IV differences" else "Refitting IV levels")
    .np_plot_structural_boot_bounds(draws,center,req$band,if (sd) "symmetric-sd" else "percentile",req$alpha)
  })
  if (sd) .np_band_resolution_warn(result$resolution)
  if (difference) result <- .np_iv_effect_expand(result,family)
  saved <- .np_iv_saved_slice(spec)
  req$contrast <- saved$request$contrast
  target <- saved$targets
  target$inference_id <- if (difference) "iv_difference" else "iv_level"
  if (!difference) target$label <- "Reconstructed IV level"
  panel <- saved$panels[[1L]]
  panel$values$std_error <- result$se
  panel$intervals <- .np_plot_data_intervals(result$bands,target$target_id,req$alpha)
  panel$display <- .np_iv_effect_display(spec,graphics)
  panel$display$caption <- .np_plot_saved_band_caption("bootstrap",req$band,
    if (sd) "structural-sd","sub" %in% names(graphics))
  owner <- list(center="estimate", errors="bootstrap", target=target$label,
    contrast=spec$contrast, resampling_law=law, draws=req$B, resolution=result$resolution,
    conditioning="Bandwidths, regularization path and evaluation sites held fixed",
    construction=if (law=="wild") "Common multipliers on paired IV case contributions" else
      "Joint refits of paired IV predictions on resampled observations")
  if (!difference) owner$construction <- if (law=="wild")
    "Common multipliers on IV level case contributions" else
    "Joint refits of IV levels on resampled observations"
  out <- .np_plot_data(spec$family,req,list(panel_1=panel),target,
    if (difference) list(iv_difference=owner) else list(iv_level=owner))
  if (output!="data") plot(out)
  if (output=="plot") invisible(NULL) else out
}
