.np_shape_state <- function(object, target, coefficient = NULL, ...) {
  if (inherits(object, "condensity")) {
    if (!is.null(coefficient)) stop("coefficient applies to npscoef", call. = FALSE)
    return(.np_shape_slice_state(object, target, ...))
  }
  .np_reject_unused_dots(list(...), "npshape")
  family <- switch(class(object)[1L], npregression = "npreg", singleindex = "npindex",
    plregression = "npplreg", pljointregression = "npplreg", smoothcoefficient = "npscoef", npdensity = "npudens")
  target.name <- switch(family, npreg = "mean", npindex = "link", npplreg = "smooth",
                        npscoef = "coefficient", npudens = "density")
  if (!is.null(target) && !identical(target, target.name))
    stop(family, " supports target='", target.name, "'", call. = FALSE)
  b <- object$bws
  density <- family == "npudens"
  joint <- inherits(object, "pljointregression")
  if (joint) {
    x <- b$training$x
    y <- b$training$y
    z <- b$training$z
  } else {
    x <- toFrame(.np_eval_bws_call_arg(b, if (density) "dat" else "xdat"))
    y <- if (density) rep(1, nrow(x)) else .np_eval_bws_call_arg(b, "ydat")
    if (!is.numeric(y)) stop("a numeric response is required", call. = FALSE)
    z <- NULL
    if (family %in% c("npplreg", "npscoef")) {
      has.z <- !is.null(b[[".np.native.training"]][["zdat"]]) ||
        (!is.null(b$formula) && "zdat" %in% names(.np_bws_formula_roles(b))) ||
        !is.null(b$call[["zdat"]])
      if (has.z) z <- toFrame(.np_eval_bws_call_arg(b, "zdat"))
    }
  }
  ok <- if (is.null(z)) complete.cases(x,y) else complete.cases(x,y,z)
  x <- x[ok,,drop = FALSE]
  if (!is.null(z)) z <- z[ok,,drop = FALSE]
  ntrain <- if (joint) b$nobs else object$ntrain
  if (nrow(x) != ntrain) stop("cannot identify the retained training sample; refit the model", call. = FALSE)
  ordinal <- NULL
  if (family == "npindex") {
    if (!identical(b$method, "ichimura") || !identical(as.double(b$beta), as.double(object$beta)))
      stop("shape constraints require an Ichimura fit with its fitted direction", call. = FALSE)
    design <- b[["index.design", exact = TRUE]]
    encoded <- if (is.null(design)) x else .np_index_design_apply(design, x)
    sample <- as.vector(toMatrix(adjustLevels(encoded, b$xdati)) %*% b$beta)
  } else {
    coord <- if (is.null(z)) x else z
    if (ncol(coord) != 1L || !(is.numeric(coord[[1L]]) || is.ordered(coord[[1L]])))
      stop(family, " requires one continuous smoothing coordinate or one ordered factor", call. = FALSE)
    ordinal <- .np_shape_ordinal(coord[[1L]])
    sample <- if (is.null(ordinal)) as.double(coord[[1L]]) else .np_shape_ranks(coord[[1L]], ordinal)
  }
  if (density && !is.null(ordinal) &&
      !(identical(b$type, "fixed") && (identical(b$okertype, "racineliyan") || all(b$bw == 0))))
    stop("ordered density shapes require a kernel normalized over the fitted levels (Racine-Li-Yan or zero smoothing)", call. = FALSE)
  if (density && is.null(ordinal) && !(identical(b$type, "fixed") && identical(b$ckertype, "gaussian") &&
                   b$ckerorder == 2L && identical(b$ckerbound, "none")))
    stop("density requires a fixed, unbounded, second-order Gaussian kernel", call. = FALSE)
  index <- NULL
  if (family == "npscoef") {
    zz <- if (is.null(z)) x else z
    spec <- .npscoef_canonical_spec(source = b, zdat = zz, where = "npshape")
    controls <- object[["fit.controls", exact = TRUE]]
    if (is.null(controls) || isTRUE(controls$leave.one.out) ||
        (isTRUE(controls$iterate) && !is.null(b$bw.fitted) && isTRUE(object$trainiseval) &&
         npIsCanonicalLp0Spec(spec, ncon = b$ncon)))
      stop("shape constraints require a retained, noniterated full-sample smooth coefficient fit", call. = FALSE)
    labels <- c("(Intercept)", names(x))
    if (!is.character(coefficient) || length(coefficient) != 1L ||
        is.na(coefficient) || sum(labels == coefficient) != 1L)
      stop("choose one named coefficient: ", paste(labels, collapse = ", "), call. = FALSE)
    index <- match(coefficient, labels)
  } else if (!is.null(coefficient)) stop("coefficient applies to npscoef", call. = FALSE)
  state <- list(version = 3L,
       ordinal = ordinal, family = family, target = target.name, coefficient = coefficient,
       index = index, x = x, z = z, sample = sample, y = as.double(y[ok]),
       plot.reference = if (family %in% c("npreg", "npplreg", "npscoef"))
         list(mean = if (isTRUE(object$trainiseval)) object$mean,
              resid = if (isTRUE(object$trainiseval)) object$resid, xcoef = object$xcoef))
  if (joint) {
    info <- object$inference
    state$joint.map <- if (is.null(info))
      .np_pljoint_coef_map(object, max(1L, min(128L, floor(2^20 / length(y))))) else info$map
    if (!is.null(info)) {
      info$map <- NULL
      state$joint.inference <- info
    }
  }
  state
}

.np_shape_grid <- function(object, s, ngrid) {
  if (!is.null(s$ordinal)) {
    if (!is.null(ngrid)) stop("use grid to select fitted ordered levels", call. = FALSE)
    return(.np_shape_labels(seq_along(s$ordinal), s$ordinal))
  }
  engine <- if (inherits(object, "pljointregression")) .np_plot_plbandwidth_engine else
    .np_plot_engine_for_bws(object$bws)
  n <- if (is.null(ngrid)) formals(engine)$neval else ngrid
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 ||
      n != floor(n) || n > .Machine$integer.max) stop("ngrid must be a positive integer", call. = FALSE)
  n <- as.integer(n)
  .np_shape_coordinator({
    if (8 * as.double(n) * length(s$sample) > .np_shape_byte_limit())
      stop("requested grid exceeds the dense shape memory limit", call. = FALSE)
    invisible(TRUE)
  })
  limits <- trim.quantiles(s$sample, 0)
  seq(limits[1L], limits[2L], length.out = n)
}

.np_shape_matrix <- function(object, s, x, pl.order = NULL) {
  if (s$family == "npcdens") return(.np_shape_slice_rows(s, x))
  b <- object$bws
  coord <- if (is.null(s$z)) s$x else s$z
  e <- .np_shape_frame(.np_shape_labels(x, s$ordinal), names(coord)[1L])
  if (!is.null(s$joint.map))
    return(.np_pljoint_shape_rows(object, s, e, pl.order))
  switch(s$family,
    npreg = npreghat(b, txdat = s$x, exdat = e, output = "matrix"),
    npudens = npudenshat(b, tdat = s$x, edat = e, output = "matrix"),
    npindex = .np_plot_singleindex_hat_matrix_index(b, data.frame(index = s$sample),
                                                    data.frame(index = x)),
    npplreg = .np_plreghat_core(b, txdat = s$x, tzdat = s$z,
      exdat = s$x[rep(1L, length(x)),,drop = FALSE], ezdat = e,
      output = "matrix", component = TRUE, component.order = pl.order),
    npscoef = .npscoef_coefficient_projection_block(
      .np_shape_scoef_projection(object, s, e, s$y), 1L, length(x)))
}

.np_shape_scoef_projection <- function(object, s, e, y) {
  ref <- if (is.null(s$z)) e else s$x[rep(1L, nrow(e)), , drop = FALSE]
  .np_scoef_fit_internal(object$bws, txdat = s$x, tydat = y, tzdat = s$z,
    exdat = ref, ezdat = e, iterate = FALSE, .np_coefficient_projection = s$index - 1L)
}

.np_shape_full <- function(object, s, x, z, w) {
  args <- list(bws = object$bws, txdat = s$x, tydat = s$y * unname(w), se = FALSE)
  if (!missing(x)) args$exdat <- x
  if (!is.null(s$z)) {
    args$tzdat <- s$z
    if (!missing(z)) args$ezdat <- z
  }
  if (s$family == "npscoef") {
    args$betas <- TRUE
    args$iterate <- FALSE
  }
  do.call(switch(s$family, npreg = npreg, npplreg = npplreg, npscoef = npscoef, npindex = npindex), args)
}

# Evaluate at one observed linear profile so factor coding is retained.
.np_shape_component_fit <- function(object, s, x, w) {
  coord <- if (is.null(s$z)) s$x else s$z
  e <- .np_shape_frame(.np_shape_labels(x, s$ordinal), names(coord)[1L])
  ref <- if (is.null(s$z)) e else s$x[rep(1L, length(x)),,drop = FALSE]
  .np_shape_full(object, s, ref, e, w)
}

.np_shape_component <- function(object, s, x, w, fit = NULL) {
  if (s$family == "npcdens") return(.np_shape_slice_values(s, x, w))
  if (s$family == "npindex")
    return(as.double(.np_plot_singleindex_hat_apply_index(object$bws, data.frame(index = s$sample),
      data.frame(index = x), s$y * unname(w), allow.empty.rows = TRUE)))
  if (s$family == "npudens") {
    e <- .np_shape_frame(.np_shape_labels(x, s$ordinal), names(s$x)[1L])
    return(as.double(npudenshat(object$bws, tdat = s$x, edat = e, y = unname(w), output = "apply")))
  }
  if (is.null(fit)) fit <- .np_shape_component_fit(object, s, x, w)
  if (!is.null(s$joint.map)) return(fit$g)
  if (s$family == "npscoef") return(as.double(fit$beta[,s$index]))
  if (s$family == "npplreg") {
    design <- vapply(seq_along(s$x), function(j) {
      v <- s$x[[j]]
      if (!is.factor(v)) return(as.double(v[1L]))
      yd <- object$bws$bw[[j + 1L]]$ydati
      encoded <- .np_regression_response_levels(s$x[,j,drop = FALSE], yd)
      yd$all.dlev[[1L]][as.integer(encoded[1L,1L])]
    }, numeric(1))
    return(as.double(fit$mean - sum(design * fit$xcoef)))
  }
  as.double(fit$mean)
}

.np_shape_eval_parts <- function(object, s) {
  if (s$family == "npplreg") return(list(x = object$evalx, z = object$evalz))
  if (s$family == "npscoef" && !is.data.frame(object$eval) && is.list(object$eval))
    return(list(x = object$eval$exdat, z = object$eval$ezdat))
  list(x = if (s$family == "npindex") data.frame(index = object$index) else toFrame(object$eval),
       z = NULL)
}

# Explicit Robinson evaluation uses the retained columns. Formula terms and
# omission records describe how the model frame acquired those rows.
.np_shape_same_frame <- function(a, b) {
  if (identical(class(a), "data.frame") && identical(class(b), "data.frame")) {
    attr(a, "terms") <- NULL
    attr(b, "terms") <- NULL
    attr(a, "na.action") <- NULL
    attr(b, "na.action") <- NULL
  }
  identical(a, b)
}

.np_shape_finish <- function(object, s) {
  if (s$family == "npcdens")
    return(structure(list(unrestricted = object, shape = s), class = "npcdensshape"))
  if (!is.null(s$joint.map)) return(.np_pljoint_shape_finish(object, s))
  parts <- .np_shape_eval_parts(object, s)
  ok <- if (is.null(parts$z)) complete.cases(parts$x) else complete.cases(parts$x, parts$z)
  x <- parts$x[ok,,drop = FALSE]; z <- if (!is.null(parts$z)) parts$z[ok,,drop = FALSE]
  w <- s$weights
  if (s$family %in% c("npscoef", "npplreg")) {
    value <- .np_shape_full(object, s, x, z, w)
    level <- value$mean
    if (s$family == "npplreg") {
      object$xcoef <- value$xcoef
      object$xcoeferr <- object$xcoefvcov <- NULL
    } else {
      object$betas <- TRUE
      object$beta <- matrix(NA_real_, nrow(parts$x), ncol(value$beta))
      object$beta[ok,] <- value$beta
      object$grad <- object$beta[,-1L,drop = FALSE]
    }
  } else level <- .np_shape_component(object, s, x[[1L]], w)
  extended <- rep(NA_real_, length(ok))
  extended[ok] <- level
  original <- if (s$family == "npudens") object$dens else object$mean
  if (length(original) != length(extended)) {
    # Some formula methods pad only values after na.exclude, leaving the
    # evaluation frame compact. Preserve exactly that public row contract.
    omitted <- object[["omit", exact=TRUE]]
    if (!inherits(omitted,"exclude"))
      omitted <- if (isTRUE(object$trainiseval)) object$train.rows.omit else object$eval.rows.omit
    omitted <- as.integer(omitted[!is.na(omitted)])
    if (length(omitted) + length(extended) != length(original))
      stop("cannot recover the fitted evaluation row map; refit the original model", call. = FALSE)
    action <- structure(omitted, class = "exclude")
    extended <- stats::napredict(action, extended)
    if (s$family == "npscoef") {
      object$beta <- stats::napredict(action, object$beta)
      object$grad <- object$beta[,-1L,drop = FALSE]
    }
  }
  object$se <- FALSE
  if (s$family == "npudens") {
    object$dens <- extended; object$derr <- NULL
    object$log_likelihood <- sum(log(level))
  } else {
    object$mean <- extended
    train <- if (s$family == "npplreg" && .np_shape_same_frame(x, s$x) &&
                 .np_shape_same_frame(z, s$z)) {
      level
    } else if (s$family %in% c("npplreg", "npscoef")) {
      .np_shape_full(object, s, s$x, s$z, w)$mean
    } else {
      .np_shape_component(object, s, s$sample, w)
    }
    err <- s$y - train
    omit <- attr(object$bws[[".np.formula.training"]][["frame"]], "na.action")
    object$resid <- if (inherits(omit, "exclude")) stats::naresid(omit, err) else err
    object$residuals <- TRUE
    if (s$family != "npscoef") object$grad <- NULL
    object$merr <- object$gerr <- object$gradient.order <- NULL
    if (!is.null(object$gradients)) object$gradients <- FALSE
    if (s$family == "npindex") {
      object$betavcov <- object$mean.grad <- object$mean.gerr <- NULL
      object$se.type <- NULL
    }
    scores <- c("R2", "MSE", "MAE", "MAPE", "CORR", "SIGN")
    metrics <- list(RSQfunc, MSEfunc, MAEfunc, MAPEfunc, CORRfunc, SIGNfunc)
    object[scores] <- if (isTRUE(object$trainiseval))
      lapply(metrics, function(f) suppressWarnings(f(s$y, train))) else rep(list(NA_real_), 6L)
    if ("training.MSE" %in% names(object)) object$training.MSE <- MSEfunc(s$y, train)
  }
  object$shape <- s
  attr(object$bws, "np.shape.required") <- TRUE
  if (s$family == "npplreg") object$bw <- object$bws
  object
}

.np_shape_predict <- function(object, se.fit, component = FALSE, grid = NULL, ...) {
  if (!identical(se.fit, FALSE)) stop("constrained inference is unavailable", call. = FALSE)
  dots <- list(...)
  s <- object$shape
  normal <- .np_shape_unmark(object)
  if (isTRUE(component)) {
    if (length(dots) && !identical(names(dots), "gradient.order"))
      stop("component prediction takes a scalar-coordinate grid and optional gradient.order", call. = FALSE)
    grid <- if (is.null(grid)) s$nodes$x else .np_shape_ranks(grid, s$ordinal)
    if (length(dots)) {
      order <- dots[["gradient.order"]]
      valid <- is.numeric(order) && is.null(dim(order)) && length(order) == 1L && is.finite(order)
      if (!is.null(s$ordinal)) {
        if (!valid || order != floor(order) || order < 0 || order >= length(s$ordinal))
          stop("choose a nonnegative difference order below the number of levels", call. = FALSE)
      } else if (!valid || !order %in% c(0, as.numeric(names(s$derivatives))))
        stop("choose gradient.order = 0 or a derivative order included in the constrained fit", call. = FALSE)
      if (order > 0)
        return(.np_shape_derivative(normal, s, grid, s$weights, as.integer(order),
                                    beta = normal$xcoef))
    }
    return(.np_shape_component(normal, s, grid, s$weights))
  }
  if (!is.null(grid)) stop("use component=TRUE for a scalar-coordinate grid", call. = FALSE)
  allowed <- switch(s$family, npudens = "edat", npplreg = , npscoef = c("exdat","ezdat"), "exdat")
  if (length(dots) && (is.null(names(dots)) || !all(names(dots) %in% c(allowed,"newdata","na.action"))))
    stop("constrained prediction accepts evaluation data only", call. = FALSE)
  if (!any(c(allowed,"newdata") %in% names(dots))) return(fitted(object))
  b <- normal$bws
  if (any(allowed %in% names(dots))) dots$newdata <- NULL
  if (s$family != "npudens") {
    # Retain the weighted training response on this temporary replay object.
    # Formula prediction and native evaluation consequently use the family's
    # normal coding, NA restoration, and evaluation-argument precedence.
    b <- .np_bws_retain_native_training(b, xdat = s$x, ydat = s$y * unname(s$weights), zdat = s$z)
    normal$bws <- b
    if (s$family == "npplreg") normal$bw <- b
    if (s$family == "npscoef") dots$iterate <- FALSE
    return(do.call(predict, c(list(object = normal, se.fit = FALSE), dots)))
  }
  if (!is.null(dots$newdata) && is.null(b$formula)) {
    dots$edat <- .np_native_newdata_parts(dots$newdata, list(edat = b$xnames), "predict")$edat
    dots$newdata <- NULL
  }
  ordinary <- do.call(npudens, c(list(bws = b, se = FALSE), dots))
  coords <- toFrame(ordinary$eval)[[1L]]
  ok <- !is.na(coords)
  result <- rep(NA_real_, length(coords))
  if (any(ok)) result[ok] <- .np_shape_component(normal, s, coords[ok], s$weights)
  if (length(result) != length(ordinary$dens) && inherits(ordinary$omit, "exclude"))
    result <- stats::napredict(ordinary$omit, result)
  result
}

.np_shape_plot_check <- function(object, s, x, fitted = NULL) {
  if (!is.null(s$ordinal) && is.factor(x)) x <- .np_shape_ranks(x, s$ordinal)
  if (!is.null(fitted)) fitted <- fitted[is.finite(x)]
  x <- x[is.finite(x)]
  # These are viewport coordinates generated by the ordinary plot engine.
  # Explicit enforcement nodes retain their identities. For a roundoff
  # neighbour check the actual displayed level before merging secant nodes.
  displayed <- x
  fresh <- !x %in% s$nodes$x
  x[fresh] <- .np_shape_snap_generated(x[fresh],s$nodes$x)
  near <- which(x!=displayed)
  if (length(near)) {
    level <- if (is.null(fitted)) .np_shape_component(object,s,displayed[near],s$weights) else fitted[near]
    saved <- s$nodes$fitted[match(x[near],s$nodes$x)]
    equivalent <- is.finite(level) & abs(level-saved)<=1e-8*pmax(1,abs(level),abs(saved))
    x[near[!equivalent]] <- displayed[near[!equivalent]]
  }
  full <- sort(unique(c(s$nodes$x, x)))
  fresh <- !full %in% s$nodes$x
  display.bounds <- function(records, order) {
    env <- .np_shape_envelope(list(full), records, order, s$ordinal)
    for (side in c("lower", "upper"))
      for (r in records[[side]]) if (r$kind == "scalar")
        env[[side]][fresh] <- if (side == "lower") pmax(env[[side]][fresh], r$value[1L]) else
          pmin(env[[side]][fresh], r$value[1L])
    env
  }
  env <- display.bounds(s$bounds, 0L)
  level <- s$nodes$fitted[match(full, s$nodes$x)]
  if (any(fresh)) level[fresh] <- if (is.null(fitted))
    .np_shape_component(object, s, full[fresh], s$weights) else fitted[match(full[fresh], displayed)]
  if (is.null(s$scale)) stop("reapply npshape() to the original fit for scale-relative plot diagnostics",call.=FALSE)
  groups <- s$comparison.grids
  if (!any(vapply(groups, identical, logical(1L), full))) groups <- c(groups,list(full))
  d <- .np_shape_certify(level, env, s$constraint, s$mode, s$scale, groups, plotting=TRUE)
  if ("log-concave" %in% s$constraint) {
    saved <- s$diagnostics[s$diagnostics$type == "log-concave", , drop = FALSE]
    new <- full[fresh]
    if (length(new)) {
      h <- .np_physical_bandwidth(object$bws)
      block <- max(1L, floor(65536 / length(s$weights)))
      pieces <- split(new, ceiling(seq_along(new) / block))
      added <- lapply(pieces, function(x)
        .np_shape_log_diagnostics(.np_shape_log_geometry(s$sample, x, h), s$weights))
      saved <- rbind(saved, do.call(rbind, unname(added)))
    }
    d <- rbind(d, saved[order(saved$x), , drop = FALSE])
  }
  unavailable <- function(records)
    any(vapply(c(records$lower, records$upper), function(r) r$kind == "function", logical(1)))
  missing.function <- unavailable(s$bounds)
  undefined.derivatives <- list()
  for (key in names(s$derivatives)) {
    order <- as.integer(key)
    records <- .np_shape_collect(s$envelopes, order)
    missing.function <- missing.function || unavailable(records)
    denv <- display.bounds(records, order)
    if (!is.null(s$ordinal)) {
      denv$lower[full <= order] <- -Inf
      denv$upper[full <= order] <- Inf
    }
    value <- s$derivatives[[key]]$fitted[match(full, s$derivatives[[key]]$x)]
    needed <- fresh & (is.finite(denv$lower) | is.finite(denv$upper))
    if (any(needed)) value[needed] <- .np_shape_derivative(object, s, full[needed], s$weights,
                                                          order, plotting = TRUE, beta = object$xcoef)
    undefined.derivatives[[key]] <- full[needed & !is.finite(value)]
    d <- rbind(d, .np_shape_derivative_slacks(value, denv, order, s$scale))
  }
  bad <- which(d$slack < -d$tolerance - d$roundoff)
  if (length(bad)) {
    i <- bad[which.min(d$slack[bad])]
    warning(sprintf("%s restriction violated at %.16g by %.5g; use npshaperefine(fit, grid = ...) to enforce this grid",
                    d$type[i], d$x[i], -d$slack[i]), call. = FALSE)
  }
  list(target = s$target, coefficient = s$coefficient, restrictions = d,
       undefined = full[!is.finite(level)], nodes = s$nodes$x,
       undefined.derivatives = undefined.derivatives,
       function.envelope.unavailable = (any(fresh) || any(displayed!=x)) && missing.function)
}

.np_shape_draw_overlay <- function(x, estimate, style, legend, corrected, bands, gradients = FALSE) {
  graphics::lines(x, estimate, col = "#0072B2", lty = 4L, lwd = 2)
  .np_shape_plot_legend(style, legend, corrected, bands, gradients)
}

.np_shape_plot_legend <- function(style, legend, corrected, bands, gradients = FALSE,
                                   gradient.label = NULL, points = FALSE, renderer = "base", surface = FALSE, band.label = NULL,
                                   corrected.label = NULL) {
  col <- "#0072B2"
  base.col <- if (is.null(style$col)) par("col") else style$col[1L]
  base.lty <- if (is.null(style$lty)) par("lty") else style$lty[1L]
  base.lwd <- if (is.null(style$lwd)) par("lwd") else style$lwd[1L]
  labels <- if (gradients) {
    quantity <- if (is.null(gradient.label)) "Ordinary gradient" else gradient.label
    c(paste(quantity, "(unrestricted fit)"), if (corrected) "Bias-corrected unrestricted gradient",
      paste(quantity, "(constrained fit)"))
  } else c("Unrestricted fit", if (corrected) "Bias-corrected unrestricted fit", "Constrained fit")
  defaults <- list(x = "topright", bty = "n", cex = .np_plot_cex("legend"),
    legend = labels,
    col = c(base.col, if (corrected) par("col"), col),
    lty = if (is.character(base.lty)) c(base.lty, if (corrected) "dotted", "dotdash") else
      c(base.lty, if (corrected) .np_plot_lty("center"), 4L),
    lwd = c(base.lwd, if (corrected) base.lwd, 2))
  if (surface) {
    defaults$col <- c(base.col, if (corrected) "#555555", col)
    defaults$lty <- c(1L, if (corrected) if (renderer == "rgl") 1L else 3L, 1L)
  }
  if (bands) defaults$title <- if (gradients) "Bands for the unrestricted gradient" else
    "Bands for the unrestricted fit"
  if (is.list(legend) && any(names(legend) %in% c("tau", "bands", "center")))
    legend <- if ("center" %in% names(legend)) legend[["center"]] else TRUE
  if (points) defaults$pch <- c(1L, if (corrected) NA_integer_, 4L)
  if (!is.null(band.label)) defaults$title <- band.label
  if (!is.null(corrected.label)) {
    defaults$legend <- c(defaults$legend, corrected.label)
    defaults$col <- c(defaults$col, "#A34300")
    defaults$lty <- c(defaults$lty, if (is.character(defaults$lty)) "solid" else 1L)
    defaults$lwd <- c(defaults$lwd, 2)
    if (points) defaults$pch <- c(defaults$pch, 16L)
  }
  args <- .np_plot_legend_args(defaults, legend)
  if (is.null(args)) return(invisible(NULL))
  do.call(if (renderer == "rgl") rgl::legend3d else graphics::legend, args)
}

# Restore only the unrestricted slots used by the ordinary plot methods.
# Older shape objects carry the training sample and bandwidths needed for replay.
.np_shape_plot_parent <- function(object) {
  s <- object$shape
  parent <- .np_shape_unmark(object)
  if (!is.null(s$joint.map)) {
    reference <- npplreg(parent$bws)
    if (!is.null(s$joint.inference)) {
      reference$inference <- s$joint.inference
      reference$inference$map <- s$joint.map
    }
    return(reference)
  }
  if (s$family %in% c("npreg", "npplreg", "npscoef")) {
    reference <- s[["plot.reference", exact = TRUE]]
    if (is.null(reference)) {
      refit <- .np_shape_full(parent, s, w = rep.int(1, length(s$weights)))
      reference <- list(mean = if (isTRUE(object$trainiseval)) refit$mean,
                        resid = if (isTRUE(object$trainiseval)) refit$resid, xcoef = refit$xcoef)
    }
    parent[names(reference)] <- reference
  }
  parent
}

# Layout belongs to this draw. A subsequent replay chooses its own layout.
.np_shape_render_plot <- function(value, dots) {
  controls <- dots[intersect(c("renderer", "layout"), names(dots))]
  if (!is.null(dots[["view", exact = TRUE]]) &&
      (is.null(controls$renderer) || identical(controls$renderer, "base"))) {
    perspective <- vapply(value$panels, function(p)
      identical(p$display$kind, "surface") && !isTRUE(p$display$view %in% c("contour", "image")), logical(1L))
    if (any(perspective)) controls$view <- dots$view
  }
  do.call(plot, c(list(x = value), controls))
}

.np_shape_plot <- function(object, ..., shape = NULL, component = FALSE) {
  if (is.null(shape)) {
    shape <- object
    object <- .np_shape_plot_parent(shape)
  } else {
    s <- if (identical(class(object), class(shape))) shape[["shape", exact = TRUE]]
    if (!is.null(object[["shape", exact = TRUE]]) ||
        is.null(s) || !isTRUE(all.equal(object$bws, .np_shape_unmark(shape)$bws,
                                        tolerance = 0, check.environment = FALSE)))
      stop("shape must come from this unrestricted fit", call. = FALSE)
    original <- .np_shape_state(object, s$target, s$coefficient)
    if (!identical(original$x, s$x) || !identical(original$z, s$z) || !identical(original$y, s$y))
      stop("shape must use the original training data", call. = FALSE)
  }
  s <- shape$shape
  dots <- .np_plot_unique_args(list(...))
  band.target <- dots[["band.target", exact = TRUE]]
  dots$band.target <- NULL
  restricted.band <- !is.null(band.target) &&
    identical(match.arg(band.target, c("unrestricted","constrained")), "constrained")
  supplied <- if (restricted.band) names(dots)
  if (restricted.band && !is.null(s$ordinal))
    stop("constrained intervals are unavailable on an ordered shape coordinate", call. = FALSE)
  density.band <- restricted.band && identical(s$family, "npudens")
  if (restricted.band && !is.null(s$joint.map))
    stop("constrained joint CV interval estimation is unavailable", call. = FALSE)
  if (density.band) {
    corrected.density <- identical(dots$center, "bias-corrected")
    if (corrected.density) {
      if (isTRUE(dots[["interval", exact = TRUE]] %in% "normal-sd"))
        stop("density confidence bands require a calibrated parent interval", call. = FALSE)
      if (isTRUE(dots$gradients) || !isTRUE(dots$errors %in% c("bootstrap", "asymptotic")) ||
          length(s$constraint) || length(s$derivatives))
        stop("corrected density confidence bands require explicit errors and level bounds only", call. = FALSE)
    } else if (isTRUE(dots$gradients) || !isTRUE(dots$errors %in% c("bootstrap", "asymptotic")) ||
               !identical(dots$center, "estimate") || !.np_shape_density_band_identity(s, object$bws)) {
      stop("constrained density variability requires center='estimate', explicit errors, and scalar bounds inactive for every Gaussian sample", call. = FALSE)
    }
  } else if (restricted.band) {
    if (!identical(dots$errors, "bootstrap") ||
        (!is.null(dots$center) && !identical(dots$center, "bias-corrected")))
      stop("constrained component and index intervals require bias-corrected bootstrap errors", call. = FALSE)
    if (isTRUE(dots$coef) || isTRUE(component) || (s$family=="npplreg" && isTRUE(dots$gradients)))
      stop("intervals are unavailable for this component-only or coefficient display", call. = FALSE)
    counts <- !is.null(dots$bootstrap) && !identical(dots$bootstrap, "wild")
    if (counts && length(s$derivatives) &&
        !(s$family == "npindex" || (s$family %in% c("npplreg", "npscoef") && identical(names(s$derivatives), "1"))))
      stop("the pairs or block corrected operator does not supply derivative-bound rows", call. = FALSE)
    if (counts && s$family == "npscoef" && !isTRUE(dots$gradients)) {
      coord <- if (is.null(s$z)) s$x else s$z
      spec <- .npscoef_canonical_spec(source = object$bws, zdat = coord, where = "shape correction")
      if (npIsCanonicalLp0Spec(spec, ncon = object$bws$ncon))
        stop("the ordinary local-constant pairs or block correction does not define an affine smooth-coefficient mean", call. = FALSE)
    }
    dots$center <- "bias-corrected"
    if (is.null(dots$bootstrap)) dots$bootstrap <- "wild"
  }
  if (any(c("tydat", "txdat", "ydat", "xdat", "zdat", "fit.mean.train", "bws", "data") %in% names(dots)))
    stop("shape comparisons use the original training data", call. = FALSE)
  output <- if (is.null(dots$output)) "plot" else match.arg(dots$output, c("plot", "data", "plot-data"))
  gradient <- !is.null(dots$gradients) && npValidateScalarLogical(dots$gradients, "gradients")
  order <- dots[["gradient.order", exact = TRUE]]
  if (!is.null(order) && !(gradient && is.numeric(order) && isTRUE(order == 1L)))
    stop("shape overlays support the first gradient", call. = FALSE)
  dots$gradient.order <- NULL
  component <- npValidateScalarLogical(component, "component")
  separate <- (s$family %in% c("npscoef", "npplreg") && component) ||
    (gradient && s$family %in% c("npplreg", "npudens"))
  if (separate && (isTRUE(dots$coef) || !is.null(dots$coef.index)))
    stop("select either the restricted component or a coefficient panel", call. = FALSE)
  if (separate && ((!is.null(dots$errors) && !identical(dots$errors, "none")) ||
                   (!is.null(dots$interval) && !identical(dots$interval, "none"))))
    stop("intervals are unavailable for this component plot", call. = FALSE)
  legend <- if ("legend" %in% names(dots)) dots[["legend"]] else TRUE
  dots$output <- "data"
  if (separate || !gradient) dots$gradients <- NULL
  # The ordinary family selects the grid, targets, observations and all inference.
  parent <- object
  # The constrained solver reconstructs the original affine correction rows.
  # Its input must use that same operator, including when controls are omitted.
  if (restricted.band && identical(s$family, "npindex") && isTRUE(dots[["direction.refit"]]))
    stop("direction.refit = TRUE is unavailable for affine shape bands.", call. = FALSE)
  if (restricted.band && s$family %in% c("npplreg", "npscoef", "npindex"))
    attr(parent$bws, "np.plot.shape.affine") <- TRUE
  if (restricted.band && !density.band && .np_plot_descriptive_request(supplied))
    attr(parent$bws, "np.plot.shape.default") <- TRUE
  # Bounds and monotone boxes can be inverted on the original index
  # coordinates. Do not select the procedure using the fitted active set.
  if (restricted.band && identical(s$family, "npindex") &&
      min(s$nodes$x) >= min(s$sample) && max(s$nodes$x) <= max(s$sample) &&
      !"interval" %in% supplied && !length(s$derivatives) &&
      all(s$constraint %in% c("nondecreasing", "nonincreasing")) &&
      is.null(.np_shape_cross_request(s, gradient)))
    attr(parent$bws, "np.plot.shape.scalar") <- TRUE
  # Pointwise means have a free nuisance or reduce to a scalar box.
  # A selected slope is scalar even for a simultaneous family.
  if (restricted.band && s$family %in% c("npplreg", "npscoef") &&
      !is.null(s$z) && ncol(s$x) == 1L && identical(dots[["bootstrap"]], "wild") &&
      !any(c("interval", "bias.control") %in% supplied) &&
      !isTRUE(dots[["factor.boxplot"]]) && !length(s$derivatives) &&
      all(s$constraint %in% c("nondecreasing", "nonincreasing")) &&
      is.null(.np_shape_cross_request(s, FALSE)) &&
      (!gradient || identical(s$index, 2L)) &&
      (s$family == "npplreg" || identical(object[["fit.controls"]][["iterate"]], FALSE))) {
    width <- .np_plot_component_width(parent$bws)
    if (!is.null(width))
      attr(parent$bws, "np.plot.shape.component") <- list(nodes = s$nodes$x, bandwidth = width)
  }
  value <- do.call(plot, .np_plot_literal_labels(c(list(x = parent), dots)))
  unit <- all(s$weights == 1)
  weighted <- NULL
  if (!unit && !separate && s$family != "npudens") {
    grid.args <- c("neval", "xq", "zq", "xtrim", "ztrim", "grid.control", "perspective",
                   "coef", "coef.index", "gradients", "output")
    args <- dots[intersect(names(dots), grid.args)]
    args$xdat <- s$x
    args$ydat <- s$y * unname(s$weights)
    args$zdat <- s$z
    weighted <- do.call(plot, c(list(x = object), args))
  }
  coords <- function(p) {
    if (identical(p$display$kind, "coefficients")) return(numeric())
    j <- if (!is.null(s$z)) which(p$variables$role == "Z") else 1L
    p$grid[[j]]
  }
  checked <- sort(unique(unlist(lapply(value$panels, function(panel) {
    x <- coords(panel)
    if (length(x) && !is.null(s$ordinal)) .np_shape_ranks(x, s$ordinal) else x
  }), use.names = FALSE)))
  if (separate) {
    comparison <- .np_shape_component_plot(object, shape, checked, gradient, value, dots)
    value <- comparison$plot
  }
  for (i in seq_along(value$panels)) {
    p <- value$panels[[i]]
    estimate <- if (separate) comparison$estimate else if (unit) p$values$estimate else if (s$family == "npudens")
      .np_shape_component(object, s, coords(p), s$weights) else {
      other <- weighted$panels[[i]]
      if (!identical(other$grid, p$grid) ||
          !identical(other$values[c("row_id","target_id")], p$values[c("row_id","target_id")]))
        stop("constrained plot coordinates or targets disagree with the unrestricted plot", call. = FALSE)
      other$values$estimate
    }
    value$panels[[i]]$display$shape <- list(estimate = as.double(estimate), legend = legend,
      interval_owner = "unrestricted", gradient.label = if (separate && gradient) "Slope")
  }
  value$diagnostics$shape <- if (length(checked)) .np_shape_plot_check(.np_shape_unmark(shape), s, checked) else
    list(target = s$target, applicable = FALSE)
  if (restricted.band && !all(vapply(value$panels, function(panel) nrow(panel$intervals) > 0L, logical(1))))
    stop("the selected ordinary plot supplies no intervals for this target", call. = FALSE)
  if (density.band) {
    value <- .np_shape_density_variability(value, if (corrected.density) s$nodes)
  } else if (restricted.band) {
    wild <- if (is.null(dots$boot.control$wild)) "mammen" else dots$boot.control$wild
    value <- if (s$family == "npindex") .np_shape_index_band(value, object, s, wild, dots$boot.control$blocklen) else
      .np_shape_semiparametric_band(value, object, s, wild, dots$boot.control$blocklen)
    if (isTRUE(attr(parent$bws, "np.plot.shape.default", exact = TRUE)))
      value <- .np_shape_descriptive_labels(value)
  }
  if (restricted.band) {
    implicit <- setdiff(c("center", "bootstrap", "output"), supplied)
    value$request$supplied <- unique(c(setdiff(value$request$supplied, implicit), "band.target"))
  }
  # The parent receives computational defaults inserted by this wrapper.
  # Report only controls matched at the public shape call.
  value$request$argument_origin <- list(version = 1L,
    supplied = .np_plot_data_supplied_names(setdiff(names(match.call())[-1L], c("object", "shape"))))
  if (output != "data") {
    rendered <- .np_shape_render_plot(value, dots)
    if (output == "plot") return(invisible(rendered))
  }
  value
}

.np_shape_component_plot <- function(object, shape, checked, gradient, value, dots) {
  s <- shape$shape
  if (any(vapply(value$panels, function(p) nrow(p$intervals) > 0L, logical(1L))))
    stop("intervals are unavailable for this component plot", call. = FALSE)
  name <- if (is.null(s$coefficient)) s$target else s$coefficient
  coordinate <- if (is.null(s$z)) names(s$x)[1L] else names(s$z)[1L]
  units <- rep.int(1, length(s$weights))
  eval <- function(w, beta) {
    if (gradient) .np_shape_derivative(object, s, checked, w, 1L, beta = beta) else
      .np_shape_component(object, s, checked, w)
  }
  if (gradient && s$family == "npscoef" && is.null(s$ordinal)) .np_shape_check_scoef_slope(object$bws)
  estimate <- as.double(eval(units, object$xcoef))
  restricted <- if (all(s$weights == 1)) estimate else as.double(eval(s$weights, shape$xcoef))
  label <- if (gradient && !is.null(s$ordinal)) paste("Adjacent change in", name) else if (gradient) paste0("d ", name, " / d ", coordinate) else name
  target <- .np_plot_data_target("target_1", if (gradient) "derivative" else s$target, label,
    variable = coordinate, order = if (gradient) 1L else NA_integer_)
  display <- list(kind = "curve", style = value$panels[[1L]]$display$style)
  display$style$xlab <- if (is.null(dots$xlab)) coordinate else dots$xlab
  display$style$ylab <- if (is.null(dots$ylab)) label else dots$ylab
  # This is a separate scientific target. The full mean's title and axis
  # defaults cannot describe a component or its response-coordinate slope.
  display$graphics_defaults <- list(xlab = coordinate, ylab = label, main = "")
  if (is.null(display$style$main)) display$style$main <- ""
  display$graphics <- display$style[intersect(names(display$style),
    c("xlab", "ylab", "zlab", "main", "sub", "xlim", "ylim", "zlim"))]
  if (isTRUE(dots$data.rug)) display$rug <- list(s$sample)
  panel <- .np_plot_data_panel(.np_shape_frame(.np_shape_labels(checked, s$ordinal), coordinate), if (is.null(s$z)) "X" else "Z",
    .np_plot_data_values(estimate, "target_1"), .np_plot_data_empty_intervals(), display)
  value$request$gradients <- gradient
  value$request$perspective <- FALSE
  value <- .np_plot_data(s$family, value$request, list(panel_1 = panel), target)
  list(plot = value, estimate = restricted)
}

# A fitted sample may exclude the observation itself when choosing its
# generalized-NN radius. An explicit evaluation at its coordinate can then
# use a different window. Both contracts must describe one constrained curve.
.np_shape_has_generalized_nn <- function(b, family) {
  children <- if (inherits(b, "pljointbandwidth")) list(b$smoother) else
    if (family == "npplreg") b$bw else list(b)
  any(vapply(children, function(child) identical(child$type, "generalized_nn"), logical(1L)))
}

.np_shape_check_training <- function(object, s, w) {
  if (!.np_shape_has_generalized_nn(object$bws, s$family)) return(invisible(NULL))
  training <- .np_shape_full(object, s, w = w)
  explicit <- .np_shape_full(object, s, s$x, s$z, w)
  a <- as.double(fitted(training))
  b <- as.double(fitted(explicit))
  bad <- which(!is.finite(a) | !is.finite(b) | abs(a - b) > 1e-8 * pmax(1, abs(a), abs(b)))
  if (length(bad)) {
    i <- bad[1L]
    stop(sprintf(paste0("generalized nearest-neighbour training and explicit evaluation ",
                        "disagree at %.16g (%.8g versus %.8g); a single constrained curve ",
                        "cannot reproduce both; refit with a qualified bandwidth type"),
                 s$sample[i], a[i], b[i]), call. = FALSE)
  }
  invisible(NULL)
}

# Avoid nominal confidence wording on newly marked constrained displays.
.np_shape_descriptive_labels <- function(value) {
  for (i in seq_along(value$panels)) {
    p <- value$panels[[i]]
    ids <- unique(p$values$target_id)
    owners <- unique(value$targets$inference_id[match(ids, value$targets$target_id)])
    if (!length(owners) || anyNA(owners) ||
        !all(vapply(owners, function(k) isTRUE(value$inference[[k]][["descriptive"]]), logical(1))))
      next
    shape <- p$display$shape
    shape$band_label <- "Descriptive bootstrap spread (correction uncertainty omitted)"
    shape$band_labels[] <- paste(names(shape$band_labels), shape$band_label)
    value$panels[[i]]$display$shape <- shape
  }
  value
}
