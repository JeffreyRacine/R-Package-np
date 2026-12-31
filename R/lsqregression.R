lsqregressionbandwidth <-
  function(reg.bws,
           tau,
           delta,
           scale,
           scale.type,
           xdat,
           ydat,
           qdat,
           objective,
           optim = NULL,
           mean.fit = NULL,
           scale.fit = NULL,
           formula = NULL,
           call = NULL) {

    if (missing(reg.bws) || missing(tau) || missing(delta) ||
        missing(scale) || missing(xdat) || missing(ydat) || missing(qdat))
      stop("improper invocation of lsqregressionbandwidth constructor")

    reg.spec <- npConditionalRegEngineSpec(
      reg.bws,
      where = "lsqregressionbandwidth",
      ncon.field = "ncon"
    )

    d <- list(
      bw = reg.bws$bw,
      xbw = reg.bws$bw,
      ybw = rep.int(NA_real_, 1L),
      bws = reg.bws,
      reg.bws = reg.bws,
      tau = tau,
      delta = delta,
      scale = scale,
      scale.type = scale.type,
      xdat = xdat,
      ydat = ydat,
      qdat = qdat,
      objective = objective,
      optim = optim,
      mean.fit = mean.fit,
      scale.fit = scale.fit,
      formula = formula,
      call = call,
      xnames = reg.bws$xnames,
      ynames = reg.bws$ynames,
      nobs = reg.bws$nobs,
      ndim = reg.bws$ndim,
      xndim = reg.bws$ndim,
      yndim = 1L,
      nord = reg.bws$nord,
      nuno = reg.bws$nuno,
      ncon = reg.bws$ncon,
      xnord = reg.bws$nord,
      xnuno = reg.bws$nuno,
      xncon = reg.bws$ncon,
      ynord = 0L,
      ynuno = 0L,
      yncon = 1L,
      ixcon = reg.bws$icon,
      ixuno = reg.bws$iuno,
      ixord = reg.bws$iord,
      iycon = TRUE,
      iyuno = FALSE,
      iyord = FALSE,
      pscaling = reg.bws$pscaling,
      ptype = reg.bws$ptype,
      pckertype = reg.bws$pckertype,
      pukertype = reg.bws$pukertype,
      pokertype = reg.bws$pokertype,
      pcxkertype = reg.bws$pckertype,
      puxkertype = reg.bws$pukertype,
      poxkertype = reg.bws$pokertype,
      pcykertype = "unused",
      puykertype = "unused",
      poykertype = "unused",
      xdati = reg.bws$xdati,
      ydati = reg.bws$ydati,
      regtype = reg.bws$regtype,
      pregtype = reg.bws$pregtype,
      basis = reg.bws$basis,
      degree = reg.bws$degree,
      bernstein.basis = reg.bws$bernstein.basis,
      regtype.engine = reg.spec$reg.engine,
      basis.engine = reg.spec$basis.engine,
      degree.engine = reg.spec$degree.engine,
      bernstein.basis.engine = reg.spec$bernstein.engine,
      method = "cv.check",
      pmethod = "Check-Loss Cross-Validation",
      fval = objective,
      num.feval = reg.bws$num.feval,
      num.feval.fast = reg.bws$num.feval.fast,
      rows.omit = reg.bws$rows.omit,
      nobs.omit = reg.bws$nobs.omit,
      total.time = reg.bws$total.time,
      optim.time = reg.bws$total.time,
      fit.time = NA)

    class(d) <- "lsqregressionbandwidth"
    d
  }

lsqregression <-
  function(bws,
           fit,
           xeval,
           tau,
           delta,
           quantile,
           quanterr = NA,
           quantgrad = NA,
           quantgerr = NA,
           ntrain,
           trainiseval = FALSE,
           gradients = FALSE,
           se = !.np_se_output_missing(quanterr),
           residuals = FALSE,
           resid = NA,
           call = NULL,
           gradient.order = fit$gradient.order) {

    if (missing(bws) || missing(fit) || missing(xeval) ||
        missing(tau) || missing(delta) || missing(quantile) ||
        missing(ntrain))
      stop("improper invocation of lsqregression constructor")

    reg.spec <- npConditionalRegEngineSpec(
      bws,
      where = "lsqregression"
    )

    d <- list(
      bw = bws$bw,
      xbw = bws$xbw,
      ybw = bws$ybw,
      bws = bws,
      reg.bws = bws$reg.bws,
      fit = fit,
      xnames = bws$xnames,
      ynames = bws$ynames,
      nobs = nrow(xeval),
      ndim = bws$ndim,
      xndim = bws$xndim,
      yndim = bws$yndim,
      nord = bws$nord,
      nuno = bws$nuno,
      ncon = bws$ncon,
      xnord = bws$xnord,
      xnuno = bws$xnuno,
      xncon = bws$xncon,
      ynord = bws$ynord,
      ynuno = bws$ynuno,
      yncon = bws$yncon,
      pscaling = bws$pscaling,
      ptype = bws$ptype,
      pckertype = bws$pckertype,
      pukertype = bws$pukertype,
      pokertype = bws$pokertype,
      pcxkertype = bws$pcxkertype,
      puxkertype = bws$puxkertype,
      poxkertype = bws$poxkertype,
      pcykertype = bws$pcykertype,
      puykertype = bws$puykertype,
      poykertype = bws$poykertype,
      regtype = bws$regtype,
      pregtype = bws$pregtype,
      basis = bws$basis,
      degree = bws$degree,
      bernstein.basis = bws$bernstein.basis,
      regtype.engine = reg.spec$reg.engine,
      basis.engine = reg.spec$basis.engine,
      degree.engine = reg.spec$degree.engine,
      bernstein.basis.engine = reg.spec$bernstein.engine,
      xeval = xeval,
      tau = tau,
      delta = delta,
      scale = bws$scale,
      scale.type = bws$scale.type,
      quantile = quantile,
      quanterr = quanterr,
      quantgrad = quantgrad,
      quantgerr = quantgerr,
      ntrain = ntrain,
      trainiseval = trainiseval,
      gradients = gradients,
      se = se,
      gradient.order = gradient.order,
      residuals = residuals,
      resid = resid,
      objective = bws$objective,
      optim = bws$optim,
      total.time = .nplsqreg_sum_times(bws$total.time, fit$total.time),
      optim.time = bws$total.time,
      fit.time = fit$total.time,
      call = call)

    class(d) <- "lsqregression"

    reset <- get0(".npRmpi_nplsqreg_reset_worker_comm_state",
                  envir = asNamespace("npRmpi"),
                  inherits = FALSE)
    if (is.function(reset) &&
        !isTRUE(getOption("npRmpi.local.regression.mode", FALSE)))
      reset(comm = 1L)

    d
  }

.nplsqreg_format_compact <- function(x, digits = NULL) {
  if (is.null(x) || !length(x))
    return("")
  x <- as.numeric(x)
  if (is.null(digits))
    paste(format(x, trim = TRUE, scientific = FALSE), collapse = ",")
  else
    paste(format(x, digits = digits, trim = TRUE, scientific = FALSE),
          collapse = ",")
}

.nplsqreg_sum_times <- function(...) {
  x <- unlist(list(...), recursive = TRUE, use.names = FALSE)
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x))
    return(NA_real_)
  sum(x)
}

.nplsqreg_primary_bws <- function(x) {
  if (inherits(x, "lsqregression"))
    x <- x$bws
  if (length(x$tau) > 1L && !is.null(x$tau.bws))
    return(x$tau.bws[[1L]])
  x
}

.nplsqreg_primary_reg_bws <- function(x) {
  bws <- .nplsqreg_primary_bws(x)
  if (!is.null(bws$reg.bws))
    return(bws$reg.bws)
  bws
}

.nplsqreg_search_label <- function(x) {
  methods <- if (length(x$tau) > 1L && !is.null(x$tau.bws)) {
    vapply(x$tau.bws, function(z) {
      ds <- z$reg.bws$degree.search
      if (!is.null(ds$mode))
        return(as.character(ds$mode)[1L])
      if (!is.null(ds$engine))
        return(as.character(ds$engine)[1L])
      if (isTRUE(z$reg.bws$nomad.shortcut$enabled))
        return("nomad")
      "powell"
    }, character(1L))
  } else {
    rbw <- .nplsqreg_primary_reg_bws(x)
    ds <- rbw$degree.search
    if (!is.null(ds$mode))
      as.character(ds$mode)[1L]
    else if (!is.null(ds$engine))
      as.character(ds$engine)[1L]
    else if (isTRUE(rbw$nomad.shortcut$enabled))
      "nomad"
    else
      "powell"
  }
  if (length(unique(methods)) == 1L) methods[[1L]] else "tau-specific"
}

.nplsqreg_bandwidth_display <- function(x) {
  bws <- if (inherits(x, "lsqregression")) x$bws else x
  label <- paste("Exp. Var. ", bws$pscaling, ":", sep = "")
  if (length(bws$tau) > 1L) {
    bw <- as.matrix(bws$bw)
    rownames(bw) <- bws$xnames
    colnames(bw) <- .nplsqreg_tau_labels(bws$tau)
    cat(label, "\n", sep = "")
    print(t(bw))
  } else {
    print(matrix(bws$bw, ncol = bws$xndim,
                 dimnames = list(label, bws$xnames)))
  }
}

.nplsqreg_delta_objective_display <- function(x) {
  bws <- if (inherits(x, "lsqregression")) x$bws else x
  cat("\nDelta:", paste(format(bws$delta, trim = TRUE), collapse = ", "))
  cat("\nCheck-Loss Objective:",
      paste(format(bws$objective, trim = TRUE), collapse = ", "))
  cat("\nSearch Method:", .nplsqreg_search_label(bws))
  if (length(bws$tau) > 1L)
    cat("\nTau Search:", if (is.null(bws$tau.search)) "full" else bws$tau.search)
  cat("\n")
}

.nplsqreg_degree_matrix <- function(x) {
  bws <- if (inherits(x, "lsqregression")) x$bws else x
  if (length(bws$tau) <= 1L || is.null(bws$tau.bws))
    return(NULL)

  first.rbw <- bws$tau.bws[[1L]]$reg.bws
  if (is.null(first.rbw) || !identical(first.rbw$regtype, "lp") ||
      isTRUE(first.rbw$ncon <= 0L))
    return(NULL)

  has.degree.search <- any(vapply(
    bws$tau.bws,
    function(z) {
      rbw <- z$reg.bws
      isTRUE(rbw$nomad.shortcut$enabled) || !is.null(rbw$degree.search)
    },
    logical(1L)))
  if (!isTRUE(has.degree.search) && isTRUE(bws$child.degree.common))
    return(NULL)

  cont.names <- first.rbw$xnames[first.rbw$icon]
  if (!length(cont.names))
    cont.names <- paste0("x", seq_len(first.rbw$ncon))

  degree.list <- lapply(bws$tau.bws, function(z) {
    d <- z$reg.bws$degree
    if (is.null(d) || !length(d))
      return(rep.int(NA_integer_, length(cont.names)))
    d <- as.integer(d)
    if (length(d) == length(cont.names))
      return(d)
    rep_len(d, length(cont.names))
  })

  out <- do.call(rbind, degree.list)
  rownames(out) <- .nplsqreg_tau_labels(bws$tau)
  colnames(out) <- cont.names
  out
}

.nplsqreg_degree_display <- function(x) {
  degree.mat <- .nplsqreg_degree_matrix(x)
  if (is.null(degree.mat))
    return(invisible(FALSE))

  cat("\nContinuous LP Degree(s):\n")
  print(degree.mat)
  invisible(TRUE)
}

.nplsqreg_summary_kernel_source <- function(x) {
  .nplsqreg_primary_reg_bws(x)
}

.nplsqreg_regression_type_label <- function(x) {
  bws <- if (inherits(x, "lsqregression")) x$bws else x
  rbw <- .nplsqreg_summary_kernel_source(x)
  if (length(bws$tau) > 1L && identical(rbw$regtype, "lp")) {
    rbw <- rbw
    rbw$child.degree.common <- isTRUE(bws$child.degree.common)
  }
  npFormatRegressionType(rbw)
}

.nplsqreg_summary_header <- function(x, bandwidth = FALSE) {
  bws <- if (inherits(x, "lsqregression")) x$bws else x
  if (bandwidth) {
    cat("\nLocation-Scale Quantile Regression Bandwidth Data: ",
        bws$nobs, " observations, ",
        bws$xndim + bws$yndim, " variable(s)",
        "\n(", bws$yndim, " dependent variable(s), and ", bws$xndim,
        " explanatory variable(s))\n\n", sep = "")
  } else {
    cat("\nLocation-Scale Quantile Regression Data: ", x$ntrain,
        " training points,",
        if (x$trainiseval) "" else paste(" and ", x$nobs,
                                         " evaluation points,\n", sep = ""),
        " in ", bws$xndim + bws$yndim, " variable(s)",
        "\n(", bws$yndim, " dependent variable(s), and ", bws$xndim,
        " explanatory variable(s))\n\n", sep = "")
  }
}

.nplsqreg_summary_common <- function(x, bandwidth = FALSE) {
  bws <- if (inherits(x, "lsqregression")) x$bws else x
  rbw <- .nplsqreg_summary_kernel_source(x)
  .nplsqreg_summary_header(x, bandwidth = bandwidth)
  .np_profile_print(x)
  cat(genOmitStr(bws))
  if (length(bws$tau) > 1L)
    cat("Tau values:", paste(format(bws$tau, trim = TRUE), collapse = ", "),
        "\n\n")

  cat("Dep. Var. Name:", paste(bws$ynames, collapse = ", "), "\n\n")
  .nplsqreg_bandwidth_display(bws)
  # Each quantile owns its bandwidth search, possibly with a shared pilot.
  children <- if (length(bws$tau) > 1L) bws[["tau.bws"]] else list(bws)
  for (i in seq_along(children)) {
    r <- children[[i]][["reg.bws"]]
    at <- .np_bw_lower_hits(r, r[["sumNum"]][["x"]], r[["icon"]])
    if (any(at))
      cat("Tau ", format(bws$tau[i], trim = TRUE), "  ",
          paste(r[["xnames"]][at], collapse = ", "), " [at lower search bound]\n", sep = "")
  }
  .nplsqreg_delta_objective_display(bws)
  .nplsqreg_degree_display(bws)

  if (bandwidth) {
    cat("\nRegression Type:", .nplsqreg_regression_type_label(bws))
    cat("\nBandwidth Selection Method:", bws$pmethod)
    if (!identical(bws$formula, NULL))
      cat("\nFormula:", paste(deparse(bws$formula), collapse = "\n"))
    cat("\nBandwidth Type:", bws$ptype)
    if (npRegressionHasExtendedNn(bws))
      cat("\nExtended NN: K above n-1 scales the saturated nearest-neighbor bandwidth")
  } else {
    cat(genRegEstStr(x))
  }
  cat(genBwKerStrs(rbw))
  cat(genTimingStr(x))
  cat("\n\n")
  invisible(x)
}

.nplsqreg_formula_response_name <- function(formula) {
  paste(deparse(stats::formula(formula)[[2L]]), collapse = "")
}

.nplsqreg_retain_formula_terms <- function(bws, formula, terms) {
  if (inherits(bws, "lsqregression")) {
    bws$bws <- .nplsqreg_retain_formula_terms(bws$bws, formula, terms)
    if (!is.null(bws$tau.fits))
      bws$tau.fits <- lapply(bws$tau.fits, .nplsqreg_retain_formula_terms,
                             formula = formula, terms = terms)
    return(bws)
  }
  bws$formula <- formula
  bws$terms <- terms
  if (!is.null(bws$tau.bws))
    bws$tau.bws <- lapply(bws$tau.bws, .nplsqreg_retain_formula_terms,
                          formula = formula, terms = terms)
  bws
}

.nplsqreg_set_response_name <- function(x, response.name, predictor.names = NULL) {
  x$ynames <- response.name
  labels <- list(ynames = response.name)
  if (!is.null(predictor.names)) {
    x$xnames <- predictor.names
    labels$xnames <- predictor.names
  }
  if (!is.null(x$reg.bws))
    x$reg.bws <- updateBwNameMetadata(labels, x$reg.bws)
  # The mean pilot models this response; the scale pilot models squared
  # residuals and retains its distinct response description. Retained sample
  # column names are left intact: they belong to the LSQ reuse identity check.
  if (!is.null(x$mean.fit)) {
    x$mean.fit$ynames <- response.name
    if (!is.null(predictor.names)) x$mean.fit$xnames <- predictor.names
    x$mean.fit$bws <- updateBwNameMetadata(labels, x$mean.fit$bws)
  }
  if (!is.null(predictor.names) && !is.null(x$scale.fit)) {
    x$scale.fit$xnames <- predictor.names
    x$scale.fit$bws <- updateBwNameMetadata(list(xnames = predictor.names), x$scale.fit$bws)
  }
  if (!is.null(x$bws))
    x$bws <- .nplsqreg_set_response_name(x$bws, response.name, predictor.names)
  if (!is.null(x$tau.bws))
    x$tau.bws <- lapply(x$tau.bws, .nplsqreg_set_response_name,
                        response.name = response.name, predictor.names = predictor.names)
  if (!is.null(x$tau.fits))
    x$tau.fits <- lapply(x$tau.fits, .nplsqreg_set_response_name,
                         response.name = response.name, predictor.names = predictor.names)
  x
}

.nplsqreg_tau_state_table <- function(x, digits = NULL) {
  bw.list <- if (!is.null(x$tau.bws)) {
    x$tau.bws
  } else if (!is.null(x$bws) && !is.null(x$bws$tau.bws)) {
    x$bws$tau.bws
  } else {
    NULL
  }
  if (is.null(bw.list))
    return(data.frame(tau = x$tau,
                      delta = as.numeric(x$delta),
                      objective = as.numeric(x$objective)))

  rows <- lapply(seq_along(bw.list), function(j) {
    one <- bw.list[[j]]
    rbw <- one$reg.bws
    dsearch <- rbw$degree.search
    data.frame(
      tau = as.numeric(x$tau[[j]]),
      delta = as.numeric(one$delta),
      objective = as.numeric(one$objective),
      regtype = if (is.null(rbw$regtype)) "" else rbw$regtype,
      degree = .nplsqreg_format_compact(rbw$degree, digits = digits),
      bwtype = if (is.null(rbw$type)) "" else rbw$type,
      bandwidth = .nplsqreg_format_compact(rbw$bw, digits = digits),
      search = if (!is.null(dsearch$mode)) dsearch$mode else "powell",
      nomad = isTRUE(rbw$nomad.shortcut$enabled),
      feval = if (is.null(rbw$num.feval)) NA_real_ else as.numeric(rbw$num.feval),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

print.lsqregressionbandwidth <- function(x, digits = NULL, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "print.lsqregressionbandwidth")
  cat("\nLocation-scale quantile regression bandwidth object\n", sep = "")
  if (length(x$tau) > 1L) {
    cat("Tau values: ", paste(format(x$tau, trim = TRUE), collapse = ", "),
        "\n", sep = "")
    cat("Tau search: ", if (is.null(x$tau.search)) "full" else x$tau.search,
        "\n\n", sep = "")
    print(.nplsqreg_tau_state_table(x, digits = digits), row.names = FALSE)
  } else {
    cat("Tau: ", format(x$tau, trim = TRUE),
        "  Delta: ", format(x$delta, trim = TRUE),
        "  Objective: ", format(x$objective, trim = TRUE), "\n\n", sep = "")
    print(x$reg.bws, digits = digits)
  }
  invisible(x)
}

summary.lsqregressionbandwidth <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "summary.lsqregressionbandwidth")
  .nplsqreg_summary_common(object, bandwidth = TRUE)
}

print.lsqregression <- function(x, digits = NULL, ...) {
  cat("\nLocation-scale quantile regression data: ", x$ntrain,
      " training points,",
      if (x$trainiseval) "" else paste(" and ", x$nobs,
                                       " evaluation points,", sep = ""),
      " in ", x$ndim, " variable(s)\n", sep = "")
  if (length(x$tau) > 1L) {
    cat("Tau values: ", paste(format(x$tau, trim = TRUE), collapse = ", "),
        "\n", sep = "")
    cat("Tau search: ", if (is.null(x$tau.search)) "full" else x$tau.search,
        "\n\n", sep = "")
    print(.nplsqreg_tau_state_table(x, digits = digits), row.names = FALSE)
  } else {
    cat("Tau: ", format(x$tau, trim = TRUE),
        "  Delta: ", format(x$delta, trim = TRUE),
        "  Objective: ", format(x$objective, trim = TRUE), "\n\n", sep = "")
    print(matrix(x$bw, ncol = x$ndim,
                 dimnames = list(paste(x$pscaling, ":", sep = ""),
                                 x$xnames)))
    cat(genRegEstStr(x$fit))
    cat(genBwKerStrs(x$reg.bws))
  }
  cat("\n\n")
  if (!missing(...))
    print(..., digits = digits)
  invisible(x)
}

summary.lsqregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "summary.lsqregression")
  .nplsqreg_summary_common(object, bandwidth = FALSE)
}

fitted.lsqregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "fitted.lsqregression")
  object$quantile
}

quantile.lsqregression <- function(x, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "quantile.lsqregression")
  x$quantile
}

se.lsqregression <- function(x) {
  .np_require_stored_se(x, x[["quanterr", exact = TRUE]], "nplsqreg",
                       expr = substitute(x))
}

.nplsqreg_residuals_unavailable <- function(x) {
  is.null(x) ||
    !length(x) ||
    (length(x) == 1L && (is.logical(x) || is.numeric(x)) && is.na(x))
}

residuals.lsqregression <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "residuals.lsqregression")
  if (length(object$tau) > 1L) {
    if (is.null(object$tau.fits) || length(object$tau.fits) != length(object$tau))
      stop("residuals are not available: vector nplsqreg object lacks per-tau fit state",
           call. = FALSE)
    resid.list <- lapply(object$tau.fits, function(z) z$resid)
    if (any(vapply(resid.list, .nplsqreg_residuals_unavailable, logical(1L))))
      stop("residuals are not available: refit with residuals=TRUE",
           call. = FALSE)
    out <- do.call(cbind, resid.list)
    colnames(out) <- .nplsqreg_tau_labels(object$tau)
    return(out)
  }

  if (.nplsqreg_residuals_unavailable(object$resid))
    stop("residuals are not available: refit with residuals=TRUE",
         call. = FALSE)
  object$resid
}

gradients.lsqregression <- function(x, se = FALSE,
                                    gradient.order = NULL, ...) {
  .np_reject_gradient_order_alias(substitute(list(...))[-1L],
                                  "gradients.lsqregression", suggest = TRUE)
  npRejectLegacyBooleanErrors(list(...), "gradients.lsqregression")
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "gradients.lsqregression")
  se <- npValidateScalarLogical(se, "se")
  gout <- if (!se) x$quantgrad else x$quantgerr
  if (is.null(gout) || (length(gout) == 1L && is.logical(gout) && is.na(gout)))
    .np_stop_missing_output(
      substitute(x), "nplsqreg",
      message = if (!se) "gradients are not available." else
        "gradient standard errors were not computed.",
      switches = if (!se) "gradients = TRUE" else "gradients = TRUE, se = TRUE")
  if (!is.null(gradient.order)) {
    fit.list <- if (inherits(x$fit, "npregression")) list(x$fit) else x$fit
    if (!is.list(fit.list) || !length(fit.list) ||
        !all(vapply(fit.list, inherits, logical(1L), "npregression"))) {
      stop("cannot validate requested gradient.order: fitted npregression state is unavailable",
           call. = FALSE)
    }
    lp.fit <- vapply(fit.list, function(fit) {
      bws <- fit[["bws", exact = TRUE]]
      identical(bws[["regtype", exact = TRUE]], "lp")
    }, logical(1L))
    if (any(lp.fit) && !all(lp.fit)) {
      stop("cannot validate requested gradient.order: fitted npregression states use inconsistent regression types",
           call. = FALSE)
    }
    if (all(lp.fit)) {
      ncon <- vapply(fit.list, function(fit) {
        bws <- fit[["bws", exact = TRUE]]
        as.integer(bws[["ncon", exact = TRUE]])
      }, integer(1L))
      if (any(ncon != ncon[[1L]])) {
        stop("cannot validate requested gradient.order: fitted npregression states use inconsistent continuous dimensions",
             call. = FALSE)
      }
      requested.order <- npValidateGlpGradientOrder(
        regtype = "lp",
        gradient.order = gradient.order,
        ncon = ncon[[1L]]
      )
      child.order <- lapply(fit.list, function(fit) {
        order <- fit[["gradient.order", exact = TRUE]]
        if (is.null(order))
          order <- rep.int(1L, ncon[[1L]])
        npValidateGlpGradientOrder(
          regtype = "lp",
          gradient.order = order,
          ncon = ncon[[1L]]
        )
      })
      stored.order <- x[["gradient.order", exact = TRUE]]
      if (is.null(stored.order))
        stored.order <- child.order[[1L]]
      stored.order <- npValidateGlpGradientOrder(
        regtype = "lp",
        gradient.order = stored.order,
        ncon = ncon[[1L]]
      )
      if (!all(vapply(child.order, identical, logical(1L), stored.order))) {
        stop("cannot validate requested gradient.order: stored lsqregression and child orders are inconsistent",
             call. = FALSE)
      }
      if (!identical(requested.order, stored.order)) {
        stop("requested gradient.order differs from the derivative order stored in this lsqregression object; refit or predict/evaluate with gradients=TRUE and the desired gradient.order",
             call. = FALSE)
      }
    }
    invisible(lapply(fit.list, function(fit)
      gradients(fit, se = se, gradient.order = gradient.order)))
  }
  gout
}

.nplsqreg_match_plot_tau <- function(requested, stored) {
  requested <- .nplsqreg_validate_tau_values(requested,
                                             allow.duplicates = TRUE)
  stored <- .nplsqreg_validate_tau_values(stored,
                                          allow.duplicates = TRUE)
  idx <- integer(length(requested))
  tol <- sqrt(.Machine$double.eps)
  for (j in seq_along(requested)) {
    hit <- which(abs(stored - requested[[j]]) <= tol)
    if (!length(hit))
      stop("plot tau values for nplsqreg must have been fitted; refit nplsqreg with the requested tau values before plotting",
           call. = FALSE)
    idx[[j]] <- hit[[1L]]
  }
  idx
}

.nplsqreg_plot_progress_target <- function(progress.target, tau.label,
                                           include.tau = TRUE) {
  if (!isTRUE(include.tau))
    return(progress.target)
  tau.label <- if (is.null(tau.label)) NULL else as.character(tau.label)[1L]
  if (is.null(tau.label) || !nzchar(tau.label) || is.na(tau.label))
    return(progress.target)
  progress.target <- if (is.null(progress.target)) NULL else as.character(progress.target)[1L]
  if (is.null(progress.target) || !nzchar(progress.target) || is.na(progress.target))
    return(tau.label)
  sprintf("%s, %s", tau.label, progress.target)
}

.np_plot_lsqregression_eval <- function(bws,
                                        txdat,
                                        tydat,
                                        exdat,
                                        tau = bws$tau,
                                        gradients = FALSE,
                                        need.errors = TRUE,
                                        gradient.order = 1L,
                                        .np.empty.report = NULL,
                                        ...) {
  .np_plot_activity_run(
    label = if (length(tau) == 1L) {
      "Computing location-scale quantile plot fit"
    } else {
      sprintf("Computing location-scale quantile plot fit (%d tau values)",
              length(tau))
    },
    expr = {
      tau <- .nplsqreg_validate_tau_values(tau, allow.duplicates = TRUE)
      gradients <- npValidateScalarLogical(gradients, "gradients")
      need.errors <- npValidateScalarLogical(need.errors, "need.errors")
      txdat <- toFrame(txdat)
      tydat <- as.numeric(toFrame(tydat)[[1L]])
      exdat <- toFrame(exdat)

      empty.state <- new.env(hash = FALSE, parent = emptyenv())
      empty.state$rows <- NULL
      capture.rows <- function(flags, labels = NULL) {
        empty.state$rows <- .npreg_merge_empty_rows(empty.state$rows, flags)
      }
      finish <- function(value) .npreg_publish_plot_rows(value, empty.state$rows,
        report = .np.empty.report, row.labels = row.names(exdat))
      fit.one <- function(one.bws, tau.i) {
        fit <- .np_plot_regression_eval(
          bws = one.bws$reg.bws,
          xdat = txdat,
          ydat = one.bws$qdat,
          exdat = exdat,
          gradients = gradients,
          gradient.order = gradient.order,
          need.asymptotic = need.errors,
          .np.empty.report = capture.rows
        )
        lsqregression(
          bws = one.bws,
          fit = fit,
          xeval = exdat,
          tau = tau.i,
          delta = one.bws$delta,
          quantile = fit$mean,
          quanterr = if (need.errors) fit$merr else rep.int(NA_real_, length(fit$mean)),
          quantgrad = if (gradients) fit$grad else NA,
          quantgerr = if (gradients && need.errors) fit$gerr else NA,
          ntrain = nrow(txdat),
          trainiseval = FALSE,
          gradients = gradients,
          se = need.errors,
          residuals = FALSE,
          resid = NA,
          call = NULL
        )
      }

      if (length(tau) == 1L) {
        idx.one <- .nplsqreg_match_plot_tau(tau, bws$tau)
        one.bws <- if (length(bws$tau) == 1L) bws else bws$tau.bws[[idx.one]]
        if (is.null(one.bws))
          stop("vector nplsqreg bandwidth object lacks per-tau bandwidth state",
               call. = FALSE)
        fit <- fit.one(one.bws, tau)
        return(finish(fit))
      }

      idx <- .nplsqreg_match_plot_tau(tau, bws$tau)
      if (is.null(bws$tau.bws) || length(bws$tau.bws) < max(idx))
        stop("vector nplsqreg bandwidth object lacks per-tau bandwidth state",
             call. = FALSE)
      fit.list <- lapply(seq_along(idx), function(j)
        fit.one(bws$tau.bws[[idx[[j]]]], tau[[j]]))
      sub.bws <- .nplsqreg_combine_bandwidths(
        bw.list = lapply(idx, function(i) bws$tau.bws[[i]]),
        tau = tau,
        tau.search = if (is.null(bws$tau.search)) "full" else bws$tau.search
      )
      fit <- .nplsqreg_combine_fits(
        fit.list = fit.list,
        tau = tau,
        bws = sub.bws,
        tau.search = if (is.null(bws$tau.search)) "full" else bws$tau.search,
        call = NULL
      )
      finish(fit)
    }
  )
}

.nplsqreg_predict_formula_newdata_to_exdat <- function(object, newdata) {
  tt <- object$bws[["terms", exact = TRUE]]
  if (is.null(tt))
    tt <- stats::terms(object$bws$formula)
  rhs <- stats::delete.response(tt)
  npValidateNewdataFormula(newdata, rhs, include.response = FALSE)
  mf <- do.call(.np_formula_model_frame, list(formula = rhs, data = newdata),
                envir = environment(tt))
  mf <- .np_formula_complete_training_frame(mf)
  list(exdat = mf[, .np_formula_term_names(attr(attr(mf, "terms"), "term.labels")), drop = FALSE],
       omit = attr(mf, "na.action"))
}

predict.lsqregression <- function(object, se.fit = FALSE, ..., tau = NULL) {
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  tau.index <- NULL
  if (!is.null(tau)) {
    tau <- .nplsqreg_validate_tau_values(tau)
    tau.index <- match(tau, object[["tau", exact = TRUE]])
    if (anyNA(tau.index))
      stop("requested 'tau' was not fitted; fit the missing quantile with nplsqreg() before predicting",
           call. = FALSE)
  }
  dots <- list(...)
  # Formula evaluation owns names and transformations; native exdat already
  # contains model coordinates. Reserve training slots for positional newdata.
  dots <- if (is.null(object$bws$formula))
    .np_match_native_args(dots, npreg.rbandwidth, c("txdat", "tydat")) else
    .np_match_native_args(dots, nplsqreg.formula, "data")
  defer.empty <- isTRUE(dots[[".np.defer.empty.rows", exact = TRUE]])
  dots$.np.defer.empty.rows <- NULL
  npRejectLegacyBooleanErrors(dots, "predict.lsqregression")
  if ("se" %in% names(dots))
    stop("predict.lsqregression() uses se.fit=, not se=", call. = FALSE)
  # Prepare the evaluation sample once, before splitting vector tau. The row
  # map belongs to this request, never to a previous external fit.
  retained.evaluation <- is.null(dots$exdat) && is.null(dots$newdata)
  eval.omit <- NULL
  if (!is.null(dots$exdat)) {
    prepared <- .nplsqreg_prepare_eval_data(dots$exdat)
    dots$exdat <- prepared$exdat
    eval.omit <- prepared$omit
    dots$newdata <- NULL
  } else if (!is.null(dots$newdata)) {
    prepared <- if (!is.null(object$bws$formula)) {
      .nplsqreg_predict_formula_newdata_to_exdat(object, dots$newdata)
    } else {
      .nplsqreg_prepare_eval_data(.np_native_newdata_parts(
        dots$newdata, list(exdat = object$bws$xnames), "predict.nplsqreg")$exdat)
    }
    dots$exdat <- prepared$exdat
    eval.omit <- prepared$omit
    dots$newdata <- NULL
  } else {
    eval.omit <- object$bws[["omit", exact = TRUE]]
  }
  finish <- function(out, flags = NULL, row.labels = NULL) {
    if (se.fit) {
      out$fit <- .nplsqreg_napredict_eval(eval.omit, out$fit)
      out$se.fit <- .nplsqreg_napredict_eval(eval.omit, out$se.fit)
    } else {
      out <- .nplsqreg_napredict_eval(eval.omit, out)
    }
    .npreg_finish_empty_rows(out, flags, omitted = eval.omit,
      defer = defer.empty, owner = "predict.nplsqreg", row.labels = row.labels)
  }
  if (length(object$tau) > 1L) {
    if (is.null(object$tau.fits) || length(object$tau.fits) != length(object$tau))
      stop("vector nplsqreg object lacks per-tau fit state", call. = FALSE)
    labels <- .nplsqreg_tau_labels(object$tau)
    prediction.fits <- object$tau.fits
    if (!is.null(tau.index)) {
      labels <- labels[tau.index]
      prediction.fits <- prediction.fits[tau.index]
    }
    empty.state <- new.env(hash = FALSE, parent = emptyenv())
    empty.state$rows <- NULL
    child.dots <- dots
    child.dots$.np.defer.empty.rows <- TRUE
    pred <- lapply(prediction.fits, function(one) {
      # The parent owns restoration once, including legacy children that did
      # not retain a training omission map of their own.
      if (retained.evaluation)
        one$bws <- .nplsqreg_record_omit(one$bws, NULL)
      value <- do.call(predict.lsqregression,
        c(list(object = one, se.fit = se.fit), child.dots))
      flags <- attr(value, ".np.empty.rows", exact = TRUE)
      empty.state$rows <- .npreg_merge_empty_rows(empty.state$rows, flags)
      if(!is.null(flags)) attr(value, ".np.empty.rows") <- NULL
      value
    })
    # Keep formula preparation and row restoration with the vector parent,
    # even when the request selects just one scalar child.
    if (!is.null(tau.index) && length(tau.index) == 1L)
      return(finish(pred[[1L]], empty.state$rows))
    if (se.fit) {
      fit <- do.call(cbind, lapply(pred, `[[`, "fit"))
      se.out <- do.call(cbind, lapply(pred, `[[`, "se.fit"))
      colnames(fit) <- labels
      colnames(se.out) <- labels
      out <- list(fit = fit, se.fit = se.out, df = pred[[1L]]$df,
                  residual.scale = setNames(vapply(pred, function(one)
                    one$residual.scale, numeric(1L)), labels))
      return(finish(out, empty.state$rows))
    }
    out <- do.call(cbind, pred)
    colnames(out) <- labels
    return(finish(out, empty.state$rows))
  }

  fit.args <- list(bws = object$reg.bws,
                   txdat = object$bws$xdat,
                   tydat = object$bws$qdat,
                   se = se.fit)
  if (!is.null(dots$exdat))
    fit.args$exdat <- dots$exdat
  fit.args <- c(fit.args, dots[setdiff(names(dots), c("newdata", "exdat"))])

  fit.args$.np.defer.empty.rows <- TRUE
  tr <- do.call(npreg, fit.args)
  out <- if (se.fit) {
    list(fit = fitted(tr), se.fit = se(tr),
         df = tr$nobs, residual.scale = .np_prediction_training_mse(
           object$fit, tr, dots))
  } else {
    fitted(tr)
  }
  finish(out, attr(tr, ".np.empty.rows", exact = TRUE),
         row.labels = row.names(tr$eval))
}

plot.lsqregression <- function(x, tau = NULL, gradients = FALSE,
                               data.overlay = NULL,
                               xlab = NULL, ylab = NULL, ylim = NULL, ..., shape = NULL) {
  if (!is.null(shape)) {
    # Preserve omission, including the difference between omitted and explicit NULL.
    formal.args <- list(tau = tau, gradients = gradients, data.overlay = data.overlay,
                        xlab = xlab, ylab = ylab, ylim = ylim)
    supplied <- intersect(names(formal.args), names(match.call()))
    args <- c(list(parent = x, shape = shape), list(...), formal.args[supplied])
    return(do.call(.np_quantile_shape_plot, .np_plot_literal_labels(args)))
  }
  plot.data.overlay <- data.overlay
  dots.call <- match.call(expand.dots = FALSE)$...
  .np_plot_validate_public_dots(
    dots.call,
    method = .np_plot_condbandwidth_engine,
    bws = x$bws,
    context = "plot.lsqregression"
  )
  dots <- .np_plot_normalize_public_dots(list(...),
                                         context = "plot.lsqregression",
                                         quantile.bws = if (length(if (is.null(tau)) x$tau else tau) == 1L) x$bws,
                                         allow_basic_local_envelope = TRUE)
  random.seed <- if (!is.null(dots$random.seed)) dots$random.seed else 42L
  dots$random.seed <- NULL
  gradient.alias <- dots[["gradient", exact = TRUE]]
  if (!is.null(gradient.alias)) {
    gradients <- gradient.alias
    dots[["gradient"]] <- NULL
  }
  gradients.alias <- dots[["gradients", exact = TRUE]]
  if (!is.null(gradients.alias)) {
    gradients <- gradients.alias
    dots[["gradients"]] <- NULL
  }
  gradients <- npValidateScalarLogical(gradients, "gradients")
  tau <- if (is.null(tau)) {
    x$tau
  } else {
    .nplsqreg_validate_tau_values(tau, allow.duplicates = FALSE)
  }

  if (is.null(plot.data.overlay)) {
    plot.data.overlay <- if (!is.null(dots$plot.data.overlay)) {
      dots$plot.data.overlay
    } else {
      !isTRUE(gradients)
    }
  }
  dots$plot.data.overlay <- NULL
  plot.data.overlay <- npValidateScalarLogical(plot.data.overlay,
                                               "plot.data.overlay")

  if (!is.null(xlab)) dots$xlab <- xlab
  if (!is.null(ylab)) dots$ylab <- ylab
  if (!is.null(ylim)) dots$ylim <- ylim

  args <- c(
    list(
      bws = x$bws,
      xdat = x$bws$xdat,
      ydat = toFrame(x$bws$ydat),
      quantreg = TRUE,
      tau = tau,
      gradients = gradients,
      plot.data.overlay = plot.data.overlay
    ),
    dots
  )
  family.request <- args[[".np.interval.request", exact = TRUE]]
  args$.np.interval.request <- NULL
  if (identical(args$plot.errors.method,"asymptotic") &&
      identical(args$plot.errors.center,"bias-corrected") &&
      isTRUE(family.request$interval %in% c("symmetric-sd","normal-sd")))
    args$plot.errors.boot.calibration <- "symmetric-sd"
  if (identical(args$plot.errors.method,"asymptotic") &&
      identical(family.request$interval,"smoothing-envelope"))
    args$plot.errors.boot.calibration <- "smoothing-envelope"
  if (isTRUE(args[["plot.behavior"]] %in% c("data", "plot-data")))
    attr(args, "np.plot.origin") <- list(version = 1L,
      supplied = .np_plot_data_supplied_names(setdiff(names(match.call())[-1L], "x")))
  attr(args, "np.family.interval") <- family.request
  strict.percentile <- identical(family.request[["interval"]], "percentile") &&
    identical(args[["plot.errors.center"]], "bias-corrected") &&
    identical(args[["plot.errors.method"]], "bootstrap")
  draw <- function(args) {
    publisher <- .npreg_plot_empty_publisher("plot.nplsqreg")
    args$.np.empty.report <- publisher$record
    .np_plot_spread_notice({
      value <- .npreg_finish_plot_call(
        .np_with_seed(random.seed, do.call(.np_plot_condbandwidth_engine, .np_plot_literal_labels(args))), publisher)
      .np_plot_data_finish(value, x$bws, args, .np_plot_condbandwidth_engine, random.seed)
    }, require.correction = strict.percentile,
       descriptive = .np_plot_descriptive_request(names(dots.call)))
  }
  if (isTRUE(family.request[["ordinary.bootstrap.sd"]])) {
    args$.ordinary.sd <- TRUE
    return(draw(args))
  }
  # A known shift and scale fix the transformed response. Keep the
  # empirical case law and include both regression and correction rows.
  if (identical(args[["plot.errors.method"]], "bootstrap") &&
      identical(args[["plot.errors.center"]], "bias-corrected") &&
      is.null(family.request[["interval"]]) && is.null(args[["bias.control"]]) &&
      is.null(args[["plot.errors.boot.calibration"]]) &&
      (is.null(args[["plot.errors.boot.method"]]) ||
       isTRUE(args[["plot.errors.boot.method"]] %in% c("inid", "wild"))) &&
      (is.null(args[["plot.errors.boot.nonfixed"]]) ||
       identical(args[["plot.errors.boot.nonfixed"]], "exact")) &&
      is.null(args[["plot.errors.boot.blocklen"]]) &&
      !isTRUE(args[["plot.bxp"]]) &&
      (is.null(args[["gradient.order"]]) || isTRUE(args[["gradient.order"]] == 1L))) {
    b <- x[["bws"]]
    r <- b[["reg.bws"]]
    cl <- b[["call"]]
    if (isTRUE(length(tau) == 1L && tau == .5 && length(b[["tau"]]) == 1L &&
               b[["tau"]] == .5 && r[["ncon"]] == 1L && r[["nord"]] == 0L &&
               r[["nuno"]] == 0L && r[["type"]] == "fixed" &&
               r[["regtype"]] == "ll" && r[["ckertype"]] == "gaussian" &&
               r[["ckerorder"]] == 2L && r[["ckerbound"]] == "none") &&
        is.call(cl) && identical(cl[["bandwidth.compute"]], FALSE) &&
        .np_plot_lsq_fixed_target(b)) {
      if (identical(args[["plot.errors.boot.method"]], "wild")) {
        if (!is.null(family.request) && !"interval" %in% family.request[["supplied"]] &&
            !isTRUE(r[["scaling"]]) && .np_plot_lsq_wild_response(b))
          attr(args[["bws"]][["reg.bws"]], "np.plot.wild.correction") <- TRUE
        return(draw(args))
      }
      if (identical(args[["plot.errors.type"]], "pmzsd") ||
          !.np_plot_lsq_auto_fixed(b, args, family.request)) return(draw(args))
      candidate <- args
      candidate$plot.errors.boot.calibration <- "symmetric-sd"
      if (is.null(candidate[["plot.errors.type"]])) candidate$plot.errors.type <- "pointwise"
      return(draw(candidate))
    }
  }
  strict.sd <- identical(family.request[["interval"]], "sd")
  mixed <- .np_mixed_median_request(x$bws, args, family.request)
  if (!mixed && !.np_plot_lsq_profile_default(x$bws, args, family.request, gradients)) {
    if (strict.sd) {
      if (!identical(args[["plot.errors.method"]], "asymptotic") ||
          !.np_plot_lsq_profile_target(x$bws, tau, gradients))
        stop("interval='sd' requires an eligible joint location-scale median profile.", call.=FALSE)
      args$plot.errors.boot.calibration <- "symmetric-sd"
    }
    return(draw(args))
  }

  candidate <- args
  candidate$plot.errors.boot.calibration <- if (mixed) "mixed-profile" else if (identical(family.request$interval,"percentile"))
    "profile-percentile" else "profile-pairs"
  # Complete all proposed median intervals before painting a panel.
  # Preserve the original request and start its own scoped random stream
  # if the additional, mandatory pilot cannot be identified.
  decline <- function(e) {
    reason <- paste0("[",e$role,"] ",conditionMessage(e))
    warning(if (mixed && .np_plot_lsq_fixed_target(x$bws)) "The joint supplied-shift interval is unavailable. " else
              "The joint fitted-shift interval is unavailable. ", reason,
            "\nUsing the ordinary bootstrap, which omits correction uncertainty.",
            call. = FALSE)
    result <- withVisible(draw(args))
    value <- result$value
    if (inherits(value, "np_plot_data")) {
      for (i in seq_along(value$inference)) {
        info <- value$inference[[i]]
        info$selection_reason <- reason
        info$conditioning <- paste(c(info[["conditioning"]],
          "Joint shift correction unavailable.", reason), collapse = " ")
        value$inference[[i]] <- info
      }
    }
    if (result$visible) value else invisible(value)
  }
  if (strict.sd || strict.percentile) return(draw(candidate))
  tryCatch(draw(candidate), np_lsq_profile_unavailable=decline)
}

compute.bootstrap.errors.lsqregressionbandwidth <-
  function(xdat, ydat,
           exdat, eydat,
           cdf,
           quantreg,
           tau,
           gradients,
           gradient.index,
           gradient.order = 1L,
           slice.index,
           plot.errors.boot.method,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           progress.target = NULL,
           ...,
           .ordinary.sd = FALSE,
           plot.errors.boot.wild = "mammen",
           bws) {
    if (!isTRUE(quantreg))
      stop("location-scale quantile bootstrap requires quantreg=TRUE",
           call. = FALSE)
    tau <- .nplsqreg_validate_tau_values(tau, allow.duplicates = TRUE)
    idx <- .nplsqreg_match_plot_tau(tau, bws$tau)
    if (length(bws$tau) > 1L &&
        (is.null(bws$tau.bws) || length(bws$tau.bws) < max(idx)))
      stop("vector nplsqreg bandwidth object lacks per-tau bandwidth state",
           call. = FALSE)
    if (length(idx) == 1L) {
      one <- if (length(bws$tau) == 1L) bws else bws$tau.bws[[idx[[1L]]]]
      out <- compute.bootstrap.errors.rbandwidth(
        .ordinary.sd = .ordinary.sd,
        xdat = xdat,
        ydat = one$qdat,
        exdat = exdat,
        gradients = gradients,
        gradient.order = gradient.order,
        slice.index = slice.index,
        plot.errors.boot.method = plot.errors.boot.method,
        plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
        plot.errors.boot.wild = plot.errors.boot.wild,
        plot.errors.boot.blocklen = plot.errors.boot.blocklen,
        plot.errors.boot.num = plot.errors.boot.num,
        plot.errors.center = plot.errors.center,
        plot.errors.type = plot.errors.type,
        plot.errors.alpha = plot.errors.alpha,
        progress.target = .nplsqreg_plot_progress_target(
          progress.target = progress.target,
          tau.label = .npqreg_tau_labels(tau)[[1L]],
          include.tau = length(tau) > 1L || length(bws$tau) > 1L
        ),
        bws = one$reg.bws
      )
      if (.ordinary.sd)
        out$inference$conditioning <- "Transformed-response bootstrap at the fitted shift, scale and bandwidth"
      return(out)
    }

    tau.labels <- .npqreg_tau_labels(tau)
    one.out <- lapply(seq_along(idx), function(j) {
      one <- bws$tau.bws[[idx[[j]]]]
      compute.bootstrap.errors.rbandwidth(
        xdat = xdat,
        ydat = one$qdat,
        exdat = exdat,
        gradients = gradients,
        gradient.order = gradient.order,
        slice.index = slice.index,
        plot.errors.boot.method = plot.errors.boot.method,
        plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
        plot.errors.boot.wild = plot.errors.boot.wild,
        plot.errors.boot.blocklen = plot.errors.boot.blocklen,
        plot.errors.boot.num = plot.errors.boot.num,
        plot.errors.center = plot.errors.center,
        plot.errors.type = plot.errors.type,
        plot.errors.alpha = plot.errors.alpha,
        progress.target = .nplsqreg_plot_progress_target(
          progress.target = progress.target,
          tau.label = tau.labels[[j]]
        ),
        bws = one$reg.bws
      )
    })

    boot.err <- array(
      NA_real_,
      dim = c(nrow(exdat), 3L, length(tau)),
      dimnames = list(NULL, c("lower", "upper", "center"), tau.labels)
    )
    boot.all.err <- vector("list", length(tau))
    names(boot.all.err) <- tau.labels
    for (j in seq_along(one.out)) {
      boot.err[, , j] <- one.out[[j]]$boot.err
      boot.all.err[[j]] <- one.out[[j]]$boot.all.err
    }
    list(boot.err = boot.err, bxp = list(), boot.all.err = boot.all.err)
  }
