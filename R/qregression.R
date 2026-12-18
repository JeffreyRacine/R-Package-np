qregression <- 
    function(bws, xeval, tau, quantile, quanterr = NA, quantgrad = NA, quantgerr = NA, ntrain, trainiseval = FALSE, gradients = FALSE,
             timing = NA, total.time = NA, optim.time = NA, fit.time = NA, se = TRUE,
             fit.controls = NULL, train.rows.omit = NULL, eval.rows.omit = NULL){

        if (missing(bws) || missing(xeval) || missing(tau) || missing(quantile) || missing(ntrain))
            stop("improper invocation of qregression constructor")

        train.rows.omit <- as.vector(train.rows.omit)
        eval.rows.omit <- as.vector(eval.rows.omit)
        rows.omit <- if (trainiseval) train.rows.omit else eval.rows.omit
        d <- list(
            xbw = bws$xbw,
            ybw = bws$ybw,
            bws = bws,
            xnames = bws$xnames,
            ynames = bws$ynames,
            nobs = nrow(xeval),
            xndim = bws$xndim,
            yndim = bws$yndim,
            xnord = bws$xnord,
            xnuno = bws$xnuno,
            xncon = bws$xncon,
            ynord = bws$ynord,
            ynuno = bws$ynuno,
            yncon = bws$yncon,
            pscaling = bws$pscaling,
            ptype = bws$ptype,
            pcxkertype = bws$pcxkertype,
            puxkertype = bws$puxkertype,
            poxkertype = bws$poxkertype,
            pcykertype = bws$pcykertype,
            puykertype = bws$puykertype,
            poykertype = bws$poykertype,
            xeval = xeval,
            tau = tau,
            quantile = quantile,
            quanterr = quanterr,
            quantgrad = quantgrad,
            quantgerr = quantgerr,
            ntrain = ntrain,
            trainiseval = trainiseval,
            gradients = gradients,
            se = se,
            fit.controls = fit.controls,
            rows.omit = rows.omit,
            nobs.omit = length(rows.omit),
            train.rows.omit = train.rows.omit,
            train.nobs.omit = length(train.rows.omit),
            eval.rows.omit = eval.rows.omit,
            eval.nobs.omit = length(eval.rows.omit),
            timing = timing, total.time = total.time,
            optim.time = optim.time, fit.time = fit.time)

        class(d) <- "qregression"

        reset <- get0(".npRmpi_npqreg_reset_worker_comm_state",
                      envir = asNamespace("npRmpi"),
                      inherits = FALSE)
        if (is.function(reset) &&
            !isTRUE(getOption("npRmpi.local.regression.mode", FALSE)))
            reset(comm = 1L)

        return(d)
    }

print.qregression <- function(x, digits=NULL, ...){
  cat("\nQuantile regression data: ", x$ntrain, " training points,",
      if (x$trainiseval) "" else paste(" and ", x$nobs, " evaluation points,\n", sep=""),
      " in ", x$xndim + x$yndim, " variable(s)",
      "\n(", x$yndim, " dependent variable(s), and ", x$xndim, " explanatory variable(s))\n\n",
      sep="")
  if (length(x$tau) > 1L)
    cat("Tau values:", paste(format(x$tau, trim = TRUE), collapse = ", "), "\n\n")
  printSearchParameterSummary(x$ybw, x$ynames, x$bws, vari = "y",
                              role = "Dependent",
                              fallback.label = paste("Dep. Var. ", x$pscaling, ":", sep = ""),
                              digits = digits)

  printSearchParameterSummary(x$xbw, x$xnames, x$bws, vari = "x",
                              role = "Explanatory",
                              fallback.label = paste("Exp. Var. ", x$pscaling, ":", sep = ""),
                              digits = digits)

  cat(genRegEstStr(x))
  cat(genBwKerStrs(x$bws))
  
  cat("\n\n")
  if(!missing(...))
    print(...,digits=digits)
  invisible(x)
}

fitted.qregression <- function(object, ...){
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "fitted.qregression")
 object$quantile 
}
quantile.qregression <- function(x, ...){
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "quantile.qregression")
  x$quantile
}
.npqreg_predict_newdata_to_exdat <- function(object, newdata) {
  if (!is.null(object$bws$formula)) {
    npValidateNewdataFormula(newdata, .np_formula_conditional_rhs_terms(object$bws),
                            include.response = FALSE)
    return(newdata)
  }
  .np_native_newdata_parts(
    newdata, list(exdat = object$bws$xnames), "predict.npqreg")$exdat
}

.npqreg_replay_controls <- function(object, dots) {
  controls <- object[["fit.controls", exact = TRUE]]
  for (name in c("tol", "small", "itmax")) {
    if (!(name %in% names(dots)) && !is.null(controls[[name, exact = TRUE]]))
      dots[[name]] <- controls[[name, exact = TRUE]]
  }
  dots
}

predict.qregression <- function(object, se.fit = FALSE, ...) {
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  dots <- list(...)
  if ("se" %in% names(dots) &&
      !identical(npValidateScalarLogical(dots[["se"]], "se"), se.fit))
    stop("conflicting 'se' and 'se.fit' requests; use se.fit to request prediction standard errors",
         call. = FALSE)
  dots[["se"]] <- se.fit
  dots <- .npqreg_replay_controls(object, dots)
  has.formula.route <- !is.null(object$bws$formula)
  if (!has.formula.route)
    dots <- .np_match_native_args(dots, npqreg.condbandwidth,
                                  c("txdat", "tydat"))

  if (!is.null(dots$exdat) && !is.null(dots$newdata))
    dots$newdata <- NULL
  if (has.formula.route) {
    # Native exdat already contains model coordinates. Only raw newdata
    # belongs to the formula validation/transformation owner.
    if (!is.null(dots$newdata)) {
      dots$newdata <- .npqreg_predict_newdata_to_exdat(object, dots$newdata)
    }
  } else {
    if (!is.null(dots$newdata) && is.null(dots$exdat))
      dots$newdata <- .npqreg_predict_newdata_to_exdat(object, dots$newdata)
    if (is.null(dots$exdat) && !is.null(dots$newdata)) {
      dots$exdat <- dots$newdata
      dots$newdata <- NULL
    }
  }
  if (is.null(dots$tau))
    dots$tau <- object$tau
  dots[[".np_conditional_cat_se_demand"]] <- FALSE
  tr <- do.call(npqreg, c(list(bws = object$bws), dots))
  if(se.fit)
    return(list(fit = fitted(tr), se.fit = se(tr), 
                df = tr$nobs, residual.scale = NA))
  else
    return(fitted(tr))
}

.npqreg_refit_tau <- function(x) {
  tau <- x[["tau", exact = TRUE]]
  if (!is.null(tau))
    paste0("tau = ", paste(deparse(tau), collapse = ""))
}

se.qregression <- function(x) {
  .np_require_stored_se(x, x[["quanterr", exact = TRUE]], "npqreg",
                       what = "quantile standard errors", expr = substitute(x),
                       data.hint = .npqreg_refit_tau(x))
}
gradients.qregression <- function(x, se = FALSE, ...) {
  .np_reject_gradient_order_alias(substitute(list(...))[-1L],
                                  "gradients.qregression")
  npRejectLegacyBooleanErrors(list(...), "gradients.qregression")
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "gradients.qregression")
  se <- npValidateScalarLogical(se, "se")
  if (se) {
    value <- x[["quantgerr", exact = TRUE]]
    if (length(value) == 1L && is.logical(value) && is.na(value))
      value <- NULL
    return(.np_require_stored_se(
      x, value, "npqreg",
      what = "quantile gradient standard errors", expr = substitute(x),
      switches = "gradients = TRUE, se = TRUE",
      data.hint = .npqreg_refit_tau(x)
    ))
  }
  gout <- x[["quantgrad", exact = TRUE]]
  if (is.null(gout) || (length(gout) == 1L && is.logical(gout) && is.na(gout)))
    stop(paste("gradients are not available.",
               .np_se_refit_hint(substitute(x), "npqreg", "gradients = TRUE",
                                 data.hint = .npqreg_refit_tau(x))),
         call. = FALSE)
  gout
}

summary.qregression <- function(object, ...) {
  .np_profile_print(object)
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "summary.qregression")
  cat("\nQuantile Regression Data: ", object$ntrain, " training points,",
      if (object$trainiseval) "" else paste(" and ", object$nobs, " evaluation points,\n", sep=""),
      " in ", object$xndim + object$yndim, " variable(s)",
      "\n(", object$yndim, " dependent variable(s), and ", object$xndim, " explanatory variable(s))\n\n",
      sep="")

  cat(genOmitStr(object))
  if (length(object$tau) > 1L)
    cat("Tau values:", paste(format(object$tau, trim = TRUE), collapse = ", "), "\n\n")

  printSearchParameterSummary(object$ybw, object$ynames, object$bws, vari = "y",
                              role = "Dependent",
                              fallback.label = paste("Dep. Var. ", object$pscaling, ":", sep = ""))

  printSearchParameterSummary(object$xbw, object$xnames, object$bws, vari = "x",
                              role = "Explanatory",
                              fallback.label = paste("Exp. Var. ", object$pscaling, ":", sep = ""))

  cat(genRegEstStr(object))
  cat(genBwKerStrs(object$bws))
  cat(genTimingStr(object))
  
  cat("\n\n")
}
