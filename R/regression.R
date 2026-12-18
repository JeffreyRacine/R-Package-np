npregression <- 
    function(bws, eval, mean, merr = NULL, grad = NULL, gerr = NULL,
             resid = NA,
             ntrain, trainiseval = FALSE, se = TRUE,
             gradients = FALSE, residuals = FALSE,
             gradient.order = NULL,
             xtra = rep(NA, 6),
             rows.omit = NA,
             train.rows.omit = NULL,
             eval.rows.omit = NULL,
             timing = NA,
             total.time = NA,
             optim.time = NA,
             fit.time = NA){

        if (missing(bws) || missing(eval) || missing(ntrain))
            stop("improper invocation of npregression constructor")

        if (length(rows.omit) == 0)
            rows.omit <- NA
        if (is.null(train.rows.omit) || length(train.rows.omit) == 0)
            train.rows.omit <- NA
        if (is.null(eval.rows.omit) || length(eval.rows.omit) == 0)
            eval.rows.omit <- NA

        d <- list(
            bw = bws$bw,
            bws = bws,
            pregtype = bws$pregtype,
            xnames = bws$xnames,
            ynames = bws$ynames,
            nobs = dim(eval)[1],
            ndim = bws$ndim,
            nord = bws$nord,
            nuno = bws$nuno,
            ncon = bws$ncon,
            pscaling = bws$pscaling,
            ptype = bws$ptype,
            pckertype = bws$pckertype,
            pukertype = bws$pukertype,
            pokertype = bws$pokertype,
            eval = eval,
            mean = mean,
            merr = merr,
            grad = grad,
            gerr = gerr,
            resid = resid,
            ntrain = ntrain,
            trainiseval = trainiseval,
            se = se,
            gradients = gradients,
            gradient.order = gradient.order,
            residuals = residuals,
            R2 = xtra[1],
            MSE = xtra[2],
            MAE = xtra[3],
            MAPE = xtra[4],
            CORR = xtra[5],
            SIGN = xtra[6],
            rows.omit = rows.omit,
            nobs.omit = if (identical(rows.omit, NA)) 0 else length(rows.omit),
            train.rows.omit = train.rows.omit,
            train.nobs.omit = if (identical(train.rows.omit, NA)) 0 else length(train.rows.omit),
            eval.rows.omit = eval.rows.omit,
            eval.nobs.omit = if (identical(eval.rows.omit, NA)) 0 else length(eval.rows.omit),
            timing = timing,
            total.time = total.time,
            optim.time = optim.time,
            fit.time = fit.time)

        class(d) <- "npregression"

        return(d)
    }

print.npregression <- function(x, digits=NULL, ...){
  if (!is.null(x[["shape", exact = TRUE]])) .np_shape_print(x$shape)
  cat("\nRegression Data: ", x$ntrain, " training points,",
      if (x$trainiseval) "" else paste(" and ", x$nobs," evaluation points,",
                                      sep=""),
      " in ",x$ndim," variable(s)\n",sep="")

  printSearchParameterSummary(x$bw, x$xnames, x$bws, vari = "x",
                              fallback.label = paste(x$pscaling, ":", sep = ""),
                              digits = digits)
  
  cat(genRegEstStr(x))
  cat(genBwKerStrs(x$bws))
  
  cat("\n\n")
  if(!missing(...))
    print(...,digits=digits)
  invisible(x)
}

fitted.npregression <- function(object, ...){
 object$mean 
}
residuals.npregression <- function(object, ...) {
 if(object$residuals) {
   return(object$resid)
 } else {
   call.residuals <- function() npreg(bws = object$bws, se = FALSE,
                                      residuals = TRUE)$resid
   if (.npRmpi_has_active_slave_pool(comm = 1L) ||
       isTRUE(.npRmpi_autodispatch_called_from_bcast())) {
     return(call.residuals())
   }
   return(.npRmpi_with_local_regression(call.residuals()))
 }
}
se.npregression <- function(x) {
  .np_shape_guard(x)
  if (!isTRUE(x$se) || is.null(x$merr))
    .np_stop_missing_output(substitute(x), "npreg")
  x$merr
}
# The bandwidth object alone cannot recover an external evaluation grid.
.np_regression_gradient_hint <- function(x, expr, se, order, explicit = FALSE) {
  switches <- "gradients = TRUE"
  if (length(order)) {
    value <- paste0(as.integer(order), "L", collapse = ", ")
    if (length(order) > 1L)
      value <- paste0("c(", value, ")")
    switches <- paste0(switches, ", gradient.order = ", value)
  }
  if (se)
    switches <- paste0(switches, ", se = TRUE")

  external <- identical(x[["trainiseval", exact = TRUE]], FALSE)
  if (!external && !explicit)
    return(.np_se_refit_hint(expr, "npreg", switches))

  paste0("Repeat npreg() with the fitted bandwidth object as bws",
         if (external) ", the original newdata or exdat",
         " and the same training inputs and na.action. ",
         if (explicit)
           "Specify the desired gradient.order in npreg(). For the original order, use "
         else "Use ",
         switches, ".")
}

gradients.npregression <- function(x, se = FALSE, gradient.order = NULL, ...) {
  .np_shape_guard(x)
  if (...length()) {
    dots.call <- substitute(list(...))[-1L]
    .np_check_stored_gradient_dots(dots.call, "gradients.npregression")
    # Inspect names before the legacy check evaluates the arguments.
    supplied <- names(dots.call)
    if ("order" %in% supplied)
      stop("gradients.npregression() does not accept 'order'. Use 'gradient.order' to identify the stored derivative order.",
           call. = FALSE)
    if ("se.fit" %in% supplied)
      stop("gradients.npregression() does not accept 'se.fit'. Use 'se' for gradient standard errors.",
           call. = FALSE)
  }
  npRejectLegacyBooleanErrors(list(...), "gradients.npregression")
  se <- npValidateScalarLogical(se, "se")
  gout <- if (!se) x$grad else x$gerr
  if (is.null(gout) || (length(gout) == 1L && is.logical(gout) && is.na(gout)))
    stop(if (se) "gradient standard errors were not computed. " else
           "gradients are not available. ",
         .np_regression_gradient_hint(x, substitute(x), se,
                                      x[["gradient.order", exact = TRUE]],
                                      explicit = !missing(gradient.order)),
         call. = FALSE)

  if (x$bws$regtype %in% c("lc", "ll") && !is.null(gradient.order)) {
    npValidateFirstDerivativeOrder(
      regtype = x$bws$regtype,
      gradient.order = gradient.order,
      ncon = x$bws$ncon,
      where = "gradients.npregression"
    )
  }
  if (isTRUE(x$bws$ncon == 0L)) {
    if (!is.null(gradient.order)) {
      npValidateCategoricalFirstDifferenceGradientOrder(
        gradient.order = gradient.order,
        where = "gradients.npregression"
      )
    }
    return(gout)
  }
  if (!identical(x$bws$regtype, "lp") || is.null(gradient.order))
    return(gout)

  if (!is.matrix(gout))
    return(gout)

  gorder <- npValidateGlpGradientOrder(regtype = x$bws$regtype,
                                       gradient.order = gradient.order,
                                       ncon = x$bws$ncon)
  stored.order <- x$gradient.order
  if (is.null(stored.order) && x$bws$ncon > 0L)
    stored.order <- rep.int(1L, x$bws$ncon)
  stored.order <- npValidateGlpGradientOrder(regtype = x$bws$regtype,
                                             gradient.order = stored.order,
                                             ncon = x$bws$ncon)
  available <- npGlpGradientAvailability(
    regtype.engine = x$bws$regtype,
    degree.engine = x$bws$degree,
    gradient.order = gorder,
    ncon = x$bws$ncon,
    where = "gradients.npregression"
  )
  if (!any(available) && (x$bws$nuno + x$bws$nord == 0L)) {
    npStopGlpGradientNoneAvailable(
      where = "gradients.npregression",
      action = "return",
      degree.engine = x$bws$degree,
      gradient.order = gorder,
      available = available,
      con.names = x$bws$xnames[x$bws$icon]
    )
  }
  if (any(!available)) {
    npWarnGlpGradientPartialAvailability(
      where = "gradients.npregression",
      degree.engine = x$bws$degree,
      gradient.order = gorder,
      available = available,
      con.names = x$bws$xnames[x$bws$icon]
    )
  }
  if (length(gorder)) {
    defined.request <- available
    if (any(defined.request & (gorder != stored.order))) {
      stop("requested gradient.order differs from the derivative order stored in this npregression object. ",
           .np_regression_gradient_hint(x, substitute(x), se, gorder),
           call. = FALSE)
    }
  }

  gout.masked <- gout
  cont.idx <- which(x$bws$icon)
  if (length(cont.idx)) {
    drop.idx <- cont.idx[!available]
    if (length(drop.idx))
      gout.masked[, drop.idx] <- NA_real_
  }
  gout.masked
}
.npreg_explicit_eval_exclude <- function(dots) {
  if (sum(names(dots) %in% "na.action") != 1L)
    return(FALSE)
  action <- dots[["na.action", exact = TRUE]]
  identical(action, stats::na.exclude) || identical(action, "na.exclude")
}

.npreg_eval_omit_indices <- function(omit, rows = NULL) {
  if (is.null(omit) || !length(omit) ||
      (length(omit) == 1L && is.na(omit)))
    return(integer(0L))
  if (!is.numeric(omit) || anyNA(omit) || any(!is.finite(omit)) ||
      any(omit != trunc(omit)) || any(omit < 1) || anyDuplicated(omit) ||
      (!is.null(rows) && any(omit > rows)))
    stop("invalid regression evaluation omission metadata", call. = FALSE)
  out <- as.integer(omit)
  names(out) <- names(omit)
  out[order(out)]
}

.npreg_compose_eval_omissions <- function(frame.omit, native.omit,
                                         frame.rows, compact.rows) {
  native.omit <- .npreg_eval_omit_indices(native.omit, frame.rows)
  if (length(frame.rows) != 1L || !is.finite(frame.rows) ||
      frame.rows != compact.rows + length(native.omit))
    stop("inconsistent regression evaluation row counts", call. = FALSE)
  frame.omit <- .npreg_eval_omit_indices(frame.omit)
  full.rows <- frame.rows + length(frame.omit)
  frame.omit <- .npreg_eval_omit_indices(frame.omit, full.rows)
  if (!length(frame.omit))
    return(native.omit)
  if (!length(native.omit))
    return(frame.omit)
  kept <- seq_len(full.rows)[-frame.omit]
  mapped <- kept[native.omit]
  names(mapped) <- names(native.omit)
  omitted <- c(frame.omit, mapped)
  omitted[order(omitted)]
}

.npreg_restore_eval_exclude <- function(object, fields = c("mean", "merr")) {
  omitted <- .npreg_eval_omit_indices(
    object[["eval.rows.omit", exact = TRUE]])
  if (!length(omitted))
    return(object)
  compact.rows <- object[["nobs", exact = TRUE]]
  if (length(compact.rows) != 1L || !is.finite(compact.rows) ||
      compact.rows < 1 || compact.rows != trunc(compact.rows))
    stop("invalid regression evaluation row count", call. = FALSE)
  full.rows <- compact.rows + length(omitted)
  omitted <- .npreg_eval_omit_indices(omitted, full.rows)
  action <- structure(omitted, class = "exclude")
  for (field in fields) {
    value <- object[[field, exact = TRUE]]
    if (is.null(value) || NROW(value) == full.rows)
      next
    if (NROW(value) != compact.rows)
      stop(sprintf("inconsistent regression evaluation rows in '%s'", field),
           call. = FALSE)
    object[[field]] <- stats::napredict(action, value)
  }
  # The certificate follows gradient rows, not a mean-only prediction
  # extraction whose gradients remain compact.
  if ("grad" %in% fields) {
    certificate <- attr(object, ".np.gradient.structural.zero", exact = TRUE)
    if (!is.null(certificate)) {
      gradient <- object[["grad", exact = TRUE]]
      if (!is.matrix(certificate) || !is.logical(certificate) ||
          is.null(gradient) || NCOL(certificate) != NCOL(gradient))
        stop("invalid regression structural-zero certificate", call. = FALSE)
      if (NROW(certificate) != full.rows) {
        if (NROW(certificate) != compact.rows)
          stop("inconsistent regression evaluation rows in structural-zero certificate",
               call. = FALSE)
        attr(object, ".np.gradient.structural.zero") <-
          stats::napredict(action, certificate)
      }
    }
  }
  object
}

predict.npregression <- function(object, se.fit = FALSE, ...) {
  .np_profile_enabled()
  if (!is.null(object[["shape", exact = TRUE]])) return(.np_shape_predict(object, se.fit, ...))
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  dots <- list(...)
  npRejectLegacyBooleanErrors(dots, "predict.npregression")
  if ("se" %in% names(dots))
    stop("predict.npregression uses 'se.fit', not 'se'", call. = FALSE)
  has.formula.route <- !is.null(object$bws$formula)
  if (!has.formula.route)
    dots <- .np_match_native_args(dots, npreg.rbandwidth,
                                  c("txdat", "tydat"))

  if (!is.null(dots$exdat) && !is.null(dots$newdata)) {
    dots$newdata <- NULL
  } else if (!has.formula.route && is.null(dots$exdat) && !is.null(dots$newdata)) {
    dots$exdat <- .np_native_newdata_parts(
      dots$newdata, list(exdat = object$bws$xnames), "predict")$exdat
    dots$newdata <- NULL
  }

  call.predict <- function() do.call(
    npreg,
    c(list(bws = object$bws, se = se.fit), dots)
  )
  tr <- if (.npRmpi_has_active_slave_pool(comm = 1L) ||
       isTRUE(.npRmpi_autodispatch_called_from_bcast())) {
    call.predict()
  } else {
    .npRmpi_with_local_regression(call.predict())
  }
  if (.npreg_explicit_eval_exclude(dots) && !isTRUE(tr$trainiseval))
    tr <- .npreg_restore_eval_exclude(
      tr, fields = c("mean", if (se.fit) "merr"))
  if (se.fit) {
    # Reuse known training scores only; never add a fit to recover metadata.
    unnamed.args <- is.null(names(dots)) && length(dots) > 0L ||
      any(is.na(names(dots)) | !nzchar(names(dots)))
    alternate.outcomes <- unnamed.args || any(!is.na(pmatch(names(dots), "eydat", duplicates.ok = TRUE)))
    training.override <- unnamed.args || any(!is.na(pmatch(
      names(dots), c("data", "txdat", "tydat", "subset", "na.action",
                     ".np.formula.state"), duplicates.ok = TRUE)))
    mse.owner <- if (isTRUE(tr[["trainiseval", exact = TRUE]]) && !alternate.outcomes) {
      tr
    } else if (!training.override && isTRUE(object[["trainiseval", exact = TRUE]])) {
      object
    } else NULL
    residual.scale <- NA_real_
    if (!is.null(mse.owner)) {
      owner.call <- mse.owner[["call", exact = TRUE]]
      if (is.call(owner.call)) {
        score.args <- c(names(owner.call), names(owner.call[["..."]]))
        # trainiseval describes X locations; explicit eydat can still change MSE.
        score.args <- score.args[!is.na(score.args) & nzchar(score.args)]
        if (!any(!is.na(pmatch(score.args, "eydat", duplicates.ok = TRUE))))
          residual.scale <- mse.owner[["MSE", exact = TRUE]]
      }
    }
    return(list(fit = fitted(tr), se.fit = se(tr),
                df = tr$nobs, residual.scale = residual.scale))
  } else
    return(fitted(tr))
}

summary.npregression <- function(object, ...) {
  if (!is.null(object[["shape", exact = TRUE]])) .np_shape_print(object$shape)
  cat("\nRegression Data: ", object$ntrain, " training points,",
      if (object$trainiseval) "" else paste(" and ", object$nobs," evaluation points,",
                                      sep=""),
      " in ",object$ndim," variable(s)\n",sep="")

  cat(genOmitStr(object))

  printSearchParameterSummary(object$bw, object$xnames, object$bws, vari = "x",
                              fallback.label = paste(object$pscaling, ":", sep = ""))

  cat(genRegEstStr(object))
  cat(.np_profile_text(object))
  cat(genGofStr(object))

  cat(genBwKerStrs(object$bws))
  cat(genTimingStr(object))
  cat('\n\n')  
}
