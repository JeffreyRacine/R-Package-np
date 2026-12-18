singleindex = 
  function(bws,  betavcov = NULL, index, mean, merr = NULL,
           grad = NA, gerr = NULL,
           mean.grad = NA, mean.gerr = NULL,
           resid = NA,
           ntrain, trainiseval = FALSE, residuals = FALSE,
           gradients = FALSE, se = FALSE, xtra = NA,
           confusion.matrix = NA, CCR.overall = NA,
           CCR.byoutcome =  NA, fit.mcfadden = NA
           , timing = NA, total.time = NA,
           optim.time = NA, fit.time = NA, se.type = NULL
           ){

    if (missing(bws) || missing(index) || missing(mean) || missing(ntrain))
      stop("improper invocation of singleindex constructor")

    d = list(
      beta = bws$beta,
      betavcov = betavcov,
      bw = bws$bw,
      bws = bws,
      pregtype = bws$pregtype,
      pmethod = bws$pmethod,
      xnames = bws$xnames,
      ynames = bws$ynames,
      nobs = NROW(index),
      ndim = bws$ndim,
      nord = bws$nord,
      nuno = bws$nuno,
      ncon = bws$ncon,
      pckertype = bws$pckertype,
      index = index,
      mean = mean,
      merr = merr,
      grad = grad,
      gerr = gerr,
      mean.grad = mean.grad,
      mean.gerr = mean.gerr,
      resid = resid,
      ntrain = ntrain,
      trainiseval = trainiseval,
      residuals = residuals,
      gradients = gradients,
      se = se,
      se.type = se.type,
      R2 = xtra[1],
      MSE = xtra[2],
      MAE = xtra[3],
      MAPE = xtra[4],
      CORR = xtra[5],
      SIGN = xtra[6],
      confusion.matrix = confusion.matrix,
      CCR.byoutcome = CCR.byoutcome,
      CCR.overall = CCR.overall,
      fit.mcfadden = fit.mcfadden,
      timing = timing,
      total.time = total.time,
      optim.time = optim.time,
      fit.time = fit.time)

    class(d) = "singleindex"

    d
  }

print.singleindex <- function(x, digits=NULL, ...){
  if (!is.null(x[["shape", exact = TRUE]])) .np_shape_print(x$shape)
  cat("\nSingle Index Model",
      "\nRegression data: ", x$ntrain, " training points,",
      if (x$trainiseval) "" else paste(" and ", x$nobs,
                                      " evaluation points,", sep=""),
      " in ",x$ndim,if (is.null(x$bws[["index.design", exact = TRUE]])) " variable(s)\n" else " index coordinate(s)\n",sep="")

  print(matrix(x$beta,ncol=x$ndim,dimnames=list(paste("Beta",":",sep=""),x$xnames)))
  
  cat("Bandwidth:", x$bw)
  cat(genRegEstStr(x))
  cat(genBwKerStrs(x$bws))
  
  cat("\n\n")
  if(!missing(...))
    print(...,digits=digits)
  invisible(x)
}

coef.singleindex <- function(object, ...) {
  tc <- object$beta
  names(tc) <- object$xnames
  return(tc)
}
vcov.singleindex <- function(object, ...) {
  .np_shape_guard(object)
  tc <- object$betavcov
  if(!is.null(tc)) {
    return(tc)
  } else {
    stop(paste("coefficient covariance was not computed.",
               .np_index_refit_hint(substitute(object), se = TRUE)),
         call. = FALSE)
  }
}
fitted.singleindex <- function(object, ...){
 object$mean 
}
residuals.singleindex <- function(object, ...) {
 if(object$residuals) { return(object$resid) } else { return(npindex(bws = object$bws, residuals =TRUE)$resid) } 
}
predict.singleindex <- function(object, se.fit = FALSE, ...) {
  if (!is.null(object[["shape", exact = TRUE]])) return(.np_shape_predict(object, se.fit, ...))
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  dots <- list(...)
  has.formula.route <- !is.null(object$bws$formula)
  if (!has.formula.route)
    dots <- .np_match_native_args(dots, npindex.sibandwidth,
                                  c("txdat", "tydat"))

  if (!is.null(dots$exdat) && !is.null(dots$newdata)) {
    dots$newdata <- NULL
  } else if (!has.formula.route && is.null(dots$exdat) && !is.null(dots$newdata)) {
    dots$exdat <- .np_native_newdata_parts(
      dots$newdata, list(exdat = .np_index_predictor_names(object$bws)), "predict")$exdat
    dots$newdata <- NULL
  }

  ## When no new evaluation inputs are supplied, reuse stored fit
  ## directly. This avoids unnecessary recomputation and sidesteps
  ## autodispatch temporary call symbols that may no longer exist.
  if (length(dots) == 0L) {
    if (se.fit) {
      return(list(
        fit = fitted(object),
        se.fit = se(object),
        df = object$nobs,
        residual.scale = .np_index_training_mse(object)
      ))
    }
    return(fitted(object))
  }

  npRejectLegacyBooleanErrors(dots, "predict.singleindex")
  if ("se" %in% names(dots))
    stop("predict.singleindex uses 'se.fit', not 'se'", call. = FALSE)
  if (se.fit && is.null(dots$se.type) && !is.null(object[["se.type"]]))
    dots$se.type <- object[["se.type"]]
  tr <- do.call(npindex, c(list(bws = object$bws, se = se.fit), dots))
  if (se.fit) {
    training.mse <- .np_index_training_mse(tr)
    if (is.na(training.mse) && length(names(dots)) == length(dots) &&
        all(!is.na(names(dots)) & nzchar(names(dots))) &&
        !any(!is.na(pmatch(names(dots),
          c("data", "txdat", "tydat", "subset", "na.action"), duplicates.ok = TRUE))))
      training.mse <- .np_index_training_mse(object)
    return(list(fit = fitted(tr), se.fit = se(tr),
                df = tr$nobs, residual.scale = training.mse))
  }
  fitted(tr)
}
se.singleindex <- function(x){
  .np_shape_guard(x)
  if (!isTRUE(x$se) || is.null(x$merr) || !length(x$merr))
    stop(paste("standard errors were not computed.",
               .np_index_refit_hint(substitute(x), se = TRUE)), call. = FALSE)
  x$merr
}
gradients.singleindex <- function(x, se = FALSE, ...) {
  .np_shape_guard(x)
  if (...length())
    .np_check_stored_gradient_dots(substitute(list(...))[-1L],
                                   "gradients.singleindex")
  dots <- list(...)
  npRejectLegacyBooleanErrors(dots, "gradients.singleindex")
  se <- npValidateScalarLogical(se, "se")
  .np_singleindex_reject_higher_gradient_order(
    dots,
    where = "gradients.singleindex"
  )
  gout <- if (!se) x$grad else x$gerr
  if (is.null(gout) || (length(gout) == 1L && is.logical(gout) && is.na(gout)))
    stop(paste(if (!se) "gradients are not available." else
                 "gradient standard errors were not computed.",
               .np_index_refit_hint(substitute(x), gradients = TRUE, se = se)),
         call. = FALSE)
  gout
}

summary.singleindex <- function(object, ...){
  if (!is.null(object[["shape", exact = TRUE]])) .np_shape_print(object$shape)
  cat("\nSingle Index Model",
      "\nRegression Data: ", object$ntrain, " training points,",
      if (object$trainiseval) "" else paste(" and ", object$nobs,
                                      " evaluation points,", sep=""),
      " in ",object$ndim,if (is.null(object$bws[["index.design", exact = TRUE]])) " variable(s)\n\n" else " index coordinate(s)\n\n",sep="")

  cat(genOmitStr(object))
  .np_profile_print(object)
  print(matrix(object$beta,ncol=object$ndim,dimnames=list(paste("Beta",":",sep=""),object$xnames)))
  
  cat("Bandwidth:", object$bw)
  cat(genRegEstStr(object))
  cat("\n")
  .np_diagnostics_summary(object)
  if (!identical(object[["diagnostics.sample", exact = TRUE]], "unavailable")) {
    cat(genGofStr(object))
    pCatGofStr(object)
  }
  cat(genBwKerStrs(object$bws))
  cat(genTimingStr(object))
  
  cat("\n\n")
}
