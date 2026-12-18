smoothcoefficient <- 
  function(bws, eval, mean, merr = NULL, beta = NA,
           grad = NA, gerr = NULL, resid = NA,
           ntrain, trainiseval = FALSE, residuals = FALSE,
           betas = FALSE, se = TRUE,
           xtra = rep(NA, 6),
           timing = NA, total.time = NA,
           optim.time = NA, fit.time = NA){

    if (missing(bws) || missing(eval) || missing(ntrain))
      stop("improper invocation of smoothcoefficient constructor")

    d = list(
      bw = bws$bw,
      bws = bws,
      xnames = bws$xnames,
      ynames = bws$ynames,
      znames = bws$znames,
      nobs = if(is.data.frame(eval)) nrow(eval) else nrow(eval[[1]]),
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
      ntrain = ntrain,
      trainiseval = trainiseval,
      se = se,
      residuals = residuals,
      betas = betas,
      beta = beta,
      grad = grad,
      gerr = gerr,
      resid = resid,
      R2 = xtra[1],
      MSE = xtra[2],
      MAE = xtra[3],
      MAPE = xtra[4],
      CORR = xtra[5],
      SIGN = xtra[6],
      timing = timing,
      total.time = total.time,
      optim.time = optim.time,
      fit.time = fit.time
      )

    class(d) = "smoothcoefficient"

    d
  }

print.smoothcoefficient <- function(x, digits=NULL, ...){
  if (!is.null(x[["shape", exact = TRUE]])) .np_shape_print(x$shape)
  cat("\nSmooth Coefficient Model",
      "\nRegression data: ", x$ntrain, " training points,",
      if (x$trainiseval) "" else paste(" and ", x$nobs," evaluation points,", sep=""),
      " in ",x$ndim," variable(s)\n",sep="")
  print(matrix(x$bw,ncol=x$ndim,dimnames=list(paste(x$pscaling,":",sep=""),
                                  if(is.null(x$znames)) x$xnames else x$znames)))

  ## print(matrix(x$bw,ncol=x$ndim,dimnames=list(paste(x$pscaling,":",sep=""),x$xnames)))

  cat(genRegEstStr(x))

  cat(genBwKerStrs(x$bws))
  cat('\n\n')  

  if(!missing(...))
    print(...,digits=digits)
  invisible(x)
}

coef.smoothcoefficient <- function(object, ...) {
  tc <- object$beta
  if(object$betas)
    dimnames(tc) <- list(NULL,c("Intercept",object$xnames))
  return(tc)
}

fitted.smoothcoefficient <- function(object, ...){
 object$mean 
}
residuals.smoothcoefficient <- function(object, ...) {
  if (object$residuals) return(object$resid)
  do.call(npscoef, c(list(bws = object$bws, residuals = TRUE),
                    .np_scoef_replay_controls(object, list())))$resid
}

.np_scoef_replay_controls <- function(object, dots) {
  controls <- object[["fit.controls", exact = TRUE]]
  allowed <- c("iterate", "maxiter", "tol", "leave.one.out")
  for (name in intersect(names(controls), allowed))
    if (!(name %in% names(dots))) dots[[name]] <- controls[[name]]
  dots
}
se.smoothcoefficient <- function(x){
  .np_shape_guard(x)
  .np_require_stored_se(x, x[["merr", exact = TRUE]], "npscoef",
                       expr = substitute(x))
}
predict.smoothcoefficient <- function(object, se.fit = FALSE, ...) {
  if (!is.null(object[["shape", exact = TRUE]])) return(.np_shape_predict(object, se.fit, ...))
  se.fit <- npValidateScalarLogical(se.fit, "se.fit")
  dots <- list(...)
  npRejectLegacyBooleanErrors(dots, "predict.smoothcoefficient")
  if ("se" %in% names(dots))
    stop("predict.smoothcoefficient uses 'se.fit', not 'se'", call. = FALSE)
  has.formula.route <- !is.null(object$bws$formula)
  if (!has.formula.route)
    dots <- .np_match_native_args(dots, npscoef.scbandwidth,
                                  c("txdat", "tydat", "tzdat"))

  if ((!is.null(dots$exdat) || !is.null(dots$ezdat)) && !is.null(dots$newdata)) {
    dots$newdata <- NULL
  } else if (!has.formula.route && is.null(dots$exdat) && !is.null(dots$newdata)) {
    groups <- list(exdat = object$bws$xnames)
    if (!is.null(object$bws$znames)) groups$ezdat <- object$bws$znames
    parts <- .np_native_newdata_parts(dots$newdata, groups, "predict.npscoef")
    dots$exdat <- parts$exdat
    if (!is.null(parts$ezdat)) dots$ezdat <- parts$ezdat
    dots$newdata <- NULL
  }

  score.dots <- dots
  dots <- .np_scoef_replay_controls(object, dots)
  tr <- do.call(npscoef, c(list(bws = object$bws, se = se.fit), dots))
  if(se.fit)
    return(list(fit = fitted(tr), se.fit = se(tr), 
                df = tr$nobs, residual.scale = .np_prediction_training_mse(
                  object, tr, score.dots,
                  controls = c("iterate", "maxiter", "tol", "leave.one.out"))))
  else
    return(fitted(tr))
}

summary.smoothcoefficient <- function(object, ...){
  if (!is.null(object[["shape", exact = TRUE]])) .np_shape_print(object$shape)
  cat("\nSmooth Coefficient Model",
      "\nRegression data: ", object$ntrain, " training points,",
      if (object$trainiseval) "" else paste(" and ", object$nobs," evaluation points,", sep=""),
      " in ",object$ndim," variable(s)\n",sep="")

  cat(genOmitStr(object))
  .np_profile_print(object)
  cat("\n")

  print(matrix(object$bw,ncol=object$ndim,dimnames=list(paste(object$pscaling,":",sep=""),
                                  if(is.null(object$znames)) object$xnames else object$znames)))

  cat(genRegEstStr(object))
  cat("\n")
  cat(genGofStr(object))

  cat(genBwKerStrs(object$bws))
  cat(genTimingStr(object))
  cat('\n\n')  
}
