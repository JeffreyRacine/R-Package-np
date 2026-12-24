# Tuning is conditional on the observed design and the selected stopping state.
# Retain the input roles before the level estimator augments Z and W with X.
.np_iv_record <- function(y, z, w, x, zeval, xeval, controls, dots) {
  record <- list(version = 1L, design = list(z = z, w = w, x = x), response = y,
                 grid = list(zeval = zeval, xeval = xeval), controls = controls,
                 dots = dots)
  if (.np_profile_enabled()) record[["profile.enabled"]] <- TRUE
  record
}

.np_iv_tuning <- function(fit, family) {
  if (!inherits(fit, family))
    stop("the fitted object must belong to ", family, call. = FALSE)
  s <- fit[["iv.record"]]
  if (!identical(s[["version"]], 1L))
    stop("this fit lacks the frozen IV tuning record; refit from the original data",
         call. = FALSE)
  s$family <- family
  s$smoothing <- fit[["smoothing.spec"]][["effective"]]
  s$method <- if (family == "npregiv") fit[["method"]] else "Landweber-Fridman"
  s$metadata <- fit[intersect(c("formula", "terms", "role.terms", "omit",
                                "rows.omit", "nobs.omit", "eval.omit",
                                "eval.rows.omit", "eval.nobs.omit"), names(fit))]
  if (!is.null(s$metadata$formula)) {
    detach.frame <- function(x) { environment(x) <- baseenv(); x }
    s$metadata$formula <- detach.frame(s$metadata$formula)
    s$metadata$terms <- detach.frame(s$metadata$terms)
    s$metadata$role.terms <- lapply(s$metadata$role.terms,detach.frame)
  }
  if (!is.null(s[["selection"]])) {
    s$method <- fit[["method"]]
    return(structure(s,class=c(paste0(family,"bandwidth"),"npivbandwidth")))
  }
  if (family == "npregivderiv") {
    s$path <- fit[["iv.path"]]
  } else if (s$method == "Tikhonov") {
    s$path <- fit[c("bw.E.y.w", "bw.E.E.y.w.z", "bw.E.phi.w",
                    "bw.E.E.phi.w.z", "alpha", "alpha.iter", "cycles")]
  } else {
    s$path <- fit[c("bw.E.y.w", "bw.E.y.z", "bw.resid.w",
                    "bw.resid.fitted.w.z", "norm.index")]
    for (key in c("bw.resid.w", "bw.resid.fitted.w.z"))
      s$path[[key]] <- s$path[[key]][seq_len(s$path$norm.index), , drop = FALSE]
  }
  structure(s, class = c(paste0(family, "bandwidth"), "npivbandwidth"))
}

# Ask for selection through the existing formula and native dispatch.
# An internal function token survives MPI serialization and is stripped
# before calibration. Replays, other S3 methods and explicit fitted-output
# requests retain their original processing.
.np_iv_selection_call <- function(cl,y) {
  if ((is.numeric(y) && !is.object(y) || inherits(y,"formula")) &&
      !any(names(cl) %in% c("bw","bws","zeval","xeval","weval","newdata",
         "return.weights.phi","return.weights.phi.deriv.1","return.weights.phi.deriv.2",
         ".iv.selection")) && all(nzchar(names(cl)[-1L])))
    cl$.iv.selection <- .np_iv_tuning
  cl
}

npregivbw <- function(y, ...) {
  .np_profile_enabled()
  if (inherits(y, "npregiv")) {
    if (...length()) stop("extraction from a fit takes no additional arguments")
    return(.np_iv_tuning(y, "npregiv"))
  }
  cl <- match.call()
  if ("se" %in% names(cl)) cl$se <- NULL
  cl[[1L]] <- npregiv
  cl <- .np_iv_selection_call(cl,y)
  cl$y <- quote(.iv.input)
  caller <- list2env(list(.iv.input=y),parent=parent.frame())
  .np_iv_tuning(eval(cl, caller), "npregiv")
}

npregivderivbw <- function(y, ...) {
  .np_profile_enabled()
  if (inherits(y, "npregivderiv")) {
    if (...length()) stop("extraction from a fit takes no additional arguments")
    return(.np_iv_tuning(y, "npregivderiv"))
  }
  cl <- match.call()
  if ("se" %in% names(cl)) cl$se <- NULL
  cl[[1L]] <- npregivderiv
  cl <- .np_iv_selection_call(cl,y)
  cl$y <- quote(.iv.input)
  caller <- list2env(list(.iv.input=y),parent=parent.frame())
  .np_iv_tuning(eval(cl, caller), "npregivderiv")
}

.np_iv_refit <- function(s, family, response, args, call) {
  if (!inherits(s, paste0(family, "bandwidth")) || !identical(s$version, 1L))
    stop("bws must be a tuning object for ", family, call. = FALSE)
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args))) ||
                       anyDuplicated(names(args))))
    stop("supply distinct named arguments for a frozen IV fit", call. = FALSE)
  if (!missing(response) && inherits(response, "npivbandwidth"))
    stop("supply exactly one IV tuning object", call. = FALSE)
  y <- if (missing(response)) s$response else response
  if (!is.numeric(y) || NCOL(y) != 1L || NROW(y) != NROW(s$response) ||
      any(!is.finite(y)))
    stop("y must be finite and aligned to the retained IV training rows", call. = FALSE)
  original.names <- if (is.matrix(s$response)) rownames(s$response) else names(s$response)
  ids <- if (is.matrix(y)) rownames(y) else names(y)
  if (!is.null(ids) && !is.null(original.names) && !identical(ids, original.names))
    stop("named y must follow the retained IV training row order", call. = FALSE)
  for (role in intersect(names(args), names(s$design))) {
    if (!identical(args[[role]], s$design[[role]]))
      stop("the frozen IV training design differs in ", role, call. = FALSE)
  }
  flags <- if (family == "npregiv") c("se", "return.weights.phi",
    "return.weights.phi.deriv.1", "return.weights.phi.deriv.2") else "se"
  extra <- setdiff(names(args), c(names(s$design), "zeval", "xeval", flags))
  if (length(extra))
    stop("cannot override frozen IV controls: ", paste(extra, collapse = ", "),
         call. = FALSE)
  if (is.null(s[["selection"]]) && .npRmpi_admit_automatic_task(comm=1L)) {
    expr <- substitute(base::local({
      replay <- get(".np_iv_refit",asNamespace("npRmpi"),inherits=FALSE)
      replay(RECORD,FAMILY,Y,ARGS,quote(CALL))
    }),list(RECORD=s,FAMILY=family,Y=y,ARGS=args,CALL=call))
    return(.npRmpi_bcast_cmd_expr(expr,comm=1L,caller.execute=TRUE))
  }
  spec <- s$smoothing
  grid <- s$grid
  if (any(c("zeval", "xeval") %in% names(args))) {
    grid <- args[intersect(names(args), c("zeval", "xeval"))]
  }
  if (!is.null(s[["selection"]])) {
    # Retain the original comparisons through repeated frozen replays.
    if (!missing(response) && !identical(as.numeric(y),as.numeric(s[["response"]])))
      s$selection[["response.replaced"]] <- TRUE
    s[["profile.enabled"]] <- if (.np_profile_enabled()) TRUE
    s$response <- y
    s$grid <- grid
    if (any(c("zeval","xeval") %in% names(args)))
      s$metadata <- s$metadata[setdiff(names(s$metadata),c("eval.omit","eval.rows.omit","eval.nobs.omit"))]
    return(.np_iv_hat_run("Evaluating IV fit",
      .np_iv_ad_replay(s,call,args[intersect(flags,names(args))])))
  }
  settings <- list(regtype = spec$regtype)
  if (identical(spec$regtype, "lp")) settings$degree <- spec$degree
  replay <- if (family == "npregiv") list(bw = s$path) else list(.iv.path = s$path)
  if (family == "npregiv" && !.np_iv_ranked(s))
    replay$bw[[".iv.legacy"]] <- TRUE
  fit <- do.call(if (family == "npregiv") .np_iv_original_level else .np_iv_original_direct,
                 c(list(y = y), s$design, grid, s$controls, settings, replay,
                   args[intersect(flags, names(args))], s$dots))
  meta <- s$metadata
  if (any(c("zeval", "xeval") %in% names(args)))
    meta <- meta[setdiff(names(meta), c("eval.omit", "eval.rows.omit", "eval.nobs.omit"))]
  fit[names(meta)] <- meta
  fit$call <- call
  fit
}

npregiv.npregivbandwidth <- function(y, ...)
  .np_iv_refit(y, "npregiv", args = list(...), call = match.call())

npregivderiv.npregivderivbandwidth <- function(y, ...)
  .np_iv_refit(y, "npregivderiv", args = list(...), call = match.call())

print.npivbandwidth <- function(x, ...) {
  profiles <- .np_profile_lines(.np_profile_iv(list(), x))
  if (length(profiles)) cat(paste0(profiles, "\n"), sep = "")
  if (!is.null(x[["selection"]])) {
    a <- x[["selection"]]
    cat("Regularization",a$rule,if (a$method=="tikhonov") "penalty" else "iterations",a$value,"\n")
    if (isTRUE(a[["response.replaced"]]))
      cat("Regularization retained from the original response\n")
  }
  degree <- x$smoothing$degree
  if (length(degree)>1L) degree <- paste(names(degree),degree,sep="=")
  cat(x$family, "frozen tuning,", x$method, "\n",
      NROW(x$response), "observations,", x$smoothing$regtype,
      "degree", degree, "\n")
  invisible(x)
}

summary.npivbandwidth <- function(object, ...) {
  out <- list(family = object$family, method = object$method, observations = NROW(object$response),
       smoothing = object$smoothing, controls = object$controls, path = object$path)
  if (!is.null(object[["selection"]])) out$selection <- object[["selection"]]
  out <- .np_profile_iv(out, object)
  out
}
