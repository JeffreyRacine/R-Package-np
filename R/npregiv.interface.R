.np_iv_require_fixed_bandwidth <- function(..., bwtype = "fixed") {
  bwtype <- match.arg(bwtype, c("fixed", "generalized_nn", "adaptive_nn"))
  if (bwtype != "fixed")
    stop(paste0("npregiv() and npregivderiv() do not currently support ",
                "nearest-neighbour bandwidths; use bwtype = \"fixed\" (the default)."),
         call. = FALSE)
  invisible(NULL)
}

.np_iv_validate_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(sprintf("%s must be TRUE or FALSE", name), call. = FALSE)
  x
}

.np_iv_validate_number <- function(x, name, lower = -Inf, upper = Inf,
                                   lower.open = FALSE, upper.open = FALSE) {
  valid <- is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
  if (valid) {
    valid <- if (lower.open) x > lower else x >= lower
    valid <- valid && if (upper.open) x < upper else x <= upper
  }
  if (!valid) {
    interval <- paste0(if (lower.open) "(" else "[", lower, ", ", upper,
                       if (upper.open) ")" else "]")
    stop(sprintf("%s must be one finite number in %s", name, interval),
         call. = FALSE)
  }
  as.numeric(x)
}

.np_iv_validate_integer <- function(x, name, lower = -Inf, upper = Inf) {
  valid <- is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) &&
    x == trunc(x) && x >= lower && x <= upper && x <= .Machine$integer.max
  if (!valid) {
    stop(sprintf("%s must be one integer between %s and %s",
                 name, lower, upper), call. = FALSE)
  }
  as.integer(x)
}

.np_iv_pipe_parts <- function(expr) {
  if (is.call(expr) && identical(expr[[1L]], as.name("|")))
    return(c(.np_iv_pipe_parts(expr[[2L]]), list(expr[[3L]])))
  list(expr)
}

.np_iv_expr_contains_symbol <- function(expr, symbol) {
  if (is.symbol(expr))
    return(identical(as.character(expr), symbol))
  if (!is.call(expr))
    return(FALSE)
  any(vapply(as.list(expr)[-1L], .np_iv_expr_contains_symbol,
             logical(1L), symbol = symbol))
}

.np_iv_add_exprs <- function(exprs) {
  if (length(exprs) == 1L)
    return(exprs[[1L]])
  Reduce(function(lhs, rhs) call("+", lhs, rhs), exprs)
}

.np_iv_make_formula <- function(lhs = NULL, rhs, env) {
  ans <- if (is.null(lhs)) {
    as.call(list(as.name("~"), rhs))
  } else {
    as.call(list(as.name("~"), lhs, rhs))
  }
  class(ans) <- "formula"
  environment(ans) <- env
  ans
}

.np_iv_parse_formula <- function(formula, where) {
  if (!inherits(formula, "formula") || length(formula) != 3L)
    stop(sprintf("%s requires a two-sided formula", where), call. = FALSE)

  env <- environment(formula)
  if (is.null(env))
    env <- parent.frame()
  parts <- .np_iv_pipe_parts(formula[[3L]])
  if (!length(parts) %in% c(2L, 3L)) {
    stop(sprintf(
      "%s formula must be 'y ~ z | w' or 'y ~ z | w | x'",
      where
    ), call. = FALSE)
  }

  role.names <- c("z", "w", "x")[seq_along(parts)]
  roles <- setNames(vector("list", length(parts)), role.names)
  for (i in seq_along(parts)) {
    expr <- parts[[i]]
    if (.np_iv_expr_contains_symbol(expr, ".")) {
      stop(sprintf(
        "%s does not support '.' in IV formula partitions; name each role explicitly",
        where
      ), call. = FALSE)
    }
    role.formula <- .np_iv_make_formula(rhs = expr, env = env)
    role.terms <- .np_formula_validate_terms(terms(role.formula))
    labels <- .np_formula_term_names(attr(role.terms, "term.labels"))
    if (!length(labels)) {
      stop(sprintf("%s formula partition '%s' is empty", where, role.names[[i]]),
           call. = FALSE)
    }
    if (any(attr(role.terms, "order") > 1L)) {
      stop(sprintf(
        "%s does not support interaction operators in IV formula partitions; use an explicit transformed variable such as I(a * b)",
        where
      ), call. = FALSE)
    }
    roles[[i]] <- list(expr = expr, formula = role.formula,
                       terms = role.terms, labels = labels)
  }

  combined.rhs <- .np_iv_add_exprs(lapply(roles, `[[`, "expr"))
  combined <- .np_iv_make_formula(lhs = formula[[2L]], rhs = combined.rhs,
                                  env = env)
  response.vars <- all.vars(formula[[2L]])
  if (length(response.vars) != 1L)
    stop(sprintf("%s requires one response variable", where), call. = FALSE)

  list(formula = formula, combined = combined, roles = roles,
       response = response.vars[[1L]], environment = env)
}

.np_iv_training_frame <- function(parsed, method.call, data, where, eval.env) {
  if (!is.null(data)) {
    npValidateNewdataColumns(data, all.vars(parsed$combined), argname = "data")
  }

  keep <- match(c("data", "subset", "na.action"), names(method.call),
                nomatch = 0L)
  mf.call <- method.call[c(1L, keep)]
  mf.call[[1L]] <- quote(stats::model.frame)
  mf.call$formula <- .np_formula_aligned_terms(terms(parsed$combined))
  if (!is.null(data))
    mf.call$data <- data
  eval(mf.call, envir = eval.env)
}

.np_iv_role_frame <- function(frame, role, where) {
  labels <- role$labels
  missing.labels <- setdiff(labels, names(frame))
  if (length(missing.labels)) {
    stop(sprintf(
      "%s could not construct IV formula terms: %s",
      where, paste(shQuote(missing.labels), collapse = ", ")
    ), call. = FALSE)
  }
  ans <- frame[, labels, drop = FALSE]
  for (j in seq_along(ans)) {
    if (is.matrix(ans[[j]])) {
      stop(sprintf(
        "%s formula term %s produces a matrix; supply its columns as explicit variables",
        where, shQuote(names(ans)[[j]])
      ), call. = FALSE)
    }
    if (inherits(ans[[j]], "AsIs")) {
      cls <- setdiff(class(ans[[j]]), "AsIs")
      if (length(cls)) class(ans[[j]]) <- cls else class(ans[[j]]) <- NULL
    }
  }
  ans
}

.np_iv_eval_frame <- function(parsed, newdata, roles, na.action, where) {
  role.parts <- parsed$roles[roles]
  eval.formula <- .np_iv_make_formula(
    rhs = .np_iv_add_exprs(lapply(role.parts, `[[`, "expr")),
    env = parsed$environment
  )
  npValidateNewdataFormula(newdata, eval.formula, include.response = FALSE,
                           argname = "newdata")
  args <- list(formula = .np_formula_aligned_terms(terms(eval.formula)), data = newdata)
  if (!is.null(na.action))
    args$na.action <- na.action
  do.call(stats::model.frame, args, envir = parsed$environment)
}

.np_iv_formula_metadata <- function(fit, parsed, train.frame, eval.frame,
                                    call, trainiseval) {
  fit$call <- call
  fit$formula <- parsed$formula
  fit$terms <- terms(parsed$combined)
  fit$role.terms <- lapply(parsed$roles, `[[`, "terms")
  fit$omit <- attr(train.frame, "na.action")
  fit$rows.omit <- as.vector(fit$omit)
  fit$nobs.omit <- length(fit$rows.omit)
  fit$eval.omit <- if (is.null(eval.frame)) NULL else attr(eval.frame, "na.action")
  fit$eval.rows.omit <- as.vector(fit$eval.omit)
  fit$eval.nobs.omit <- length(fit$eval.rows.omit)
  fit$trainiseval <- isTRUE(trainiseval)
  fit
}

npregiv.formula <- function(y, data = NULL, subset, na.action,
                            newdata = NULL, zeval = NULL, xeval = NULL,
                            ...) {
  where <- "npregiv()"
  mc <- match.call()
  mc[[1L]] <- quote(npregiv)
  parsed <- .np_iv_parse_formula(y, where = where)
  train.frame <- .np_iv_training_frame(
    parsed = parsed, method.call = if (missing(na.action)) mc else
      .np_formula_frame_promises(
        mc, environment(), map = c(na.action = "na.action")), data = data,
    where = where, eval.env = parent.frame()
  )
  ydat <- model.response(train.frame)
  zdat <- .np_iv_role_frame(train.frame, parsed$roles$z, where)
  wdat <- .np_iv_role_frame(train.frame, parsed$roles$w, where)
  xdat <- if (is.null(parsed$roles$x)) NULL else
    .np_iv_role_frame(train.frame, parsed$roles$x, where)

  eval.frame <- NULL
  formula.zeval <- NULL
  formula.xeval <- NULL
  if (!is.null(newdata)) {
    eval.roles <- c(if (is.null(zeval)) "z",
                    if (!is.null(parsed$roles$x) && is.null(xeval)) "x")
    if (length(eval.roles)) {
      eval.frame <- .np_iv_eval_frame(
        parsed = parsed, newdata = newdata, roles = eval.roles,
        na.action = if (missing(na.action)) NULL else na.action,
        where = where
      )
      if ("z" %in% eval.roles)
        formula.zeval <- .np_iv_role_frame(eval.frame, parsed$roles$z, where)
      if ("x" %in% eval.roles)
        formula.xeval <- .np_iv_role_frame(eval.frame, parsed$roles$x, where)
    }
  }

  native.args <- list(y = ydat, z = zdat, w = wdat)
  if (!is.null(xdat))
    native.args$x <- xdat
  effective.zeval <- if (!is.null(zeval)) zeval else formula.zeval
  effective.xeval <- if (!is.null(xeval)) xeval else formula.xeval
  if (!is.null(effective.zeval))
    native.args$zeval <- effective.zeval
  if (!is.null(effective.xeval))
    native.args$xeval <- effective.xeval

  fit <- do.call(npregiv, .np_formula_options(
    c(native.args, list(...)), "npregiv.formula"))
  .np_iv_formula_metadata(
    fit = fit, parsed = parsed, train.frame = train.frame,
    eval.frame = eval.frame, call = mc,
    trainiseval = is.null(effective.zeval) && is.null(effective.xeval)
  )
}

npregivderiv.formula <- function(y, data = NULL, subset, na.action,
                                 newdata = NULL, zeval = NULL, weval = NULL,
                                 xeval = NULL, ...) {
  where <- "npregivderiv()"
  mc <- match.call()
  mc[[1L]] <- quote(npregivderiv)
  parsed <- .np_iv_parse_formula(y, where = where)
  train.frame <- .np_iv_training_frame(
    parsed = parsed, method.call = if (missing(na.action)) mc else
      .np_formula_frame_promises(
        mc, environment(), map = c(na.action = "na.action")), data = data,
    where = where, eval.env = parent.frame()
  )
  ydat <- model.response(train.frame)
  zdat <- .np_iv_role_frame(train.frame, parsed$roles$z, where)
  wdat <- .np_iv_role_frame(train.frame, parsed$roles$w, where)
  xdat <- if (is.null(parsed$roles$x)) NULL else
    .np_iv_role_frame(train.frame, parsed$roles$x, where)

  eval.frame <- NULL
  formula.zeval <- NULL
  formula.xeval <- NULL
  if (!is.null(newdata)) {
    eval.roles <- c(if (is.null(zeval)) "z",
                    if (!is.null(parsed$roles$x) && is.null(xeval)) "x")
    if (length(eval.roles)) {
      eval.frame <- .np_iv_eval_frame(
        parsed = parsed, newdata = newdata, roles = eval.roles,
        na.action = if (missing(na.action)) NULL else na.action,
        where = where
      )
      if ("z" %in% eval.roles)
        formula.zeval <- .np_iv_role_frame(eval.frame, parsed$roles$z, where)
      if ("x" %in% eval.roles)
        formula.xeval <- .np_iv_role_frame(eval.frame, parsed$roles$x, where)
    }
  }

  native.args <- list(y = ydat, z = zdat, w = wdat)
  if (!is.null(xdat))
    native.args$x <- xdat
  effective.zeval <- if (!is.null(zeval)) zeval else formula.zeval
  effective.xeval <- if (!is.null(xeval)) xeval else formula.xeval
  if (!is.null(effective.zeval))
    native.args$zeval <- effective.zeval
  if (!is.null(weval))
    native.args$weval <- weval
  if (!is.null(effective.xeval))
    native.args$xeval <- effective.xeval

  fit <- do.call(npregivderiv, .np_formula_options(
    c(native.args, list(...)), "npregivderiv.formula"))
  .np_iv_formula_metadata(
    fit = fit, parsed = parsed, train.frame = train.frame,
    eval.frame = eval.frame, call = mc,
    trainiseval = is.null(effective.zeval) && is.null(effective.xeval)
  )
}

.np_iv_validate_scalar_degree <- function(degree, argname = "degree") {
  if (!is.numeric(degree) || length(degree) != 1L || anyNA(degree) ||
      !is.finite(degree) || degree < 0 || degree != floor(degree)) {
    stop(sprintf("%s must be one finite non-negative integer", argname),
         call. = FALSE)
  }
  if (degree > .np_glp_degree_hard_max) {
    stop(sprintf("%s must lie in [0,%d]", argname, .np_glp_degree_hard_max),
         call. = FALSE)
  }
  .np_warn_high_glp_degree(degree, argname = argname)
  as.integer(degree)
}

.np_iv_p_regtype <- function(p) {
  if (p == 0L) "lc" else if (p == 1L) "ll" else "lp"
}

# Check the unexpanded dots before S3 dispatch. Otherwise R can
# partially match p to penalize.iteration after removing the old formal.
.np_iv_reject_p <- function(args) {
  if ("p" %in% args)
    stop("p is no longer supported. Use regtype='lc', regtype='ll', or regtype='lp' with degree.",
         call. = FALSE)
}

.np_iv_resolve_npregiv_smoothing <- function(regtype, degree, nomad) {
  nomad.mode <- npValidateNomadControl(nomad, "nomad")
  if (!identical(nomad.mode, "false")) {
    stop(
      "npregiv() automatic-degree NOMAD search is not available: use nomad=FALSE with regtype='lc', regtype='ll', or regtype='lp' and a scalar degree",
      call. = FALSE
    )
  }

  if (is.null(regtype) && !is.null(degree))
    stop("degree requires an explicit regtype='lp'", call. = FALSE)
  requested <- if (!is.null(regtype)) match.arg(regtype, c("ll", "lc", "lp"))
  type <- if (is.null(requested)) "ll" else requested
  if (type == "lp") {
    if (is.null(degree))
      stop("degree must be supplied explicitly when regtype='lp'", call. = FALSE)
    degree <- .np_iv_validate_scalar_degree(degree)
    order <- degree
  } else {
    order <- if (type == "lc") 0L else 1L
    if (!is.null(degree))
      stop(sprintf("regtype='%s' does not accept degree; use regtype='lp', degree=%d",
                   type, order), call. = FALSE)
  }
  list(
    requested = list(regtype = requested, degree = degree, nomad = nomad.mode),
    effective = list(regtype = .np_iv_p_regtype(order), degree = order)
  )
}

.np_iv_resolve_deriv_smoothing <- function(regtype, degree, nomad,
                                           regtype.missing,
                                           degree.missing,
                                           nomad.missing) {
  nomad.mode <- if (nomad.missing) "false" else npValidateNomadControl(nomad, "nomad")
  if (!identical(nomad.mode, "false")) {
    stop(
      "npregivderiv() NOMAD routing is not yet available for its multiple internal regression stages; use nomad=FALSE and a fixed regtype/degree",
      call. = FALSE
    )
  }

  if (regtype.missing && degree.missing) {
    return(list(
      requested = list(regtype = NULL, degree = NULL, nomad = nomad.mode),
      effective = list(regtype = "ll", degree = 1L,
                       source = "derivative-default"),
      explicit = FALSE
    ))
  }
  if (regtype.missing)
    stop("degree requires an explicit regtype='lp'", call. = FALSE)

  regtype <- match.arg(regtype, c("lc", "ll", "lp"))
  if (identical(regtype, "lc")) {
    if (!degree.missing)
      stop("regtype='lc' does not accept degree; use regtype='lp', degree=0",
           call. = FALSE)
    canonical.degree <- 0L
  } else if (identical(regtype, "ll")) {
    if (!degree.missing)
      stop("regtype='ll' does not accept degree; use regtype='lp', degree=1",
           call. = FALSE)
    canonical.degree <- 1L
  } else {
    if (degree.missing)
      stop("degree must be supplied explicitly when regtype='lp'",
           call. = FALSE)
    canonical.degree <- .np_iv_validate_scalar_degree(degree)
  }

  list(
    requested = list(regtype = regtype,
                     degree = if (degree.missing) NULL else canonical.degree,
                     nomad = nomad.mode),
    effective = list(regtype = regtype, degree = canonical.degree,
                     source = "explicit"),
    explicit = TRUE
  )
}

.np_iv_deriv_stage_args <- function(spec, txdat, role="w") {
  txdat <- toFrame(txdat)
  ncon <- sum(vapply(txdat, is.numeric, logical(1L)))
  if (ncon == 0L)
    return(list(regtype = "lc"))
  ans <- list(regtype = spec$effective$regtype)
  if (identical(spec$effective$regtype, "lp")) {
    ans$degree <- .np_iv_stage_degree(spec,role,ncon)
  }
  ans
}

.np_iv_stage_spec <- function(name, spec, txdat) {
  txdat <- toFrame(txdat)
  ncon <- sum(vapply(txdat, is.numeric, logical(1L)))
  stage.regtype <- if (ncon == 0L) "lc" else spec$effective$regtype
  degree <- if (identical(stage.regtype, "lp")) {
    .np_iv_stage_degree(spec,if (name %in% c("z","E.y.z")) "z" else "w",ncon)
  } else if (identical(stage.regtype, "ll")) {
    rep.int(1L, ncon)
  } else {
    rep.int(0L, ncon)
  }
  list(name = name, regtype = stage.regtype, degree = degree,
       ncon = ncon)
}

.np_iv_bw_payload <- function(x) {
  if (is.list(x) && !is.data.frame(x) && !is.null(x[["bw"]]))
    return(x[["bw"]])
  x
}

.np_iv_object_trainiseval <- function(object) {
  if (!is.null(object$trainiseval))
    return(isTRUE(object$trainiseval))
  if (NROW(object$y) != length(object$phi))
    return(FALSE)
  if (inherits(object, "npregiv"))
    return(is.null(object$zeval) && is.null(object$xeval))

  nx <- if (is.null(object$x)) 0L else NCOL(object$x)
  z.train <- object$z
  if (nx > 0L)
    z.train <- z.train[, seq_len(NCOL(z.train) - nx), drop = FALSE]
  same.z <- isTRUE(all.equal(as.data.frame(object$zeval),
                             as.data.frame(z.train),
                             check.attributes = FALSE))
  same.w <- isTRUE(all.equal(as.data.frame(object$weval),
                             as.data.frame(object$w),
                             check.attributes = FALSE))
  same.x <- if (is.null(object$x)) {
    is.null(object$xeval)
  } else {
    isTRUE(all.equal(as.data.frame(object$xeval),
                     as.data.frame(object$x),
                     check.attributes = FALSE))
  }
  same.z && same.w && same.x
}

.np_iv_summary_payload <- function(object, derivative = FALSE) {
  is.tikhonov <- (!derivative || !is.null(object[["selection"]])) && !is.null(object$alpha)
  nx <- if (is.null(object$x)) 0L else NCOL(object$x)
  z.endogenous <- if(NCOL(object$z) > nx) {
    object$z[, seq_len(NCOL(object$z) - nx), drop=FALSE]
  } else {
    object$z[, FALSE, drop=FALSE]
  }
  w.instruments <- if(NCOL(object$w) > nx) {
    object$w[, seq_len(NCOL(object$w) - nx), drop=FALSE]
  } else {
    object$w[, FALSE, drop=FALSE]
  }
  nz <- sum(vapply(z.endogenous, is.numeric, logical(1)))
  nw <- sum(vapply(w.instruments, is.numeric, logical(1)))
  nz.categorical <- NCOL(z.endogenous) - nz
  nw.categorical <- NCOL(w.instruments) - nw
  nx.continuous <- if(is.null(object$x)) 0L else
    sum(vapply(object$x, is.numeric, logical(1)))
  nx.categorical <- nx - nx.continuous
  selected <- if (derivative) object$num.iterations else object$norm.index
  stopping <- if (length(selected)==1L && length(object$norm.stop) >= selected) {
    object$norm.stop[[selected]]
  } else {
    NULL
  }
  bws <- object$bws
  if (is.null(bws)) {
    bws <- if (is.tikhonov) {
      list(E.y.w = .np_iv_bw_payload(object$bw.E.y.w),
           E.E.y.w.z = .np_iv_bw_payload(object$bw.E.E.y.w.z),
           E.phi.w = .np_iv_bw_payload(object$bw.E.phi.w),
           E.E.phi.w.z = .np_iv_bw_payload(object$bw.E.E.phi.w.z))
    } else if (derivative) {
      list(E.y.w = .np_iv_bw_payload(object$bw.E.y.w),
           E.y.z = .np_iv_bw_payload(object$bw.E.y.z))
    } else {
      list(E.y.w = object$bw.E.y.w, E.y.z = object$bw.E.y.z,
           resid.w = object$bw.resid.w,
           resid.fitted.w.z = object$bw.resid.fitted.w.z)
    }
  }
  out <- list(
    call = object$call,
    title = if (derivative) {
      "Nonparametric Instrumental Kernel Derivative Estimation"
    } else if (is.tikhonov) {
      "Nonparametric Instrumental Kernel Regression (Tikhonov)"
    } else {
      "Nonparametric Instrumental Kernel Regression"
    },
    derivative = derivative,
    tikhonov = is.tikhonov, selection = object[["selection"]],
    nz = nz,
    nw = nw,
    nx = nx.continuous,
    nz.categorical = nz.categorical,
    nw.categorical = nw.categorical,
    nx.categorical = nx.categorical,
    ntrain = NROW(object$y),
    p = object$p,
    smoothing.spec = object$smoothing.spec,
    alpha = object$alpha,
    alpha.iter = object$alpha.iter,
    selected = selected,
    evaluated = if (!is.null(object[["selection"]][["strata"]]))
      vapply(object$selection$strata,function(a)length(a$grid),integer(1L)) else
      if (is.null(object[["selection"]])) length(object$norm.stop) else
      length(object$selection$grid),
    stopping = stopping,
    convergence = object$convergence,
    bws = bws,
    bw.names = list(w = colnames(object$w), z = colnames(object$z)),
    nmulti = object$nmulti,
    elapsed = object$ptm[[1L]],
    capabilities = list(
      fitted = !is.null(object$phi),
      gradients = if (derivative) !is.null(object$phi.prime) else !is.null(object$phi.deriv.1),
      residuals = NROW(object$y) == length(object$phi),
      predict = FALSE,
      se = !is.null(object[["phi.se"]])
    )
  )
  .np_profile_iv(out, object[["iv.record"]])
}

.np_iv_print_bandwidth <- function(bw, label, names = NULL) {
  bw <- .np_iv_bw_payload(bw)
  if (is.null(bw))
    return(invisible(NULL))
  if (is.matrix(bw))
    bw <- bw[nrow(bw), , drop = TRUE]
  bw <- as.numeric(bw)
  vals <- if (!is.null(names) && length(names) == length(bw)) {
    paste(paste(names, formatC(bw, digits = 8, format = "g"), sep = ": "),
          collapse = ", ")
  } else {
    paste(formatC(bw, digits = 8, format = "g"), collapse = ", ")
  }
  cat("\n", label, " ", vals, sep = "")
  invisible(NULL)
}

.np_iv_regression_summary_text <- function(smoothing.spec,
                                           p = NULL,
                                           family = c("npregiv",
                                                      "npregivderiv")) {
  family <- match.arg(family)
  effective <- if (is.list(smoothing.spec)) {
    smoothing.spec[["effective"]]
  } else {
    NULL
  }

  has.effective <- !is.null(effective)
  if (has.effective && !is.list(effective))
    return("")
  regtype <- if (has.effective) effective[["regtype"]] else NULL
  degree <- if (has.effective) effective[["degree"]] else NULL
  controls <- if (is.list(smoothing.spec)) smoothing.spec[["polynomial"]]
  if (is.list(smoothing.spec) && !is.null(smoothing.spec[["degrees"]]) && length(degree)>1L) {
    details <- paste(names(degree),degree,sep="=",collapse=", ")
    if (length(controls))
      details <- paste(c(details,paste(names(controls),unlist(controls),sep="=")),collapse=", ")
    return(paste("Local-Polynomial Regression",details))
  }
  valid.degree <- is.numeric(degree) && length(degree) == 1L &&
    !is.na(degree) && is.finite(degree) && degree >= 0 &&
    degree == floor(degree) && degree <= .Machine$integer.max
  valid.effective <- is.character(regtype) && length(regtype) == 1L &&
    !is.na(regtype) && regtype %in% c("lc", "ll", "lp") &&
    valid.degree &&
    (identical(regtype, "lp") ||
       (identical(regtype, "lc") && degree == 0) ||
       (identical(regtype, "ll") && degree == 1))

  if (has.effective && !valid.effective)
    return("")

  if (!has.effective) {
    valid.p <- identical(family, "npregiv") && is.numeric(p) &&
      length(p) == 1L && !is.na(p) && is.finite(p) && p >= 0 &&
      p == floor(p) && p <= .Machine$integer.max
    if (!valid.p)
      return("")
    degree <- as.integer(p)
    regtype <- .np_iv_p_regtype(degree)
  } else {
    degree <- as.integer(degree)
  }

  formatter.input <- list(
    regtype = regtype,
    pregtype = switch(regtype,
                      lc = "Local-Constant",
                      ll = "Local-Linear",
                      lp = "Local-Polynomial"),
    degree = degree,
    basis = "glp",
    bernstein.basis = identical(family, "npregiv")
  )
  if (length(controls)) formatter.input[names(controls)] <- controls
  genRegEstStr(formatter.input)
}

.np_iv_print_summary <- function(x) {
  cat("Call:\n")
  print(x$call)
  cat("\n", x$title, "\n", sep = "")
  cat("\nNumber of continuous endogenous predictors: ", format(x$nz), sep = "")
  if (x$nz.categorical > 0L)
    cat("\nNumber of categorical endogenous predictors: ",
        format(x$nz.categorical), sep = "")
  cat("\nNumber of continuous instruments: ", format(x$nw), sep = "")
  if (x$nw.categorical > 0L)
    cat("\nNumber of categorical instruments: ",
        format(x$nw.categorical), sep = "")
  if (x$nx > 0L)
    cat("\nNumber of continuous exogenous predictors: ", format(x$nx), sep = "")
  if (x$nx.categorical > 0L)
    cat("\nNumber of categorical exogenous predictors: ",
        format(x$nx.categorical), sep = "")
  cat(.np_profile_text(x))
  cat(.np_iv_regression_summary_text(
    smoothing.spec = x[["smoothing.spec"]],
    p = x[["p"]],
    family = if (isTRUE(x[["derivative"]])) "npregivderiv" else "npregiv"
  ))
  cat("\nTraining observations: ", format(x$ntrain), sep = "")

  if (!is.null(x[["conditional.support"]])) {
    u <- x$conditional.support
    reports <- if (is.null(u[["strata"]])) list(u) else u$strata
    for (item in reports)
      cat("\nSlope space order ",item$order,", operator rank ",item$rank,"/",item$dimension,
          ", instrument profiles ",item$w.sites,", pilot ",item$pilot,
          ", scale ",format(item$scale,digits=5),
          ", mean slope null norm ",format(item$average.null.norm,digits=4),sep="")
    cat("\nRegularized smooth extension. Sample rank does not establish identification.")
    if (is.null(u[["strata"]])) .np_iv_print_bandwidth(x$bws$anchor,"Bandwidth for E(y|x):")
  }
  if (!is.null(x[["selection"]])) {
    a <- x$selection
    cat("\nRegularization method: ",a$method," (",a$rule,")",sep="")
    if (isTRUE(a[["response.replaced"]]))
      cat("\nRegularization retained from the original response")
    if (!is.null(a[["strata"]])) {
      cat("\nConditional IV strata: ",length(a$strata),sep="")
      cat(if (x$tikhonov) "\nPenalty range: " else "\nIteration range: ",
          paste(format(range(a$value),digits=8),collapse=" to "),sep="")
      first <- seq_len(min(6L,length(a$strata)))
      positions <- vapply(a$strata[first],function(b)
        paste0(b$index,"/",length(b$grid)),character(1L))
      cat("\nGrid positions by stratum (first observed order): ",
          paste(positions,collapse=", "),
          if (length(a$strata)>length(first)) ", ..." else "",sep="")
      cat("\nStates evaluated: ",sum(x$evaluated),"\n",sep="")
      return(invisible(x))
    }
    cat(if (x$tikhonov) "\nPenalty: " else "\nIterations: ",format(a$value,digits=8),sep="")
    cat("\nStates evaluated: ",length(a$grid),sep="")
    if (a$compared) cat("\nSelected position: ",a$index," of ",length(a$grid),sep="")
    if (a$truncated) cat("\nIteration grid limited by iterate.max")
    if (a$exhausted) cat("\nNo weaker admissible comparison remained")
  } else if (isTRUE(x$tikhonov)) {
    cat("\n\nRegularization method: Tikhonov")
    cat("\nTikhonov parameter (alpha): ", format(x$alpha, digits = 8), sep = "")
    if (!is.null(x$alpha.iter))
      cat("\nIterated Tikhonov parameter (alpha.iter): ",
          format(x$alpha.iter, digits = 8), sep = "")
  } else {
    cat("\n\nRegularization method: Landweber-Fridman")
    cat("\nNumber of iterations: ", format(x$selected), sep = "")
    cat("\nStates evaluated: ", format(x$evaluated), sep = "")
    cat("\nStopping rule value: ", format(x$stopping, digits = 8), sep = "")
    if (!is.null(x$convergence))
      cat("\nConvergence status: ", x$convergence, sep = "")
  }

  if (isTRUE(x$tikhonov) && is.null(x[["selection"]])) {
    .np_iv_print_bandwidth(x$bws$E.y.w, "Bandwidth for E(y|w):", x$bw.names$w)
    .np_iv_print_bandwidth(x$bws$E.E.y.w.z, "Bandwidth for E(E(y|w)|z):", x$bw.names$z)
    .np_iv_print_bandwidth(x$bws$E.phi.w, "Bandwidth for E(phi(z)|w):", x$bw.names$w)
    .np_iv_print_bandwidth(x$bws$E.E.phi.w.z, "Bandwidth for E(E(phi(z)|w)|z):", x$bw.names$z)
  } else {
    .np_iv_print_bandwidth(x$bws$E.y.w, "Bandwidth for E(y|w):", x$bw.names$w)
    .np_iv_print_bandwidth(x$bws$E.y.z, "Bandwidth for E(y|z):", x$bw.names$z)
    if (isTRUE(x$derivative)) {
      .np_iv_print_bandwidth(x$bws$residual.w,
                             "Bandwidth for E(y-phi(z)|w):", x$bw.names$w)
    } else {
      .np_iv_print_bandwidth(x$bws$resid.w, "Bandwidth for E(y-phi(z)|w):", x$bw.names$w)
      .np_iv_print_bandwidth(x$bws$resid.fitted.w.z,
                             "Bandwidth for E(E(y-phi(z)|w)|z):", x$bw.names$z)
    }
  }
  cat("\nNumber of multistarts: ", format(x$nmulti), sep = "")
  cat("\nEstimation time: ", formatC(x$elapsed, digits = 1, format = "f"),
      " seconds\n\n", sep = "")
  invisible(x)
}

.np_iv_restore_omit <- function(object, value) {
  omit <- object$omit
  if (is.null(omit)) value else napredict(omit, value)
}

.np_iv_plot_column <- function(value, field) {
  if (is.null(value))
    stop(sprintf("the stored plot field '%s' is missing", field), call. = FALSE)

  if (is.data.frame(value)) {
    if (ncol(value) != 1L)
      stop(sprintf("the stored plot field '%s' must have one column", field),
           call. = FALSE)
    return(value[[1L]])
  }

  dims <- dim(value)
  if (!is.null(dims)) {
    if (length(dims) != 2L || dims[[2L]] != 1L)
      stop(sprintf("the stored plot field '%s' must have one column", field),
           call. = FALSE)
    return(value[, 1L])
  }

  as.vector(value)
}

.np_iv_plot_curve <- function(object,
                              training.field,
                              evaluation.field = NULL,
                              first.column = FALSE) {
  evaluation <- if (is.null(evaluation.field)) NULL else
    object[[evaluation.field]]

  if (!is.null(evaluation)) {
    if (is.null(object[["zeval"]]))
      stop(sprintf("'%s' is present but its evaluation coordinate 'zeval' is missing",
                   evaluation.field),
           call. = FALSE)
    x <- .np_iv_plot_column(object[["zeval"]], "zeval")
    y <- if (isTRUE(first.column)) {
      .np_iv_plot_column(evaluation, evaluation.field)
    } else {
      as.vector(evaluation)
    }
  } else {
    x <- .np_iv_plot_column(object[["z"]], "z")
    training <- object[[training.field]]
    y <- if (isTRUE(first.column)) {
      .np_iv_plot_column(training, training.field)
    } else {
      as.vector(training)
    }
  }

  if (length(x) != length(y))
    stop(sprintf("stored plot coordinates and '%s' have different lengths",
                 if (is.null(evaluation)) training.field else evaluation.field),
         call. = FALSE)

  list(x = x, y = y, evaluated = !is.null(evaluation))
}

# One structural coordinate varies. Other Z and exogenous X coordinates
# retain the package's usual median profiles and their fitted factor levels.
.np_iv_plot_slice <- function(object, plot.vars, neval, gradients, keep.sites = FALSE) {
  s <- .np_iv_tuning(object, "npregiv")
  z <- as.data.frame(s$design$z)
  x <- if (!is.null(s$design$x)) as.data.frame(s$design$x)
  # Fitting resolves native vector and formula column names before combining Z and X.
  labels <- names(object$z)
  nx <- if (is.null(x)) 0L else ncol(x)
  if (length(labels) == ncol(z) + nx) {
    names(z) <- labels[seq_along(z)]
    if (!is.null(x)) names(x) <- labels[ncol(z) + seq_along(x)]
  }
  schema <- s[["effects"]]
  data <- .np_iv_plot_columns(z, x)
  if (!is.null(schema)) names(data) <- schema$labels
  j <- if (is.null(plot.vars)) 1L else if (is.character(plot.vars) && length(plot.vars) == 1L)
    match(plot.vars, names(data)) else .np_iv_validate_integer(plot.vars, "plot.vars", 1L)
  if (is.na(j) || j > ncol(data))
    stop(if (!nx) "plot.vars must identify an endogenous Z coordinate" else
      "plot.vars must identify a structural Z or X coordinate", call. = FALSE)
  effect <- gradients && j %in% schema$categorical
  if (gradients && !effect && !is.numeric(data[[j]]))
    stop("an IV partial derivative requires a continuous Z coordinate", call. = FALSE)
  neval <- .np_iv_validate_integer(neval, "neval", 1L)
  axis <- .np_plot_conmode_grid_values(data[[j]], neval, c(0, 1))
  slice <- function(d) {
    row <- .np_plot_conmode_base_row(d, rep(.5, ncol(d)))
    row[rep(1L, length(axis)), , drop = FALSE]
  }
  ze <- slice(z)
  xe <- if (!is.null(x)) slice(x)
  if (j <= ncol(z)) ze[[j]] <- axis else xe[[j-ncol(z)]] <- axis
  partial <- if (effect) schema$labels[j] else if (gradients)
    sum(vapply(data[seq_len(j)], is.numeric, logical(1))) else 1L
  op <- .np_iv_prepare(s, "npregiv", ze, xe, as.integer(gradients), partial)
  value <- drop(op$apply(s$response)) + op$offset()
  fixed <- c(as.list(ze[1L,,drop=FALSE]), if (!is.null(xe)) as.list(xe[1L,,drop=FALSE]))
  if (!is.null(schema)) names(fixed) <- schema$labels
  ans <- list(variable = names(data)[j], training = data[j], x = axis, y = value,
              fixed = fixed[-j], effect = effect, exogenous = j > ncol(z))
  if (keep.sites) ans$sites <- list(z = ze, x = xe, variable = j, partial = partial)
  ans
}

.np_iv_plot_auto_range <- function(values, axis, logged = FALSE) {
  values <- suppressWarnings(as.double(values))
  keep <- is.finite(values)
  if (isTRUE(logged))
    keep <- keep & values > 0
  if (!any(keep)) {
    qualifier <- if (isTRUE(logged)) "finite positive" else "finite"
    stop(sprintf("no %s values are available for the automatic %s-axis limits",
                 qualifier, axis),
         call. = FALSE)
  }
  range(values[keep])
}

# Keep graphical ownership and NULL policy aligned with .np_iv_plot_replay_spec;
# test-iv-replay-frame-arguments.R compares the actual fresh/replay primitives.
.np_iv_plot_spec <- function(object,
                             family = c("npregiv", "npregivderiv"),
                             gradients,
                             data_overlay,
                             data_rug,
                             dots, plot.vars = NULL, neval = NULL, keep.sites = FALSE) {
  family <- match.arg(family)
  gradients <- npValidateScalarLogical(gradients, "gradients")
  data_overlay <- npValidateScalarLogical(data_overlay, "data.overlay")
  data_rug <- npValidateScalarLogical(data_rug, "data.rug")

  z <- object[["z"]]
  shaped <- object[["iv.shape.display"]]
  slice <- NULL
  if (family=="npregivderiv" && !is.null(object[["conditional.support"]])) {
    slice <- .np_iv_x_slice(object,gradients,neval)
    z <- slice$training
  }
  if (family=="npregivderiv" && !is.null(object[["iv.record"]][["finite"]])) {
    slice <- .np_iv_fd_slice(object,gradients)
    z <- slice$training
  }
  if (family == "npregiv" && (!is.null(plot.vars) || !is.null(neval) ||
      (gradients && !is.null(object[["iv.record"]][["effects"]])) ||
      (NCOL(z) > 1L && !is.null(object[["iv.record"]])))) {
    if (!is.null(shaped)) stop("IV shape displays use the fitted enforcement coordinates", call. = FALSE)
    slice <- .np_iv_plot_slice(object, plot.vars, if (is.null(neval)) 50L else neval, gradients, keep.sites)
    z <- slice$training
  }
  if (is.null(z) || NCOL(z) != 1L)
    stop("only univariate z is supported", call. = FALSE)
  training.x <- .np_iv_plot_column(z, "z")
  zname <- names(z)[[1L]]
  if (is.null(zname) || is.na(zname) || !nzchar(zname))
    zname <- "z"

  enforced <- !is.null(shaped) && identical(gradients, shaped$target == "derivative")
  if (enforced) {
    curve <- list(x = shaped$nodes, y = shaped$values, evaluated = TRUE)
  } else if (!is.null(slice)) {
    curve <- list(x = slice$x, y = slice$y, evaluated = TRUE)
  } else if (identical(family, "npregiv")) {
    curve <- if (isTRUE(gradients)) {
      .np_iv_plot_curve(object,
                        training.field = "phi.deriv.1",
                        evaluation.field = "phi.deriv.eval.1",
                        first.column = TRUE)
    } else {
      .np_iv_plot_curve(object,
                        training.field = "phi",
                        evaluation.field = "phi.eval")
    }
  } else {
    curve <- if (isTRUE(gradients)) {
      .np_iv_plot_curve(object,
                        training.field = "phi.prime",
                        evaluation.field = "phi.prime.eval")
    } else {
      .np_iv_plot_curve(object, training.field = "phi")
    }
  }

  fixed <- if (!is.null(slice)) slice$fixed else object[["iv.conditioning"]]
  if (!is.null(slice) && length(object[["iv.conditioning"]]))
    fixed <- c(object[["iv.conditioning"]], fixed)
  if (!"sub" %in% names(dots)) {
    if (length(fixed)) dots$sub <- paste(names(fixed),
      vapply(fixed, function(v) format(v, digits=4L), character(1L)),
      sep = " = ", collapse = ", ")
    if (!is.null(shaped)) dots$sub <- if (enforced)
      sprintf("Shape-constrained %s at %d enforcement sites", shaped$target, length(shaped$nodes))
    else sprintf("Tilted fit with constraints on the %s", shaped$target)
  }

  dot.names <- names(dots)
  take <- function(name, default = NULL) {
    index <- which(dot.names == name)
    if (!length(index))
      return(default)
    value <- dots[[index[[1L]]]]
    dots <<- dots[-index[[1L]]]
    dot.names <<- dot.names[-index[[1L]]]
    value
  }

  plot.type <- take("type", "l")
  plot.xlab <- take("xlab", zname)
  plot.ylab <- take(
    "ylab",
    if (isTRUE(gradients)) {
      .np_plot_gradient_axis_label(target = "y", predictor = zname, categorical = isTRUE(slice$effect))
    } else {
      "y"
    }
  )
  user.xlim <- take("xlim", NULL)
  user.ylim <- take("ylim", NULL)
  user.col <- take("col", NULL)
  user.lty <- take("lty", NULL)
  user.lwd <- take("lwd", 2)
  user.pch <- take("pch", NULL)
  user.cex <- take("cex", NULL)
  user.bg <- take("bg", NULL)

  overlay <- isTRUE(data_overlay) && !isTRUE(gradients)
  continuous <- is.numeric(curve$x) && is.numeric(training.x) &&
    !is.factor(curve$x) && !is.ordered(curve$x) &&
    !is.factor(training.x) && !is.ordered(training.x)
  rug <- isTRUE(data_rug) && isTRUE(continuous)

  training.y <- NULL
  if (isTRUE(overlay)) {
    training.y <- as.vector(object[["y"]])
    if (length(training.x) != length(training.y))
      stop("stored training coordinates and responses have different lengths",
           call. = FALSE)
  }

  log.value <- dots[["log"]]
  valid.log <- is.character(log.value) && length(log.value) == 1L &&
    !is.na(log.value)
  log.x <- valid.log && grepl("x", log.value, fixed = TRUE)
  log.y <- valid.log && grepl("y", log.value, fixed = TRUE)

  resolved.xlim <- user.xlim
  if (is.null(resolved.xlim) && isTRUE(continuous)) {
    x.values <- curve$x
    if (isTRUE(overlay) || isTRUE(rug))
      x.values <- c(x.values, training.x)
    resolved.xlim <- .np_iv_plot_auto_range(x.values, "x", logged = log.x)
  }

  resolved.ylim <- user.ylim
  if (is.null(resolved.ylim)) {
    y.values <- curve$y
    if (isTRUE(overlay))
      y.values <- c(y.values, training.y)
    resolved.ylim <- .np_iv_plot_auto_range(y.values, "y", logged = log.y)
  }

  curve.order <- order(curve$x, na.last = TRUE)
  curve.args <- list(
    x = curve$x[curve.order],
    y = curve$y[curve.order],
    type = plot.type,
    xlab = plot.xlab,
    ylab = plot.ylab,
    lwd = user.lwd
  )
  if (!is.null(resolved.xlim)) curve.args[["xlim"]] <- resolved.xlim
  if (!is.null(resolved.ylim)) curve.args[["ylim"]] <- resolved.ylim
  if (!is.null(user.col)) curve.args[["col"]] <- user.col
  if (!is.null(user.lty)) curve.args[["lty"]] <- user.lty
  if (!isTRUE(overlay)) {
    if (!is.null(user.pch)) curve.args[["pch"]] <- user.pch
    if (!is.null(user.cex)) curve.args[["cex"]] <- user.cex
    if (!is.null(user.bg)) curve.args[["bg"]] <- user.bg
  }

  overlay.args <- list()
  if (!is.null(user.col)) overlay.args[["col"]] <- user.col
  if (!is.null(user.pch)) overlay.args[["pch"]] <- user.pch
  if (!is.null(user.cex)) overlay.args[["cex"]] <- user.cex
  if (!is.null(user.bg)) overlay.args[["bg"]] <- user.bg

  result <- list(
    family = family,
    variable = zname,
    conditioning = fixed,
    shape = if (!is.null(shaped)) list(target=shaped$target, at=shaped$at,
                                        nodes=shaped$nodes, enforced=enforced),
    gradients = gradients,
    evaluated = curve$evaluated,
    continuous = continuous,
    overlay = overlay,
    rug = rug,
    curve.args = curve.args,
    frame.args = dots,
    overlay.x = training.x,
    overlay.y = training.y,
    overlay.args = overlay.args,
    rug.x = training.x
  )
  if (keep.sites && !is.null(slice)) result$sites <- slice$sites
  if (isTRUE(slice$exogenous)) result$exogenous <- TRUE
  if (isTRUE(slice$effect)) result$contrast <- .np_plot_data_contrast(data.frame(axis=curve.args$x), 1L)
  result
}

# Mirror .np_iv_plot_spec graphical ownership and NULL policy; the fresh/replay
# primitive contract in test-iv-replay-frame-arguments.R protects both sides.
.np_iv_plot_replay_spec <- function(spec, dots) {
  # Preserve IV replay's named-list policy; route accepted graphics to the
  # same owners as .np_iv_plot_spec without touching stored numerical data.
  overrides <- utils::modifyList(list(), dots, keep.null = TRUE)
  curve.names <- c("type", "xlab", "ylab", "xlim", "ylim", "col", "lty", "lwd")
  point.names <- c("col", "pch", "cex", "bg")
  if (!isTRUE(spec[["overlay"]]))
    curve.names <- union(curve.names, point.names)
  for (name in intersect(names(overrides), curve.names)) {
    if (name %in% c("col", "lty", "pch", "cex", "bg") &&
        is.null(overrides[[name]]))
      spec[["curve.args"]][[name]] <- NULL
    else
      spec[["curve.args"]][name] <- overrides[name]
  }
  for (name in intersect(names(overrides), point.names))
    spec[["overlay.args"]][[name]] <- overrides[[name]]
  frame.names <- setdiff(names(overrides), union(curve.names, point.names))
  spec[["frame.args"]] <- utils::modifyList(
    spec[["frame.args"]], overrides[frame.names], keep.null = TRUE)

  log.value <- spec[["frame.args"]][["log"]]
  valid.log <- is.character(log.value) && length(log.value) == 1L &&
    !is.na(log.value)
  for (axis in c("x", "y")) {
    limit <- paste0(axis, "lim")
    if (!(limit %in% names(overrides)) || !is.null(overrides[[limit]]))
      next
    if (axis == "x" && !isTRUE(spec[["continuous"]]))
      next
    values <- spec[["curve.args"]][[axis]]
    if (isTRUE(spec[["overlay"]]))
      values <- c(values, spec[[paste0("overlay.", axis)]])
    else if (axis == "x" && isTRUE(spec[["rug"]]))
      values <- c(values, spec[["rug.x"]])
    spec[["curve.args"]][[limit]] <- .np_iv_plot_auto_range(
      values, axis, logged = valid.log && grepl(axis, log.value, fixed = TRUE))
  }
  spec
}

.np_iv_plot_render <- function(spec) {
  curve.args <- spec[["curve.args"]]
  frame.args <- spec[["frame.args"]]

  if (isTRUE(spec[["overlay"]])) {
    if (isTRUE(spec[["continuous"]])) {
      initial.args <- curve.args
      initial.args[["type"]] <- "n"
      initial.args[["col"]] <- NULL
      initial.args[["lty"]] <- NULL
      initial.args[["lwd"]] <- NULL
      do.call(plot, .np_plot_literal_labels(.np_plot_merge_override_args(initial.args, frame.args)))
      do.call(
        .np_plot_overlay_points_1d,
        c(list(x = spec[["overlay.x"]], y = spec[["overlay.y"]]),
          spec[["overlay.args"]])
      )
      line.args <- curve.args[c("x", "y", "type", "col", "lty", "lwd")]
      line.args <- line.args[!vapply(line.args, is.null, logical(1L))]
      do.call(lines, line.args)
    } else {
      initial.args <- list(
        x = spec[["overlay.x"]],
        y = spec[["overlay.y"]],
        type = "p",
        xlab = curve.args[["xlab"]],
        ylab = curve.args[["ylab"]],
        xlim = curve.args[["xlim"]],
        ylim = curve.args[["ylim"]]
      )
      initial.args <- .np_plot_merge_override_args(
        .np_plot_merge_override_args(initial.args, spec[["overlay.args"]]),
        frame.args)
      do.call(plot, .np_plot_literal_labels(initial.args))
      line.args <- curve.args[c("x", "y", "type", "col", "lty", "lwd")]
      line.args <- line.args[!vapply(line.args, is.null, logical(1L))]
      do.call(lines, line.args)
    }
  } else {
    do.call(plot, .np_plot_literal_labels(.np_plot_merge_override_args(curve.args, frame.args)))
  }

  if (isTRUE(spec[["rug"]]))
    .np_plot_draw_rug_1d(x = spec[["rug.x"]])

  invisible(NULL)
}

fitted.npregiv <- function(object, ...) {
  .np_iv_restore_omit(object, object$phi)
}

gradients.npregiv <- function(x, ..., se = FALSE, gradient.order = NULL) {
  .np_reject_gradient_order_alias(substitute(list(...))[-1L], "gradients.npregiv", suggest=TRUE)
  extract.se <- !missing(se) && npValidateScalarLogical(se, "se")
  if (extract.se && ...length())
    stop("IV slope SE extraction uses stored training rows. For other sites refit with frozen tuning and the evaluation grid.", call.=FALSE)
  if (!is.null(x[["iv.record"]][["effects"]]))
    return(.np_iv_effect_gradients(x, extract.se, gradient.order))
  suffix <- if (extract.se) ".se" else ""
  first <- x[[paste0("phi.deriv.1", suffix)]]
  if (is.null(gradient.order) && is.null(first)) {
    if (extract.se) stop("Standard errors for the reported IV slopes are unavailable for this fit.", call.=FALSE)
    stop("structural derivatives are not available in this npregiv object", call.=FALSE)
  }
  if (is.null(gradient.order)) return(.np_iv_restore_omit(x, first))
  template <- x[["phi.deriv.1"]]
  if (is.null(template)) stop("This IV fit has no stored continuous partial derivatives", call.=FALSE)
  order <- npValidateGlpGradientOrder("lp",gradient.order,NCOL(template))
  if (any(order > 2L)) stop("IV fits store at most second-order partials", call.=FALSE)
  value <- as.matrix(template)
  for (j in seq_along(order)) {
    column <- x[[paste0("phi.deriv.",order[j],suffix)]]
    if (is.null(column))
      stop("The requested IV partial derivative or its standard error is unavailable for column ", j, call.=FALSE)
    value[,j] <- as.matrix(column)[,j]
  }
  .np_iv_restore_omit(x,value)
}

residuals.npregiv <- function(object, ...) {
  if (NROW(object$y) != length(object$phi))
    stop("the stored structural function is not aligned with the training rows",
         call. = FALSE)
  ans <- as.vector(object$y) - as.vector(object$phi)
  if (is.null(object$omit)) ans else naresid(object$omit, ans)
}

fitted.npregivderiv <- function(object, ...) {
  .np_iv_restore_omit(object, object$phi)
}

gradients.npregivderiv <- function(x, ..., se=FALSE, gradient.order=NULL) {
  .np_reject_gradient_order_alias(substitute(list(...))[-1L],
                                  "gradients.npregivderiv")
  if (!is.null(gradient.order) && npValidateGlpGradientOrder("lp",gradient.order,1L) != 1L)
    stop("The direct IV fit supplies a first derivative.",call.=FALSE)
  if (!missing(se) && npValidateScalarLogical(se,"se")) {
    if (...length()) stop("Direct IV slope SE extraction uses stored training rows. Refit with the evaluation grid for other sites.",call.=FALSE)
    value <- x[["phi.prime.se"]]
    if (is.null(value)) stop("Direct IV slope standard errors require a fit with se = TRUE.",call.=FALSE)
    return(.np_iv_restore_omit(x,value))
  }
  if (is.null(x$phi.prime))
    stop("structural derivatives are not available in this npregivderiv object",
         call. = FALSE)
  .np_iv_restore_omit(x, x$phi.prime)
}

residuals.npregivderiv <- function(object, ...) {
  if (NROW(object$y) != length(object$phi))
    stop("the stored structural function is not aligned with the training rows",
         call. = FALSE)
  ans <- as.vector(object$y) - as.vector(object$phi)
  if (is.null(object$omit)) ans else naresid(object$omit, ans)
}

print.summary.npregiv <- function(x, ...) .np_iv_print_summary(x)

print.summary.npregivderiv <- function(x, ...) .np_iv_print_summary(x)
