# A native vector has no column identity of its own. Preserve the fitted role
# at the conversion boundary; named frames/matrices keep their explicit identity.
.np_native_vector_frame_names <- function(frame, was.vector, bws) {
  columns <- bws[["xnames", exact = TRUE]]
  if (isTRUE(was.vector) && ncol(frame) == 1L &&
      is.character(columns) && length(columns) == 1L)
    names(frame) <- columns
  frame
}

# Native bandwidth-object fits share the evaluation roles already supported by
# fitted-object predict methods. Do not consult a call or an ambient frame.
.np_args_with_defaults <- function(defaults, explicit) {
  c(defaults[!names(defaults) %in% names(explicit)], explicit)
}

# Match positions/partial names before retained training data fills omissions.
# Match integer tokens, not argument values: language objects remain data and
# no supplied expression is evaluated again. Prediction reserves training slots.
.np_match_native_args <- function(args, definition, retained = character()) {
  if (!length(args)) return(args)
  nms <- names(args)
  formal.names <- names(formals(definition))
  if (!is.null(nms) && all(nzchar(nms)) && all(nms %in% formal.names))
    return(args)
  tokens <- as.list(seq_along(args))
  names(tokens) <- nms
  match.tokens <- function(x) as.list(match.call(definition,
    as.call(c(list(as.name("native"), bws = 0L), x)),
    expand.dots = TRUE))[-1L]
  if (length(retained)) {
    named <- if (is.null(nms)) rep(FALSE, length(args)) else nzchar(nms)
    supplied <- names(match.tokens(tokens[named]))
    reserve <- setdiff(retained, supplied)
    tokens <- c(setNames(rep(list(0L), length(reserve)), reserve), tokens)
  }
  matched <- match.tokens(tokens)
  positions <- unlist(matched, use.names = FALSE)
  keep <- positions > 0L
  setNames(args[positions[keep]], names(matched)[keep])
}

.np_retained_training_args <- function(bws, roles, explicit, definition,
                                       training = names(roles)) {
  explicit <- .np_match_native_args(explicit, definition)
  # NULL required training values must not re-enter the retained call dispatcher.
  # Optional defaults (and non-training arguments) keep their existing semantics.
  for (arg in intersect(training, names(explicit))) {
    if (is.null(explicit[[arg]])) {
      default <- formals(definition)[[arg]]
      if (is.call(default) && identical(default[[1L]], quote(stop)))
        stop(sprintf("training data '%s' missing", arg), call. = FALSE)
    }
  }
  # Response-only replacement retains the design (e.g. a wild bootstrap).
  # A replaced design must still supply every required training role.
  if (!any(setdiff(training, "tydat") %in% names(explicit))) {
    for (arg in setdiff(names(roles), names(explicit)))
      explicit[arg] <- list(.np_eval_bws_call_arg(bws, roles[[arg]]))
  } else {
    # A missing dispatch role would otherwise re-enter this call method.
    # Preserve concrete-method required roles and optional defaults (e.g. z=x).
    for (arg in setdiff(training, names(explicit))) {
      default <- formals(definition)[[arg]]
      if (is.call(default) && identical(default[[1L]], quote(stop)))
        stop(sprintf("training data '%s' missing", arg), call. = FALSE)
    }
  }
  .np_args_with_defaults(list(bws = bws), explicit)
}

.np_native_newdata_parts <- function(newdata, groups, where) {
  # Preserve the established positional input for an unnamed single-role
  # matrix/vector. Once names are supplied, they identify variables, not rows.
  named <- is.data.frame(newdata) ||
    (!is.null(dim(newdata)) && !is.null(colnames(newdata)))
  nd <- toFrame(newdata)
  if (length(groups) == 1L && !named)
    return(setNames(list(nd), names(groups)))
  required <- unlist(groups, use.names = FALSE)
  if (any(lengths(groups) == 0L) || anyNA(required) || any(!nzchar(required)) ||
      anyDuplicated(required) || is.null(names(nd)) || anyNA(names(nd)) ||
      any(!nzchar(names(nd))) || anyDuplicated(names(nd)))
    stop(sprintf("%s: native 'newdata' roles are ambiguous; supply %s explicitly",
                 where, paste(shQuote(names(groups)), collapse = " and ")),
         call. = FALSE)
  if (!all(required %in% names(nd)))
    stop(sprintf("%s: 'newdata' must include columns %s, or supply %s explicitly",
                 where, paste(shQuote(required), collapse = ", "),
                 paste(shQuote(names(groups)), collapse = " and ")),
         call. = FALSE)
  lapply(groups, function(columns) nd[, columns, drop = FALSE])
}

# A successful fit can expose an external vector under a different name from
# its fitted predictor. Consult only the invocation that owns the public result.
# Shape flags survive conversions in that invocation without retaining data.
.np_grid_vector <- function(x) {
  !is.null(x) && is.atomic(x) && is.null(attr(x, "dim", exact = TRUE))
}

.np_restore_grid_names <- function(fit, call, caller, vectors = list(),
                                   keep.literal.training = FALSE) {
  if (!is.list(fit)) return(fit)
  # The coordinator owns the public expression. Payload bindings on a rank
  # are private. Local and manual calls can also set the context flag.
  if (.npRmpi_autodispatch_in_context()) {
    for (id in ls(.npRmpi_invocations, all.names = TRUE))
      if (identical(caller, .npRmpi_invocations[[id]])) return(fit)
  }
  training <- isTRUE(fit[["trainiseval", exact = TRUE]])
  type <- class(fit)[1L]
  roles <- switch(type,
    npdensity = , npdistribution = if (!training) "edat",
    npregression = if (training) "txdat" else "exdat",
    npkernelsum = if (!training) "exdat",
    qregression = if (training) "txdat" else "exdat",
    conmode = , condensity = , condistribution =
      if (training) c("txdat", "tydat") else c("exdat", "eydat"),
    plregression = , smoothcoefficient =
      if (training) c("txdat", "tzdat") else c("exdat", "ezdat"))
  if (!length(roles)) return(fit)

  frame <- parent.frame()
  dots <- as.list(call[["...", exact = TRUE]])
  for (role in roles) {
    expr <- call[[role, exact = TRUE]]
    in.dots <- is.null(expr)
    index <- if (in.dots) match(role, names(dots), nomatch = 0L) else 0L
    if (in.dots && !index) next
    if (in.dots) expr <- dots[[index]]
    bare <- vectors[[role, exact = TRUE]]
    if (is.null(bare)) {
      value <- if (in.dots)
        eval(substitute(...elt(I), list(I = index)), frame)
      else get(role, envir = frame, inherits = FALSE)
      bare <- .np_grid_vector(value)
    }
    if (!bare) next

    expr <- .np_formula_dot_expression(expr, caller)
    # When training is also the evaluation sample a materialized argument
    # already carries the established training name on the fitted result.
    if (training && keep.literal.training && !(is.symbol(expr) || is.call(expr))) next
    label <- if (is.symbol(expr) || is.call(expr)) paste(deparse(expr), collapse = "") else role
    axis <- substr(role, 2L, 2L)
    if (type == "smoothcoefficient" && !is.data.frame(fit$eval)) {
      field <- if (axis == "x") "exdat" else "ezdat"
      if (is.data.frame(fit$eval[[field]]) && ncol(fit$eval[[field]]) == 1L &&
          !identical(names(fit$eval[[field]]), label))
        names(fit$eval[[field]]) <- label
    } else if (type == "plregression") {
      if (axis == "x" && ncol(fit$evalx) == 1L) {
        names(fit$evalx) <- fit$data.xnames <- label
        names(fit$xcoef) <- label
        if (length(fit$xcoeferr)) names(fit$xcoeferr) <- label
        if (length(fit$xcoefvcov)) dimnames(fit$xcoefvcov) <- list(label, label)
      } else if (axis == "z" && ncol(fit$evalz) == 1L) {
        names(fit$evalz) <- fit$data.znames <- label
      }
    } else {
      field <- switch(type, qregression = , conmode = , condensity = , condistribution =
        if (axis == "x") "xeval" else "yeval", "eval")
      if (is.data.frame(fit[[field]]) && ncol(fit[[field]]) == 1L &&
          !identical(names(fit[[field]]), label))
        names(fit[[field]]) <- label
    }
  }
  fit
}

# Native constructors own these names. Apply them only to a successful new
# bandwidth, after validation has used the original data and diagnostic labels.
.np_bw_vector_label <- function(value, expr, caller) {
  if (!.np_grid_vector(value) || !(is.symbol(expr) || is.call(expr))) return(NULL)
  expr <- .np_formula_dot_expression(expr, caller)
  if (is.symbol(expr) || is.call(expr)) paste(deparse(expr), collapse = "")
}

.np_bw_axis_names <- function(bw, axis, label) {
  field <- paste0(axis, "names")
  old <- bw[[field, exact = TRUE]]
  if (is.null(label) || length(old) != 1L || identical(old, label)) return(bw)
  # A vector supplied for this role owns precisely one column. Names on the
  # values inside a factor descriptor or on observations belong to the data.
  rename <- function(value) {
    if (!is.null(value) && identical(names(value), old)) names(value) <- label
    value
  }
  bw <- updateBwNameMetadata(stats::setNames(list(label), field), bw)
  descriptor <- paste0(axis, "dati")
  if (is.list(bw[[descriptor, exact = TRUE]])) {
    bw[[descriptor]] <- lapply(bw[[descriptor]], rename)
    if (is.list(bw[["dati", exact = TRUE]][[axis, exact = TRUE]]))
      bw$dati[[axis]] <- lapply(bw$dati[[axis]], rename)
  }
  conditional <- inherits(bw, c("conbandwidth", "condbandwidth"))
  smooth.axis <- if (inherits(bw, c("scbandwidth", "plbandwidth")) &&
                     length(bw[["znames", exact = TRUE]])) "z" else "x"
  indexes <- if (conditional) paste0("i", axis, c("con", "uno", "ord")) else
    if (axis == smooth.axis) c("icon", "iuno", "iord", "sdev")
  for (key in intersect(indexes, names(bw))) bw[[key]] <- rename(bw[[key]])
  training <- paste0(axis, "dat")
  frame <- bw[[".np.native.training", exact = TRUE]][[training, exact = TRUE]]
  if (is.data.frame(frame)) bw$.np.native.training[[training]] <- rename(frame)

  if (inherits(bw, "plbandwidth")) {
    if (axis == "z")
      bw$bw <- lapply(bw$bw, .np_bw_axis_names, axis = "x", label = label)
    if (axis == "x" && length(bw$bw) == 2L) {
      bw$bw[[2L]] <- .np_bw_axis_names(bw$bw[[2L]], "y", label)
      if (identical(names(bw$bw)[2L], old)) names(bw$bw)[2L] <- label
    }
  }
  bw
}

.np_bw_finish_names <- function(bw, labels) {
  for (axis in names(labels))
    bw <- .np_bw_axis_names(bw, axis, labels[[axis]])
  bw
}
