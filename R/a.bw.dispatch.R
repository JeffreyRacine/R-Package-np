.np_missing_binding_sentinel <- new.env(parent = emptyenv())

.np_try_eval_in_frames <- function(expr, eval_env = parent.frame(), enclos = NULL, search_frames = TRUE) {
  if (!is.language(expr))
    return(list(ok = TRUE, value = expr, error = NULL))

  sym <- NULL
  not_found <- .np_missing_binding_sentinel
  if (is.symbol(expr)) {
    sym <- as.character(expr)
  }

  if (!is.null(sym) && is.environment(eval_env)) {
    get_dot_value <- function(env) {
      dots <- tryCatch(
        eval(substitute(list(...)), envir = env),
        error = function(e) not_found
      )
      if (identical(dots, not_found) || !is.list(dots))
        return(not_found)
      dot_names <- names(dots)
      if (is.null(dot_names) || !(sym %in% dot_names))
        return(not_found)
      dots[[which(dot_names == sym)[1L]]]
    }
    eval_symbol <- function(env) {
      tryCatch(eval(expr, envir = env), error = function(e) not_found)
    }

    sym_val <- get0(sym, envir = eval_env, inherits = TRUE, ifnotfound = not_found)
    if (!identical(sym_val, not_found))
      return(list(ok = TRUE, value = sym_val, error = NULL))
    sym_val <- get_dot_value(eval_env)
    if (!identical(sym_val, not_found))
      return(list(ok = TRUE, value = sym_val, error = NULL))
    sym_val <- eval_symbol(eval_env)
    if (!identical(sym_val, not_found))
      return(list(ok = TRUE, value = sym_val, error = NULL))

    first_error <- simpleError(sprintf("object '%s' not found", sym))
    if (!isTRUE(search_frames))
      return(list(ok = FALSE, value = NULL, error = first_error))

    frames <- sys.frames()
    for (i in rev(seq_along(frames))) {
      env_i <- frames[[i]]
      if (identical(env_i, eval_env))
        next
      if (is.environment(env_i)) {
        sym_val <- get0(sym, envir = env_i, inherits = TRUE, ifnotfound = not_found)
        if (!identical(sym_val, not_found))
          return(list(ok = TRUE, value = sym_val, error = NULL))
        sym_val <- get_dot_value(env_i)
        if (!identical(sym_val, not_found))
          return(list(ok = TRUE, value = sym_val, error = NULL))
        sym_val <- eval_symbol(env_i)
        if (!identical(sym_val, not_found))
          return(list(ok = TRUE, value = sym_val, error = NULL))
      }
    }

    return(list(ok = FALSE, value = NULL, error = first_error))
  }

  eval_once <- if (is.null(enclos)) {
    # Intentional dynamic evaluation: selector/formula NSE semantics require
    # frame-aware call evaluation across caller frames.
    # Guarded by helper contracts in tests/testthat:
    # - test-call-eval-helpers-contract.R
    # - test-bw-eval-helper-contract.R
    function(env) tryCatch(
      list(ok = TRUE, value = eval(expr, envir = env), error = NULL),
      error = function(e) list(ok = FALSE, value = NULL, error = e))
  } else {
    # Same contract path when an explicit enclos is supplied.
    function(env) tryCatch(
      list(ok = TRUE, value = eval(expr, envir = env, enclos = enclos), error = NULL),
      error = function(e) list(ok = FALSE, value = NULL, error = e))
  }

  val <- eval_once(eval_env)
  if (isTRUE(val$ok))
    return(val)

  first_error <- val$error
  if (!isTRUE(search_frames))
    return(list(ok = FALSE, value = NULL, error = first_error))

  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    env_i <- frames[[i]]
    if (identical(env_i, eval_env))
      next
    val_i <- eval_once(env_i)
    if (isTRUE(val_i$ok))
      return(val_i)
  }

  list(ok = FALSE, value = NULL, error = first_error)
}

.np_formula_expand_call <- function(call_obj, caller_env = parent.frame()) {
  if (any(vapply(as.list(call_obj)[-1L], identical, logical(1L), quote(...)))) {
    call_obj <- match.call(definition = function(...) NULL, call = call_obj,
                           expand.dots = TRUE, envir = caller_env)
    # Keep references to the original dot promises, including subset. Its
    # data-mask evaluation belongs to the model-frame owner below.
  }
  call_obj
}

.np_formula_dot_expression <- function(expr, caller_env) {
  if (is.symbol(expr) && grepl("^\\.\\.[0-9]+$", as.character(expr))) {
    index <- as.integer(substring(as.character(expr), 3L))
    # Labels need syntax only. Lexically inherited dots can outlive their call;
    # substitute them without forcing values or requiring an active invocation.
    while (!exists("...", envir = caller_env, inherits = FALSE) &&
           !identical(caller_env, emptyenv()))
      caller_env <- parent.env(caller_env)
    expressions <- eval(quote(substitute(list(...))), envir = caller_env)
    if (index > 0L && index < length(expressions)) return(expressions[[index + 1L]])
  }
  expr
}

.np_formula_value <- function(formula = NULL, bws, data, data.name = "xdat") {
  if (inherits(formula, "formula"))
    return(list(formal = "formula", value = formula, data.name = data.name))
  if (!missing(bws) && inherits(bws, "formula"))
    return(list(formal = "bws", value = bws, data.name = data.name))
  if (!missing(data) && inherits(data, "formula"))
    return(list(formal = data.name, value = data, data.name = data.name))
  NULL
}

.np_bw_native_values <- function(call_obj, map, frame, caller_env) {
  if (is.null(map)) return(list(call = call_obj, expressions = list(), values = list()))
  if (!is.environment(frame) || is.null(names(map)) ||
      anyDuplicated(names(map)) || any(!nzchar(names(map))))
    stop("invalid native bandwidth handoff", call. = FALSE)
  if ("na.action" %in% names(call_obj)) {
    dots <- eval(quote(substitute(list(...))), envir = frame)[-1L]
    if (length(.np_missing_na_dots(dots, frame))) call_obj$na.action <- NULL
  }
  tagged <- call_obj
  indices <- seq_along(tagged)[-1L]
  for (i in indices) tagged[[i]] <- i
  matcher <- function(...) NULL
  formals(matcher) <- as.pairlist(c(
    stats::setNames(rep(alist(value = ), length(map)), names(map)), alist(... = )))
  matched <- match.call(matcher, tagged, expand.dots = TRUE)
  expressions <- list()
  values <- list()
  for (name in intersect(names(map), names(matched))) {
    index <- matched[[name]]
    source <- as.name(map[[name]])
    if (eval(call("missing", source), envir = frame)) {
      # A selector-native spelling can live in the fitter's dots. Use its
      # original promise, not the expression captured from the caller.
      dots <- eval(quote(substitute(list(...))), envir = frame)[-1L]
      dot.index <- match(name, names(dots), nomatch = 0L)
      if (!dot.index) next
      value <- eval(substitute(...elt(I), list(I = dot.index)), envir = frame)
    } else {
      value <- eval(source, envir = frame)
    }
    expressions[name] <- list(.np_formula_dot_expression(call_obj[[index]], caller_env))
    binding <- paste0(".np_native_", name)
    values[binding] <- list(value)
    call_obj[[index]] <- as.name(binding)
  }
  list(call = call_obj, expressions = expressions, values = values)
}

.np_bw_formula_promises <- function(call_obj, formula.index, map, frame, caller_env) {
  if (is.null(map) || is.null(formula.index))
    return(list(call = call_obj, expressions = list()))
  tagged <- call_obj
  for (i in seq_along(tagged)[-1L]) tagged[[i]] <- i
  native.matcher <- function(...) NULL
  formals(native.matcher) <- as.pairlist(c(
    stats::setNames(rep(alist(value = ), length(map)), names(map)), alist(... = )))
  native <- match.call(native.matcher, tagged, expand.dots = FALSE)
  # Determine selector formula roles without evaluating any argument. The
  # original default's formal map still owns positional native/data slots.
  names(tagged)[formula.index] <- "formula"
  roles <- match.call(function(formula, data, subset, na.action, call,
                              gdata = NULL, ..., bws = NULL) NULL, tagged, expand.dots = FALSE)
  dots <- eval(quote(substitute(list(...))), envir = frame)[-1L]
  dot.names <- names(dots)
  if (is.null(dot.names)) dot.names <- rep("", length(dots))
  native.dots <- native[["..."]]
  native.names <- names(native.dots)
  if (is.null(native.names)) native.names <- rep("", length(native.dots))
  expressions <- list()
  handoff <- list()
  omitted <- integer()
  # Numeric bandwidths may already have been forced by generic dispatch.
  # Reuse that same promise, just as for the formula's data/NA arguments.
  for (name in intersect(c("data", "na.action", "gdata", "bws"), names(roles))) {
    index <- roles[[name]]
    formal <- names(map)[vapply(names(map), function(n)
      identical(native[[n]], index), logical(1L))]
    if (length(formal)) {
      source <- as.name(map[[formal]])
      promise.name <- map[[formal]]
    } else {
      position <- which(vapply(as.list(native.dots), identical, logical(1L), index))
      argument <- native.names[position]
      if (length(argument) && nzchar(argument)) {
        dot <- match(argument, dot.names)
      } else {
        ordinal <- match(position, which(!nzchar(native.names)))
        dot <- which(!nzchar(dot.names))[ordinal]
      }
      if (length(dot) != 1L || is.na(dot))
        stop("cannot identify original formula data promise", call. = FALSE)
      source <- substitute(...elt(I), list(I = dot))
      promise.name <- paste0("..", dot)
    }
    if (identical(name, "na.action") &&
        .np_na_promise_missing(promise.name, frame)) {
      omitted <- c(omitted, index)
      next
    }
    expressions[name] <- list(.np_formula_dot_expression(call_obj[[index]], caller_env))
    call_obj[[index]] <- .np_formula_promise_expression(source, frame)
    handoff[name] <- list(call_obj[[index]])
  }
  if (length(omitted)) call_obj <- call_obj[-omitted]
  list(call = call_obj, expressions = expressions, handoff = handoff)
}

.np_bw_selector_finish_call <- function(call, expressions, formula.expression = NULL) {
  for (name in names(expressions)) {
    if (name %in% names(call))
      call[[name]] <- expressions[[name]]
    else if (name %in% names(call[["..."]]))
      call[["..."]][[name]] <- expressions[[name]]
  }
  if (!is.null(formula.expression)) call[["formula"]] <- formula.expression
  call
}

.np_bw_selector_call_identical <- function(a, b) {
  if (identical(a, b)) return(TRUE)
  if (!is.call(a) || !is.call(b) ||
      (is.null(attr(a, "srcref", exact = TRUE)) &&
       is.null(attr(b, "srcref", exact = TRUE)))) return(FALSE)
  attr(a, "srcref") <- NULL
  attr(b, "srcref") <- NULL
  identical(a, b)
}

.np_bw_selector_formula_call <- function(call, producer, method.frame,
                                            method.name = "formula") {
  # Only the method invoked immediately by this selector owns its public
  # syntax. Matching arguments or finding an ancestor would also match a
  # nested callback replay, which must retain its own metadata.
  ns <- asNamespace("npRmpi")
  generic <- get0(producer, envir = ns, mode = "function", inherits = FALSE)
  method <- get0(paste0(producer, ".", method.name), envir = ns,
                 mode = "function", inherits = FALSE)
  frames <- sys.frames()
  k <- which(vapply(frames, identical, logical(1L), method.frame))
  if (length(k) != 1L || k < 5L ||
      !identical(sys.function(k), method) ||
      !identical(sys.function(k - 1L), generic) ||
      !is.primitive(sys.function(k - 2L)) ||
      !.np_bw_selector_call_identical(sys.call(k - 2L), sys.call(k - 3L)) ||
      sys.parents()[[k - 2L]] != k - 3L ||
      !identical(sys.function(k - 3L), base::eval) ||
      !identical(sys.function(k - 4L), .np_eval_bw_call)) return(call)
  owner <- frames[[k - 4L]]
  descriptor <- get0(".np.bw.selector.public", envir = owner, inherits = FALSE)
  value.env <- get0("value.env", envir = owner, inherits = FALSE)
  if (!is.list(descriptor) || !is.environment(value.env) ||
      !identical(frames[[k - 2L]], value.env)) return(call)
  for (name in names(descriptor$expressions)) {
    actual <- if (name %in% names(call)) call[[name]] else call[["..."]][[name]]
    if (!identical(actual, descriptor$handoff[[name]])) return(call)
  }
  if (!is.null(descriptor$formula.expression) &&
      !identical(call[["formula"]], descriptor$handoff[["formula"]])) return(call)
  .np_bw_selector_finish_call(call, descriptor$expressions,
                             descriptor$formula.expression)
}

.np_bw_package_selector_call <- function(call_obj) {
  selector <- call_obj[[1L]]
  if (is.symbol(selector) && as.character(selector) %in%
      c("npregbw", "npplregbw", "npudensbw", "npudistbw", "npcdensbw",
        "npcdistbw", "npindexbw", "npscoefbw"))
    call_obj[[1L]] <- call("::", as.name("npRmpi"), selector)
  call_obj
}

# One owner for the selector's public call and names, including early MPI
# publication. Only the original late selector supplies call environments.
.np_bw_selector_finish <- function(result, expressions,
                                    formula.expression = NULL,
                                    value.env = NULL, caller_env = NULL,
                                    public.names = NULL) {
  if (is.list(result) && is.call(result[["call"]])) {
    result[["call"]] <- .np_bw_selector_finish_call(result[["call"]],
      expressions,
      if (!is.null(result[["formula"]])) formula.expression else NULL)
    if (!is.null(value.env) && identical(environment(result[["call"]]), value.env))
      environment(result[["call"]]) <- caller_env
  }
  if (is.list(result)) {
    for (name in names(expressions)) {
      binding <- paste0(".np_native_", name)
      field <- switch(name, dat = "xnames", xdat = "xnames",
                      ydat = "ynames", zdat = "znames")
      if (!is.null(field) && identical(result[[field]], binding)) {
        label <- if (!is.null(public.names[[name]])) public.names[[name]] else {
          text <- deparse(expressions[[name]])
          if (field != "ynames") paste(text, collapse = "") else text
        }
        result <- if (inherits(result, c("rbandwidth", "sibandwidth", "conbandwidth",
                                      "condbandwidth", "scbandwidth", "plbandwidth")) &&
                      length(label) == 1L)
          .np_bw_axis_names(result, substr(field, 1L, 1L), label)
        else updateBwNameMetadata(stats::setNames(list(label), field), result)
      }
    }
  }
  result
}

.np_eval_bw_call <- function(call_obj, caller_env = parent.frame(),
                             formula.value = NULL, native.map = NULL,
                             native.frame = NULL) {
  if (!is.call(call_obj))
    stop("bandwidth selector call is malformed", call. = FALSE)

  # Only package-generated selector heads are bound here. Arguments and
  # formula environments still belong to the original caller.
  call_obj <- .np_bw_package_selector_call(call_obj)

  formula.expression <- NULL
  formula.index <- NULL
  if (!is.null(formula.value)) {
    if (!inherits(formula.value$value, "formula"))
      stop("invalid resolved formula handoff", call. = FALSE)
    # Match positions without evaluating expressions. The selector handoff
    # retains the fitter's bws/data positions, including a positional formula
    # beside named numeric bws. Do not guess from the first unnamed argument:
    # an owner can intentionally discard its formula for explicit native data.
    tagged <- call_obj
    for (i in seq.int(2L, length(tagged))) tagged[[i]] <- i
    matcher <- function(bws, xdat, ...) NULL
    names(formals(matcher))[2L] <- formula.value$data.name
    matched <- match.call(matcher, tagged, expand.dots = TRUE)
    source <- formula.value$formal
    if (source == "bws" && "formula" %in% names(matched)) source <- "formula"
    index <- matched[[source]]
    if (!is.null(index)) {
      formula.index <- index
      formula.expression <- .np_formula_dot_expression(call_obj[[index]], caller_env)
      call_obj[[index]] <- substitute(quote(VALUE), list(VALUE = formula.value$value))
    }
  }
  # Formula ownership has now been resolved in the incumbent order. Reject
  # unsupported data before realizing native inputs for the selector handoff.
  if (is.null(formula.value) && !is.null(native.map) && "data" %in% names(call_obj))
    .np_native_data_error()
  native <- if (is.null(formula.value))
    .np_bw_native_values(call_obj, native.map, native.frame, caller_env) else
    .np_bw_formula_promises(call_obj, formula.index, native.map, native.frame, caller_env)
  # Bound values avoid deparsing an entire response vector as a variable
  # name. The child environment exists only during this selector invocation;
  # restore the public call and its owner before returning the object.
  value.env <- if (length(native$values))
    list2env(native$values, parent = caller_env) else caller_env
  # This syntax-only descriptor exists solely around the original eval. It
  # is read by the immediate formula producer, never stored in a result.
  .np.bw.selector.public <- list(
    expressions = native$expressions, formula.expression = formula.expression,
    handoff = if (is.null(formula.value)) stats::setNames(
      lapply(names(native$expressions), function(name)
        as.name(paste0(".np_native_", name))), names(native$expressions)) else
      c(native[["handoff", exact = TRUE]],
        if (!is.null(formula.index)) list(formula = call_obj[[formula.index]])))
  result <- eval(native$call, envir = value.env)
  .np.bw.selector.public <- NULL
  result <- .np_bw_selector_finish(result, native$expressions,
    formula.expression, value.env, caller_env)
  result
}

.np_bw_call_uses_nomad_degree_search <- function(call_obj, caller_env = parent.frame()) {
  if (!is.call(call_obj) || length(call_obj) < 1L)
    return(FALSE)

  original.head <- call_obj[[1L]]
  fn_expr <- .np_bw_package_selector_call(call_obj)[[1L]]
  fn <- .np_try_eval_in_frames(fn_expr, eval_env = caller_env)
  if (!isTRUE(fn$ok) || !is.function(fn$value))
    return(FALSE)

  fn_def <- fn$value
  fn_name <- if (is.symbol(original.head)) as.character(original.head) else NULL
  if (!is.null(fn_name) && nzchar(fn_name)) {
    default_name <- paste0(fn_name, ".default")
    default_fn <- get0(default_name, envir = environment(fn_def), inherits = TRUE)
    if (is.function(default_fn))
      fn_def <- default_fn
  }

  matched <- tryCatch(
    match.call(definition = fn_def, call = call_obj, expand.dots = FALSE),
    error = function(e) NULL
  )
  if (is.null(matched))
    return(FALSE)

  defaults <- formals(fn_def)
  is_missing_arg <- function(z) missing(z)
  arg_expr <- function(source, name) {
    if (is.null(source) || is.null(names(source)) || !(name %in% names(source)))
      return(NULL)
    expr <- source[[name]]
    if (is_missing_arg(expr))
      return(NULL)
    expr
  }
  arg_value <- function(name) {
    expr <- arg_expr(matched, name)
    if (is.null(expr))
      expr <- arg_expr(defaults, name)
    if (is.null(expr))
      return(NULL)
    value <- .np_try_eval_in_frames(expr, eval_env = caller_env)
    if (!isTRUE(value$ok))
      return(NULL)
    value$value
  }

  nomad <- arg_value("nomad")
  if (!is.null(nomad)) {
    nomad.mode <- tryCatch(
      npValidateNomadControl(nomad, "nomad"),
      error = function(e) "false"
    )
    if (nomad.mode %in% c("true", "auto"))
      return(TRUE)
  }

  regtype <- arg_value("regtype")
  if (is.null(regtype) || !identical(as.character(regtype)[1L], "lp"))
    return(FALSE)

  degree.select <- arg_value("degree.select")
  if (is.null(degree.select))
    return(FALSE)
  degree.select <- as.character(degree.select)[1L]
  if (!nzchar(degree.select) || identical(degree.select, "manual"))
    return(FALSE)

  search.engine <- arg_value("search.engine")
  if (is.null(search.engine))
    return(FALSE)
  search.engine <- as.character(search.engine)[1L]

  search.engine %in% c("nomad", "nomad+powell")
}

.np_bw_dispatch_target <- function(dots, data_arg_names = character(), eval_env = parent.frame(),
                                   promise.frame = NULL) {
  if (length(dots) == 0L)
    stop("invoked without arguments")

  dot.names <- names(dots)
  has.named.bws <- !is.null(dot.names) && any(dot.names == "bws")

  dispatch.call <- sys.call(sys.parent())
  value <- function(i) {
    if (is.null(promise.frame))
      return(.np_try_eval_in_frames(dots[[i]], eval_env = eval_env))
    # Force the original dot promise, not its captured syntax. UseMethod
    # forwards this same promise to the selected method. In particular an
    # error must propagate here, not cause the formula factory to be retried.
    if ("data" %in% dot.names && length(dot.names[i]) &&
        dot.names[i] %in% data_arg_names)
      .np_data_argument_preflight(dots[[i]], dot.names[i],
                                 dispatch.call, eval_env,
        value = eval(substitute(...elt(INDEX), list(INDEX = i)), envir = promise.frame))
    list(ok = TRUE, value = eval(substitute(...elt(INDEX), list(INDEX = i)),
                                envir = promise.frame))
  }

  if (!is.null(dot.names) && any(dot.names == "formula")) {
    fval <- value(which(dot.names == "formula")[1L])
    if (isTRUE(fval$ok))
      return(fval$value)
  }

  first.eval <- value(1L)
  if (!isTRUE(first.eval$ok))
    return(NULL)
  first.val <- first.eval$value
  if (inherits(first.val, "formula"))
    return(first.val)

  if (!has.named.bws)
    return(NULL)

  if (has.named.bws) {
    bval <- value(which(dot.names == "bws")[1L])
    if (isTRUE(bval$ok))
      return(bval$value)
  }

  first.val
}

.np_bw_formula_from_call <- function(call_obj, eval_env = parent.frame()) {
  if (missing(call_obj) || !is.call(call_obj))
    return(NULL)

  if (length(call_obj) < 2L)
    return(NULL)

  for (i in 2:length(call_obj)) {
    val <- .np_try_eval_in_frames(call_obj[[i]], eval_env = eval_env)
    if (isTRUE(val$ok) && inherits(val$value, "formula"))
      return(call_obj[[i]])
  }

  NULL
}

.np_bw_resolve_formula <- function(formula_obj, formula_call = NULL, eval_env = parent.frame()) {
  if (is.null(formula_call))
    return(formula_obj)

  resolved <- .np_try_eval_in_frames(formula_call, eval_env = eval_env)
  if (isTRUE(resolved$ok) && inherits(resolved$value, "formula"))
    return(resolved$value)

  formula_obj
}

.np_terms_variable_values <- function(terms_obj, data, eval_env = environment(terms_obj)) {
  if (missing(terms_obj) || is.null(terms_obj))
    return(list())

  vars <- attr(terms_obj, "variables")
  if (is.null(vars))
    return(list())

  out <- .np_try_eval_in_frames(vars, eval_env = data, enclos = eval_env)
  if (!isTRUE(out$ok) || is.null(out$value))
    return(list())
  out <- out$value
  if (!is.list(out))
    out <- as.list(out)

  out
}

.np_terms_ts_mask <- function(terms_obj, data, eval_env = environment(terms_obj)) {
  vals <- .np_terms_variable_values(terms_obj = terms_obj, data = data, eval_env = eval_env)
  if (length(vals) == 0L)
    return(logical(0))

  vapply(vals, inherits, logical(1), "ts")
}
# Used inside model.frame's predvars: formula expressions are evaluated once.
# Ordinary columns already belong to the intersection; model.frame checks their
# lengths and applies subset/na.action after the time-series alignment.
.np_formula_align_values <- function(values) {
  is.ts <- vapply(values, inherits, logical(1), "ts")
  if (!any(is.ts)) return(values)
  series <- values[is.ts]
  if (length(series) > 1L) {
    widths <- vapply(series, NCOL, integer(1))
    # ts.intersect expands mts columns. Reassemble the original expressions
    # before model.frame assigns its variable names; never recycle columns
    # back into expression slots.
    inputs <- series
    names(inputs) <- paste0(".series", seq_along(inputs))
    aligned <- do.call(stats::ts.intersect, inputs)
    if (is.null(aligned))
      stop("time-series formula variables have no common observations", call. = FALSE)
    if (NCOL(aligned) != sum(widths))
      stop("time-series formula alignment changed the number of columns", call. = FALSE)
    offsets <- c(0L, cumsum(widths))
    series <- lapply(seq_along(series), function(i) {
      columns <- offsets[[i]] + seq_len(widths[[i]])
      if (is.matrix(series[[i]])) {
        value <- aligned[, columns, drop = FALSE]
        colnames(value) <- colnames(series[[i]])
      } else {
        value <- aligned[, columns]
      }
      value
    })
  }
  values[is.ts] <- lapply(series, function(x) {
    attr(x, "tsp") <- NULL
    class(x) <- setdiff(class(x), c("ts", "mts"))
    x
  })
  values
}

.np_formula_aligned_terms <- function(tt) {
  .np_formula_validate_terms(tt)
  # A namespace-qualified prediction expression survives saved-bandwidth
  # refits/newdata without capturing a caller frame or the training data.
  attr(tt, "predvars") <- substitute(
    utils::getFromNamespace(".np_formula_align_values", PACKAGE)(VARIABLES),
    list(PACKAGE = "npRmpi", VARIABLES = attr(tt, "variables")))
  tt
}

# Conditional bandwidths retain expanded, one-sided joint terms, not ordinary
# response-bearing terms. Drop their response before rebuilding prediction
# expressions; reparsing the original formula would lose a fitted `.` expansion.
.np_formula_conditional_rhs_terms <- function(bws) {
  .np_formula_validate_syntax(bws$formula, conditional.response = TRUE)
  tt <- bws$terms
  attr(tt, "predvars") <- .np_formula_unwrap_prediction(tt)$prediction
  response <- match(bws$variableNames[["response"]], .np_formula_term_names(attr(tt, "term.labels")))
  drop.terms(tt, response)
}
