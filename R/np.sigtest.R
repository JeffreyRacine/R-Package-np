# This function implements an individual test of significance for both
# discrete (Racine, hart, Li, 2006, ER) and continuous variables
# (Racine, 1997, JBES). It accepts a data frame for explanatory data
# (mixed datatypes allowed), a vector for y for a regression model, an
# npregbw object, and a set of indices for the columns of X for which
# the test is to be run (default = all).

npsigtest <-
  function(bws, ..., B = 399){
  if (!missing(bws)) .np_shape_guard(bws)
    args <- .np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment(),
      data.roles = c("xdat", "ydat"),
      call = sys.call(), caller = parent.frame())
    npRejectLegacyBootstrapCount(names(args), "npsigtest")

    if (!missing(bws)){
      if (is.recursive(bws)){
        if (length(args) && inherits(bws, "rbandwidth"))
          .np_check_saved_bandwidth_formula(bws, args, "npsigtest")
        if (!is.null(bws$formula) && is.null(args$xdat))
          UseMethod("npsigtest",bws$formula)
        else if (is.null(bws$call) && !is.null(bws[[".np.native.training", exact = TRUE]]) &&
                 is.null(args$xdat) && !isa(bws, "npregression"))
          return(npsigtest.call(bws, ..., B = B))
#        else if (!is.null(bws$call) && is.null(args$xdat) && (class(bws) != "npregression"))
        else if (!is.null(bws$call) && is.null(args$xdat) && (!isa(bws,"npregression")))
          UseMethod("npsigtest",bws$call)
        else if (!is.call(bws))
          UseMethod("npsigtest",bws)
        else
          UseMethod("npsigtest",NULL)
      } else {
        UseMethod("npsigtest", NULL)
      }
    } else {
      UseMethod("npsigtest", NULL)
    }
  }

npsigtest.formula <-
  function(bws, data = NULL, ...){
    started <- proc.time()[["elapsed"]]
    .np_reject_fit_subset(substitute(list(...))[-1L])


    state.index <- match(".np.formula.state",
                         names(substitute(list(...))[-1L]), nomatch = 0L)
    frame.state <- if (state.index > 0L) ...elt(state.index) else NULL
    policy.index <- match("na.action", names(substitute(list(...))[-1L]), nomatch = 0L)
    if (policy.index > 0L &&
        .np_na_promise_missing(paste0("..", policy.index), environment()))
      policy.index <- 0L
    policy.override <- if (policy.index > 0L) list(na.action = ...elt(policy.index)) else list()
    tt <- terms(bws)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(bws$call), nomatch = 0)
    tmf <- bws$call[c(1,m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    if (!is.null(data))
      tmf[["data"]] <- data
    mf.args <- as.list(tmf)[-1L]
    umf <- tmf <- if (is.null(frame.state))
      .np_bws_formula_model_frame(bws, mf.args,
        data.override = !missing(data) && !is.null(data), overrides = policy.override)
    else .np_formula_frame_take(frame.state)

    ydat <- model.response(tmf)
    xdat <- tmf[, .np_formula_term_names(attr(attr(tmf, "terms"),"term.labels")), drop = FALSE]

    ev <- if (is.null(frame.state) && (is.null(data) || policy.index == 0L)) {
      npsigtest(xdat = xdat, ydat = ydat, bws = bws, ...)
    } else {
      dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
      dots$.np.formula.state <- NULL
      # The fresh/replacement frame owner has already applied this policy.
      # Retained training keeps its refusal; replacement without a policy
      # keeps the original lazy forwarding path above.
      dots$na.action <- NULL
      do.call(npsigtest, c(list(xdat = xdat, ydat = ydat, bws = bws),
                         .np_formula_options(dots, "npsigtest.formula")))
    }
    ev$call <- .np_public_replay_call(match.call(expand.dots = FALSE), "npsigtest")
    environment(ev$call) <- parent.frame()
    ev$rows.omit <- as.vector(attr(umf,"na.action"))
    ev$nobs.omit <- length(ev$rows.omit)
    return(.np_test_timed_result(ev, started))
  }

npsigtest.call <-
  function(bws, ...) {
    started <- proc.time()[["elapsed"]]
    .np_reject_fit_subset(substitute(list(...))[-1L])

  .np_reject_native_data(substitute(list(...))[-1L])

    ev <- npsigtest(xdat = .np_eval_bws_call_arg(bws, "xdat"),
                    ydat = .np_eval_bws_call_arg(bws, "ydat"),
                    bws = bws, ...)
    ev$call <- .np_public_replay_call(match.call(expand.dots = FALSE), "npsigtest")
    environment(ev$call) <- parent.frame()
    return(.np_test_timed_result(ev, started))
  }

npsigtest.npregression <-
  function(bws, ...){
    started <- proc.time()[["elapsed"]]
    .np_reject_fit_subset(substitute(list(...))[-1L])

    ev <- npsigtest(bws$bws, ...)
    ev$call <- .np_public_replay_call(match.call(expand.dots = FALSE), "npsigtest")
    environment(ev$call) <- parent.frame()
    return(.np_test_timed_result(ev, started))
  }

.np_npsig_pivot_plan <- function(pivot, xdat, index, joint) {
  if (!is.logical(pivot))
    stop("'pivot' must be a non-missing logical scalar", call. = FALSE)
  pivot <- npValidateScalarLogical(pivot, "pivot")
  effective <- rep.int(pivot, length(index))
  names(effective) <- names(xdat)[index]
  list(requested = pivot, effective = effective)
}

.np_npsig_structure <- function(bws, xdat, index) {
  # Match the fitting owner's factor levels/reference order before masking.
  xdat <- adjustLevels(xdat, bws[["xdati", exact = TRUE]])
  rows <- matrix(FALSE, nrow(xdat), length(index),
                 dimnames = list(NULL, names(xdat)[index]))
  for (column in seq_along(index)) {
    i <- index[[column]]
    variable <- xdat[[i]]
    if (!is.factor(variable))
      next
    endpoints <- npCategoricalFirstDifferenceFrames(
      xdat[, i, drop = FALSE], index = 1L, where = "npsigtest")
    rows[, column] <- as.integer(endpoints$lower[[1L]]) ==
      as.integer(endpoints$upper[[1L]])
  }
  rows
}

.np_npsig_merge_structure <- function(fit, index, structural) {
  certificate <- attr(fit, ".np.gradient.structural.zero", exact = TRUE)
  if (is.null(certificate))
    return(structural)
  if (!is.logical(certificate) ||
      !identical(dim(certificate), dim(fit$grad)))
    stop("invalid native npsigtest structural-zero certificate", call. = FALSE)
  certificate <- certificate[, index, drop = FALSE]
  # Missing evaluation rows are never certified.
  certificate[is.na(certificate)] <- FALSE
  structural | certificate
}

.np_npsig_zero_effects <- function(fit, index, structural = NULL) {
  gradient <- fit$grad[, index, drop = FALSE]
  if (is.null(structural))
    structural <- matrix(FALSE, nrow(gradient), ncol(gradient))
  if (!is.logical(structural) || anyNA(structural) ||
      !identical(dim(structural), dim(gradient)))
    stop("invalid npsigtest structural-zero mask", call. = FALSE)
  structural <- .np_npsig_merge_structure(fit, index, structural)
  vapply(seq_len(ncol(gradient)), function(column) {
    values <- gradient[!structural[, column], column]
    all(is.finite(values)) && all(values == 0)
  }, logical(1L))
}

.np_npsig_advance_bootstrap_rng <- function(num.obs, boot.num, boot.method) {
  # Preserve later predictors' donor/multiplier draws without fitting any
  # bootstrap model. Both wild laws consume the same runif vector.
  for (unused in seq_len(boot.num)) {
    if (boot.method %in% c("iid", "pairwise"))
      sample.int(num.obs, replace = TRUE)
    else
      stats::runif(num.obs)
  }
  invisible(NULL)
}

.np_npsig_statistic <- function(fit, index, pivot, structural = NULL,
                                 context = "observed statistic") {
  gradient <- fit$grad[, index, drop = FALSE]
  if (is.null(structural))
    structural <- matrix(FALSE, nrow(gradient), ncol(gradient))
  if (!is.logical(structural) || anyNA(structural) ||
      !identical(dim(structural), dim(gradient)))
    stop("invalid npsigtest structural-zero mask", call. = FALSE)
  if (pivot)
    structural <- .np_npsig_merge_structure(fit, index, structural)
  required <- !structural
  if (any(!is.finite(if (pivot) gradient[required] else gradient)))
    stop("npsigtest cannot construct a statistic from non-finite gradient estimates", call. = FALSE)

  if (!pivot)
    return(mean(gradient^2))

  # A whole finite zero contrast contributes zero, including its share of
  # the joint n-by-p denominator. An isolated unexplained 0/0 does not.
  zero.effects <- .np_npsig_zero_effects(fit, index, structural)
  required[, zero.effects] <- FALSE
  if (!any(required))
    return(0)

  if (is.null(fit$gerr))
    stop("npsigtest cannot construct a pivotal statistic because gradient standard errors are unavailable", call. = FALSE)

  gradient.stderr <- matrix(NA_real_, nrow(gradient), ncol(gradient))
  needed <- which(colSums(required) > 0L)
  gradient.stderr[, needed] <- fit$gerr[, index[needed], drop = FALSE]
  invalid <- required & (!is.finite(gradient.stderr) | gradient.stderr <= 0)
  if (any(invalid)) {
    first <- which(invalid, arr.ind = TRUE)[1L, ]
    bad <- gradient.stderr[first[[1L]], first[[2L]]]
    kind <- if (!is.finite(bad)) "non-finite" else if (bad < 0) "negative" else "zero"
    predictor <- colnames(gradient)[first[[2L]]]
    if (is.null(predictor)) predictor <- as.character(index[[first[[2L]]]])
    stop(sprintf(paste0("npsigtest %s: %s standard error for predictor '%s' ",
      "at row %d (%d undefined row/component%s). No structural-zero ",
      "certificate applies; a studentized P-value cannot be computed."),
      context, kind, predictor, first[[1L]], sum(invalid),
      if (sum(invalid) == 1L) "" else "s"), call. = FALSE)
  }

  ratio <- matrix(0, nrow(gradient), ncol(gradient))
  ratio[required] <- gradient[required] / gradient.stderr[required]
  statistic <- mean(ratio^2)
  if (!is.finite(statistic))
    stop("npsigtest pivotal statistic is non-finite", call. = FALSE)
  statistic
}

.np_npsig_progress_fields <- function(state, done, detail, now) {
  reps <- if (is.null(done)) 0 else done
  elapsed <- max(0, now - state$started)
  work <- state$npsig.completed + if (state$npsig.completed < state$npsig.target)
    min(1, reps / state$npsig.B) else 0
  eta <- if (work <= 0) "estimating" else if (work >= state$npsig.total)
    "0s" else paste0(.np_progress_fmt_num(elapsed *
      (state$npsig.total - work) / work), "s")
  c(if (!state$npsig.joint)
      sprintf("target %d/%d", state$npsig.target, state$npsig.total),
    if (state$npsig.skipped) "rep skipped" else
      sprintf("rep %d/%d", reps, state$npsig.B),
    paste0("elapsed ", .np_progress_fmt_num(elapsed), "s"), paste("eta", eta))
}

.np_npsig_progress_begin <- function(tested.names, B, joint) {
  state <- .np_progress_begin(if (joint) "Testing joint significance" else
    paste("Testing", tested.names[[1L]]), surface = "bootstrap")
  state$npsig.target <- 1L
  state$npsig.total <- if (joint) 1L else length(tested.names)
  state$npsig.completed <- 0L
  state$npsig.B <- B
  state$npsig.joint <- joint
  state$npsig.skipped <- FALSE
  state$last_done <- 0L
  state$unknown_total_fields <- .np_npsig_progress_fields
  state
}

.np_npsig_progress_target <- function(state, name, target) {
  state$label <- paste("Testing", name)
  state$npsig.target <- target
  state$npsig.completed <- target - 1L
  state$npsig.skipped <- FALSE
  .np_progress_step_at(state, .np_progress_now(), done = 0L, force = TRUE)
}

.np_npsig_progress_complete <- function(state, skipped = state$npsig.skipped) {
  state$npsig.completed <- state$npsig.target
  state$npsig.skipped <- skipped
  .np_progress_step_at(state, .np_progress_now(),
                       done = if (skipped) 0L else state$last_done, force = TRUE)
}

.np_npsig_upper_tail_p <- function(bootstrap, observed) {
  .np_bootstrap_upper_tail_pvalue(bootstrap, observed)
}

.np_npsig_streamed_iid_eligible <- function(bws,
                                             xdat,
                                             index,
                                             joint,
                                             boot.type,
                                             boot.method,
                                             pivot,
                                             extra.args) {
  tested <- xdat[index]
  categorical <- vapply(
    tested,
    function(variable) is.factor(variable) || is.ordered(variable),
    logical(1L)
  )
  equivalent.pivot <- identical(pivot, TRUE) ||
    (identical(pivot, FALSE) && (joint || all(categorical)))

  regression.engine <- bws[["regtype.engine", exact = TRUE]]
  engine.supported <- regression.engine %in% c("lc", "lp")

  if (!identical(boot.type, "I") ||
      !boot.method %in% c("iid", "wild", "wild-rademacher") ||
      !equivalent.pivot ||
      length(extra.args) ||
      !bws[["type", exact = TRUE]] %in%
        c("fixed", "generalized_nn", "adaptive_nn") ||
      !engine.supported ||
      identical(bws[["ckertype", exact = TRUE]], "beta"))
    return(FALSE)

  degree <- bws[["degree.engine", exact = TRUE]]
  if (bws[["ncon", exact = TRUE]] > 0L) {
    if (!is.numeric(degree) ||
        length(degree) != bws[["ncon", exact = TRUE]] ||
        anyNA(degree) || any(!is.finite(degree)) ||
        any(degree < 0) || any(degree != floor(degree)) ||
        (identical(regression.engine, "lc") && any(degree != 0L)))
      return(FALSE)
  }

  all(vapply(
    tested,
    function(variable)
      is.factor(variable) || is.ordered(variable) ||
        inherits(variable, c("integer", "numeric")),
    logical(1L)
  ))
}

.np_npsig_categorical_batch_eligible <- function(bws, n) {
  n >= 96L &&
    identical(bws$type, "fixed") && identical(bws$ckertype, "gaussian") &&
    isTRUE(bws$ckerorder == 2L) && identical(bws$ckerbound, "none") &&
    bws$ncon > 0L && !npUseContinuousTree(bws$ncon, bws)
}

.np_npsig_scalar_batch_eligible <- function(bws, n) {
  .np_npsig_categorical_batch_eligible(bws, n) && npIsCanonicalLp0Spec(bws, ncon = bws$ncon)
}

.np_npsig_categorical_batch_width <- function(n) {
  as.integer(max(1, min(64, floor(16 * 1024^2 / (8 * 8 * as.double(n))))))
}

# Replay one geometry per factor over the same joint-null responses. With
# more targets than responses per tile, retain the shared full-gradient fit.
.np_npsig_joint_factor_batch <- function(bws, index, n) {
  length(index) > 1L && all((bws$iuno | bws$iord)[index]) &&
    .np_npsig_categorical_batch_eligible(bws, n) &&
    length(index) < .np_npsig_categorical_batch_width(n)
}

.np_npsig_scalar_batch <- function(bws, xdat, index, response, structural, context) {
  n <- nrow(xdat)
  if (is.integer(response)) storage.mode(response) <- "double"
  bw <- kbandwidth(bws)
  categories <- which(bws$iuno | bws$iord)
  coordinate <- match(index, categories)
  width <- max(1L, min(96L, floor(16 * 1024^2 /
    (8 * as.double(n) * (4 + 2 * length(categories))))))
  starts <- seq.int(1L, n, by = width)
  residual <- matrix(0, n, ncol(response))
  for (start in starts) {
    rows <- seq.int(start, min(n, start + width - 1L))
    level <- npksum(txdat = xdat, exdat = xdat[rows, , drop = FALSE],
      bws = bw, return.kernel.weights = TRUE)
    z <- .Call("C_np_sigtest_residual_block", level$kw, response, rows, PACKAGE = "np")
    # Unidentified residuals need the ordinary owner's dependency certificates.
    if (is.null(z)) return(NULL)
    residual[rows, ] <- z
  }
  scale <- apply(abs(residual), 2L, max)
  residual <- sweep(residual, 2L, ifelse(scale == 0, 1, scale), "/")
  gradient <- stderr <- matrix(0, n, ncol(response))
  for (start in starts) {
    rows <- seq.int(start, min(n, start + width - 1L))
    rows <- rows[!structural[rows, 1L]]
    if (!length(rows)) next
    # The permutation payload is the paired endpoint from the same kernel
    # traversal as the level row. Two separately normalized hats lose digits.
    level <- npksum(txdat = xdat, exdat = xdat[rows, , drop = FALSE],
      bws = bw, compute.ocg = TRUE, return.kernel.weights = TRUE,
      return.derivative.kernel.weights = TRUE)
    alternate <- level$p.kw
    if (length(categories) > 1L) {
      alternate <- alternate[, , coordinate, drop = FALSE]
      dim(alternate) <- c(n, length(rows))
    }
    pair <- .Call("C_np_sigtest_contrast_block", level$kw, alternate, response,
                  residual, scale, PACKAGE = "np")
    if (is.null(pair)) return(NULL)
    gradient[rows, ] <- pair[[1L]]
    stderr[rows, ] <- pair[[2L]]
    structural[rows, 1L] <- pair[[3L]]
  }
  vapply(seq_len(ncol(response)), function(j) {
    fit <- list(grad = gradient[, j, drop = FALSE], gerr = stderr[, j, drop = FALSE])
    colnames(fit$grad) <- names(xdat)[index]
    .np_npsig_statistic(fit, 1L, TRUE, structural = structural,
      context = sprintf("%s (tile column %d)", context, j))
  }, numeric(1L))
}

.np_npsig_streamed_iid_tile <- function(bws,
                                         xdat,
                                         tested.index,
                                         donor.index = NULL,
                                         response.matrix = NULL,
                                         null.mean,
                                         residual.pool,
                                         pivotal = NULL,
                                         structural = NULL,
                                         context = "bootstrap statistic",
                                         .fit.cache = NULL) {
  continuous <- which(bws[["icon", exact = TRUE]])
  unordered <- which(bws[["iuno", exact = TRUE]])
  ordered <- which(bws[["iord", exact = TRUE]])
  gradient.order <- integer(bws[["ncon", exact = TRUE]])

  if (tested.index %in% continuous) {
    mode <- 1L
    coordinate <- match(tested.index, continuous) - 1L
    gradient.order[coordinate + 1L] <- 1L
  } else if (tested.index %in% unordered) {
    mode <- 2L
    coordinate <- match(tested.index, unordered) - 1L
  } else if (tested.index %in% ordered) {
    mode <- 3L
    coordinate <- match(tested.index, ordered) - 1L
  } else {
    stop("private npsigtest tile received an unsupported predictor", call. = FALSE)
  }

  if (is.null(pivotal))
    pivotal <- identical(mode, 1L)
  pivotal <- npValidateScalarLogical(pivotal, "pivotal")
  response.ready <- !is.null(response.matrix)
  if (response.ready == !is.null(donor.index))
    stop("private npsigtest tile requires exactly one response payload", call. = FALSE)

  if (pivotal && !identical(mode, 1L)) {
    payload <- if (response.ready) response.matrix else donor.index
    n <- nrow(xdat)
    use.batch <- is.null(.fit.cache) && .np_npsig_categorical_batch_eligible(bws, n)
    if (!is.matrix(payload) || !is.numeric(payload) || nrow(payload) != n ||
        ncol(payload) < 1L || ncol(payload) > (if (use.batch) 64L else 8L) || any(!is.finite(payload)))
      stop(if (use.batch) "npsigtest response tile requires a finite n-by-at-most-64 payload"
           else "npsigtest response tile requires a finite n-by-at-most-8 payload", call. = FALSE)
    if (!response.ready) {
      if (any(payload != floor(payload)) || any(payload < 1) || any(payload > n) ||
          length(null.mean) != n || length(residual.pool) != n ||
          any(!is.finite(null.mean)) || any(!is.finite(residual.pool)))
        stop("npsigtest donor tile has invalid indices or null responses", call. = FALSE)
      payload <- null.mean + matrix(residual.pool[payload], nrow = n)
    }
    if (is.null(structural))
      structural <- .np_npsig_structure(bws, xdat, tested.index)
    if (all(structural))
      return(numeric(ncol(payload)))
    if (use.batch && is.integer(payload)) storage.mode(payload) <- "double"
    scalar <- use.batch && .np_npsig_scalar_batch_eligible(bws, n)
    if (scalar) {
      statistic <- .np_with_compiled_fit_progress("Computing bootstrap statistic", n,
        expr = .np_npsig_scalar_batch(bws, xdat, tested.index, payload, structural, context))
      if (!is.null(statistic)) return(statistic)
    }
    replay <- use.batch && !scalar && ncol(payload) > 1L &&
      max(abs(payload)) <= sqrt(.Machine$double.xmax / n)
    fit.total <- if (is.null(.fit.cache)) {
      reg.spec <- npValidatedConditionalRegSpec(bws,
        where = ".np_regression_direct", ncon.field = "ncon")
      reg.c <- npRegtypeToC(regtype = reg.spec[["regtype.engine"]],
        degree = reg.spec[["degree.engine"]], ncon = bws[["ncon", exact = TRUE]],
        context = ".np_regression_direct")
      .np_reg_fit_total(bws, tnrow = n, enrow = n, se = TRUE,
        reg.code = reg.c[["code"]])
    } else NULL
    result <- numeric(ncol(payload))
    for (column in seq_len(ncol(payload))) {
      fit <- if (is.null(.fit.cache)) NULL else .fit.cache[["fits"]][[column]]
      if (is.null(fit)) {
        fit <- if (is.null(.fit.cache)) {
          # Retain the canonical training/residual fit progress owner.
          .np_with_compiled_fit_progress(
            label = "Fitting regression", total = fit.total,
            expr = .np_regression_direct(bws = bws, txdat = xdat,
              tydat = payload[, column], gradients = TRUE, se = TRUE,
              gradient.coordinate = tested.index,
              bootstrap.responses = if (replay && column == 1L)
                payload else NULL))
        } else {
          .npreg_complete(bws = bws, txdat = xdat,
            tydat = payload[, column], gradients = TRUE, se = TRUE)
        }
        if (!is.null(.fit.cache))
          .fit.cache[["fits"]][[column]] <- fit
      }
      tile <- if (replay && column == 1L) fit[["bootstrap", exact = TRUE]]
      if (!is.null(tile)) {
        return(vapply(seq_len(ncol(payload)), function(j) {
          component <- list(grad = tile[[1L]][, j, drop = FALSE],
                            gerr = tile[[2L]][, j, drop = FALSE])
          colnames(component$grad) <- names(xdat)[tested.index]
          .np_npsig_statistic(component, 1L, TRUE, structural = structural,
            context = sprintf("%s (tile column %d)", context, j))
        }, numeric(1L)))
      }
      result[[column]] <- .np_npsig_statistic(fit, tested.index, TRUE,
        structural = structural,
        context = sprintf("%s (tile column %d)", context, column))
    }
    return(result)
  }

  # Tiles can run much longer than the console heartbeat interval. Forward
  # native activity to the existing test owner, without advancing rep counts.
  .np_with_compiled_fit_progress("Computing bootstrap statistic", nrow(xdat),
    expr = as.numeric(.npreghat_exact_lp_apply_from_regression_core(
    bws = bws,
    txdat = xdat,
    y = if (response.ready) response.matrix else donor.index,
    basis = bws[["basis.engine", exact = TRUE]],
    degree = as.integer(bws[["degree.engine", exact = TRUE]]),
    bernstein.basis = bws[["bernstein.basis.engine", exact = TRUE]],
    s = gradient.order,
    sigtest = list(
      mode = mode,
      coordinate = coordinate,
      response.ready = response.ready,
      pivotal = pivotal,
      null.mean = null.mean,
      residual.pool = residual.pool
    )
  )))
}

.np_npsig_streamed_response_statistic <- function(bws,
                                                    xdat,
                                                    index,
                                                    response.matrix,
                                                    pivotal,
                                                    structural = NULL,
                                                    context = "bootstrap statistic") {
  statistic <- numeric(ncol(response.matrix))
  placeholder <- response.matrix[, 1L]
  fit.cache <- NULL
  categorical <- which(bws[["iuno", exact = TRUE]] | bws[["iord", exact = TRUE]])
  if (isTRUE(pivotal) && sum(index %in% categorical) > 1L &&
      !.np_npsig_joint_factor_batch(bws, index, nrow(xdat))) {
    # Cache only within this identical-input tile. Fill lazily so component
    # order, response order and the first diagnostic remain unchanged.
    fit.cache <- new.env(parent = emptyenv())
    fit.cache[["fits"]] <- vector("list", 8L)
  }
  for (column in seq_along(index)) {
    tested.index <- index[[column]]
    statistic <- statistic + .np_npsig_streamed_iid_tile(
      bws = bws,
      xdat = xdat,
      tested.index = tested.index,
      response.matrix = response.matrix,
      null.mean = placeholder,
      residual.pool = placeholder,
      pivotal = pivotal,
      structural = if (is.null(structural)) NULL else structural[, column, drop = FALSE],
      context = context,
      .fit.cache = fit.cache
    ) / length(index)
  }
  statistic
}

.np_npsig_validate_lp_degree <- function(bws, xdat, index) {
  if (!identical(bws[["regtype", exact = TRUE]], "lp"))
    return(invisible(TRUE))

  icon <- bws[["icon", exact = TRUE]]
  degree <- bws[["degree.engine", exact = TRUE]]
  valid.degree <- is.numeric(degree) &&
    all(is.finite(degree)) &&
    all(degree >= 0) &&
    all(degree == floor(degree))
  if (!is.logical(icon) || length(icon) != ncol(xdat) || anyNA(icon) ||
      length(degree) != sum(icon) || !valid.degree) {
    stop("npsigtest() encountered inconsistent local-polynomial degree metadata", call. = FALSE)
  }

  continuous <- which(icon)
  tested.continuous <- index[index %in% continuous]
  position <- match(tested.continuous, continuous)
  zero.degree <- tested.continuous[degree[position] == 0]
  if (length(zero.degree)) {
    stop(sprintf(
      paste0(
        "npsigtest() requires polynomial degree at least 1 for every tested ",
        "continuous coordinate when regtype = 'lp'; degree 0 was selected ",
        "for: %s. If this model was selected via NOMAD, refit with ",
        "degree.min = 1."
      ),
      paste(names(xdat)[zero.degree], collapse = ", ")
    ), call. = FALSE)
  }

  invisible(TRUE)
}

# Bootstrap II changes only the tested smoothing coordinates. Keep every
# representation together: pairwise reselection can also change the scale
# of a continuous predictor. The full selected object remains the hot start.
.np_npsig_replace_bandwidth <- function(original, selected, index) {
  out <- original
  for (field in c("bandwidth", "sfactor", "sumNum"))
    out[[field]][["x"]][index] <- selected[[field]][["x"]][index]
  out[["bw"]][index] <- if (isTRUE(out[["scaling"]]))
    selected[["sfactor"]][["x"]][index] else
    selected[["bandwidth"]][["x"]][index]
  continuous <- which(out[["icon"]])
  replaced <- which(continuous %in% index)
  out[["sdev"]][replaced] <- selected[["sdev"]][replaced]
  out
}

.np_npsig_bootstrap_bw_reselect <- function(xdat,
                                            ydat,
                                            bws.seed,
                                            extra.args = list(),
                                            bootstrap.iter,
                                            bw.fun = npregbw) {
  bw.args <- if (length(extra.args)) extra.args else list()
  bw.args[c("xdat", "ydat", "bws")] <- NULL

  user.nmulti <- !is.null(names(bw.args)) &&
    "nmulti" %in% names(bw.args) &&
    !is.null(bw.args$nmulti)

  if (!user.nmulti && bootstrap.iter > 1L)
    bw.args$nmulti <- 1L

  .np_progress_with_legacy_suppressed(
    do.call(bw.fun, c(list(xdat = xdat, ydat = ydat, bws = bws.seed), bw.args))
  )
}

npsigtest.rbandwidth <- function(bws,
                                 xdat = stop("data xdat missing"),
                                 ydat = stop("data ydat missing"),
                                 B = 399,
                                 boot.method = c("iid","wild","wild-rademacher","pairwise"),
                                 boot.type = c("I","II"),
                                 pivot = TRUE,
                                 joint = FALSE,
                                 index = seq_len(ncol(xdat)),
                                 random.seed = 42,
                                 ..., formula = NULL) {
  started <- proc.time()[["elapsed"]]
  if (!missing(formula))
    .np_check_saved_bandwidth_formula(bws, list(formula = formula), "npsigtest")
  .np_reject_fit_subset(substitute(list(...))[-1L])

  .np_reject_native_data(substitute(list(...))[-1L])


  xdat <- toFrame(xdat)

  if(B < 9) stop("number of bootstrap replications must be >= 9")
  .np_require_paired_rows(xdat, ydat, "xdat", "ydat")

  ## catch and destroy NA's
  goodrows <- seq_len(nrow(xdat))
  rows.omit <- attr(na.omit(data.frame(xdat,ydat)), "na.action")
  goodrows[rows.omit] <- 0

  if (all(goodrows==0))
    stop("Data has no rows without NAs")

  xdat <- xdat[goodrows,,drop = FALSE]
  ydat <- ydat[goodrows]

  if (is.factor(ydat))
    stop("dependent variable must be continuous.")

  ## Test for valid entries in index before RNG or estimator work.

  if(anyNA(index)) stop("index must not contain missing values")
  if(any(index < 1 | index > NCOL(xdat), na.rm = TRUE)) stop(paste("invalid index provided: index entries must lie between 1 and ",NCOL(xdat),sep=""))
  if(length(unique(index)) < length(index)) stop("index contains repeated values (must be unique)")

  pivot.plan <- .np_npsig_pivot_plan(
    pivot = pivot,
    xdat = xdat,
    index = index,
    joint = joint
  )
  pivot <- pivot.plan$requested
  .np_npsig_validate_lp_degree(bws = bws, xdat = xdat, index = index)

  extra.args <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
  npRejectLegacyBootstrapCount(names(extra.args), "npsigtest")


  boot.type <- match.arg(boot.type)
  boot.method <- match.arg(boot.method)
  # A validated model assertion has no role in resampling. Preserve the
  # historical Bootstrap I behavior for an explicitly supplied NULL.
  if (boot.type == "I" && !missing(formula) && is.null(formula))
    extra.args["formula"] <- list(NULL)

  structural <- .np_npsig_structure(bws, xdat, index)
  bootstrap.executed <- rep.int(as.integer(B), if (joint) 1L else length(index))
  bootstrap.reason <- rep.int(NA_character_, length(bootstrap.executed))

  direct.statistic <- .np_npsig_streamed_iid_eligible(
    bws = bws,
    xdat = xdat,
    index = index,
    joint = joint,
    boot.type = "I",
    boot.method = "iid",
    pivot = pivot,
    extra.args = extra.args
  )
  streamed.iid <- direct.statistic && identical(boot.type, "I") &&
    boot.method %in% c("iid", "wild", "wild-rademacher")
  direct.pairwise <- direct.statistic && !joint && identical(boot.type, "I") &&
    identical(boot.method, "pairwise")
  direct.type2 <- direct.statistic && !joint && identical(boot.type, "II")

  tested.names <- names(xdat)[index]
  missing.names <- is.na(tested.names) | !nzchar(tested.names)
  tested.names[missing.names] <- paste("variable", index[missing.names])
  progress <- .np_npsig_progress_begin(tested.names, B, joint)
  progress <- .np_progress_show_now(progress)
  previous.fit.forward <- .np_progress_runtime$fit_forward
  .np_progress_runtime$fit_forward <- function() {
    progress <<- .np_progress_step(progress, done = progress$last_done)
  }
  on.exit(.np_progress_runtime$fit_forward <- previous.fit.forward, add = TRUE)
  progress.active <- TRUE
  on.exit({
    if (isTRUE(progress.active))
      .np_progress_abort(progress)
  }, add = TRUE)

  ## Save seed prior to setting.  The computational owner is selected before
  ## this boundary so unsupported calls enter the incumbent without RNG work.

  seed.state <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)

  if(boot.type=="II") {
    ## Store a copy of the bandwidths passed in
    bws.original <- bws
  }

  num.obs <- nrow(xdat)

  nn.stage <- "unrestricted gradient evaluation"
  .np_with_nn_radius_context({

  if(!joint) {

    In <- numeric(length(index))
    P <- numeric(length(index))

  }

  ## Some constants for the wild bootstrap

  a <- -0.6180339887499  # (1-sqrt(5))/2
  b <- 1.6180339887499   # (1+sqrt(5))/2
  P.a <-0.72360679774998 # (1+sqrt(5))/(2*sqrt(5))
  P.rademacher <- 0.5

  draw.wild.mult <- function(n.obs, a, b, p.a) {
    u <- stats::runif(n.obs)
    mult <- rep.int(b, n.obs)
    mult[u <= p.a] <- a
    mult
  }

  ## A vector for storing the resampled statistics

  In.vec <- numeric(B)

  if(joint==TRUE) {

    pivot.use <- pivot.plan$effective[[1L]]

    ## Joint test

    In.mat = matrix(data = 0, ncol = 1, nrow = B)

    if(boot.type=="II") {

      ## Reset bw vals to original as the ith component of bws gets
      ## overwritten when index changes so needs to be set to its
      ## original value

      bws <- bws.original

    }

    ## Note - xdat must be a data frame

    ## Construct In, the average value of the squared derivatives of
    ## the jth element, discrete or continuous

    progress <- .np_progress_step(progress)
    nn.stage <- "unrestricted gradient evaluation"
    npreg.out <- .npreg_complete(txdat = xdat,
                       tydat = ydat,
                       bws = bws,
                       gradients = TRUE,
                       se = pivot.use,
                       ...)

    In <- .np_npsig_statistic(npreg.out, index = index, pivot = pivot.use,
                              structural = structural)
    progress <- .np_progress_step(progress)

    if (all(.np_npsig_zero_effects(npreg.out, index,
          if (pivot.use) structural else NULL))) {
      .np_npsig_advance_bootstrap_rng(num.obs, B, boot.method)
      progress <- .np_npsig_progress_complete(progress, skipped = TRUE)
      progress <- .np_progress_end(progress)
      progress.active <- FALSE
      result <- sigtest(In = In, In.bootstrap = matrix(NA_real_, B, 1L),
        P = 1, bws = bws, ixvar = index, boot.method = boot.method,
        pivot = pivot, pivot.effective = pivot.plan$effective,
        joint = joint, boot.type = boot.type, boot.num = B,
        bootstrap.executed = 0L,
        bootstrap.reason = "all observed contrasts identically zero")
      result <- .np_profile_describe(result, "Test predictor", xdat)
      return(.np_test_timed_result(result, started))
    }

    if(boot.method != "pairwise") {

      ## Compute scale and mean of unrestricted residuals

      progress <- .np_progress_step(progress)
      nn.stage <- "unrestricted residual fit"
      ei.unres <- if (streamed.iid) {
        scale(as.double(ydat) - npreg.out$mean)
      } else {
        scale(.npreg_complete(bws = bws, txdat = xdat,
                             tydat = ydat, residuals = TRUE)$resid)
      }
      ei.unres.scale <- attr(ei.unres,"scaled:scale")
      ei.unres.center <- attr(ei.unres,"scaled:center")      
      progress <- .np_progress_step(progress)

      ## We now construct mhat.xi holding constant the variable whose
      ## significance is being tested at its median. First, make a copy
      ## of the data frame xdat
      
      xdat.eval <- xdat
      
      ## Impose the null by evaluating the conditional mean holding
      ## xdat[,i] constant at its median (numeric) or mode
      ## (factor/ordered) using uocquantile()

      for(i in index) {
        xq <- uocquantile(xdat[,i], 0.5)
        if (is.factor(xdat[,i]) || is.ordered(xdat[,i])) {
          xdat.eval[,i] <- cast(xq, xdat[,i], same.levels = TRUE)
        } else {
          xdat.eval[,i] <- xq
        }
      }
      
      progress <- .np_progress_step(progress)
      nn.stage <- "null-model evaluation"
      mhat.xi <-  .npreg_complete(txdat = xdat,
                        tydat = ydat,
                        exdat = xdat.eval,
                        bws = bws,
                        ...)$mean
      progress <- .np_progress_step(progress)

      ## Rescale and recenter the residuals under the null to those
      ## under the alternative
      
      ei <- as.numeric(scale(ydat-mhat.xi)*ei.unres.scale+ei.unres.center)
      
      ## Recenter the residuals to have mean zero

      ei <- ei - mean(ei)
      
    }
    
    if(boot.type=="II")
      bws.boot.prev <- bws.original

    nn.stage <- "bootstrap"
    if (streamed.iid) {
      tile.width <- if (pivot.use &&
        .np_npsig_joint_factor_batch(bws, index, num.obs)) {
        .np_npsig_categorical_batch_width(num.obs)
      } else 8L
      for (tile.start in seq.int(1L, B, by = tile.width)) {
        tile.count <- min(tile.width, B - tile.start + 1L)
        if (identical(boot.method, "iid")) {
          donor.index <- vapply(
            seq_len(tile.count),
            function(unused) sample.int(num.obs, replace = TRUE),
            integer(num.obs)
          )
          response.matrix <- matrix(
            mhat.xi + ei[donor.index],
            nrow = num.obs,
            ncol = tile.count
          )
        } else {
          wild.values <- if (identical(boot.method, "wild"))
            c(a, b, P.a) else c(-1, 1, P.rademacher)
          response.matrix <- vapply(
            seq_len(tile.count),
            function(unused)
              mhat.xi + ei * draw.wild.mult(
                num.obs, wild.values[[1L]], wild.values[[2L]],
                wild.values[[3L]]
              ),
            numeric(num.obs)
          )
        }
        tile.statistic <- .np_npsig_streamed_response_statistic(
          bws = bws,
          xdat = xdat,
          index = index,
          response.matrix = response.matrix,
          pivotal = pivot.use,
          structural = structural,
          context = sprintf("bootstrap replications %d-%d", tile.start,
                            tile.start + tile.count - 1L)
        )
        tile.rows <- tile.start:(tile.start + tile.count - 1L)
        In.vec[tile.rows] <- tile.statistic
        tile.done <- tile.rows[[length(tile.rows)]]
        progress <- .np_progress_step(progress, done = tile.done)
      }
    } else for (i.star in seq_len(B)) {
      if(boot.method == "iid") {

        ydat.star <- mhat.xi + ei[sample.int(num.obs, replace = TRUE)]

      } else if(boot.method == "wild") {

        ## Conduct a wild bootstrap. We generate a sample for ydat
        ## (ydat.star) drawn from the conditional mean evaluated
        ## holding the variable tested at its median, and add to that
        ## a wild bootstrap draw from the original disturbance vector

        ydat.star <- mhat.xi + ei * draw.wild.mult(num.obs, a, b, P.a)

      } else if(boot.method == "wild-rademacher") {

        ## Conduct a wild bootstrap. We generate a sample for ydat
        ## (ydat.star) drawn from the conditional mean evaluated
        ## holding the variable tested at its median, and add to that
        ## a wild bootstrap draw from the original disturbance vector

        ydat.star <- mhat.xi + ei * draw.wild.mult(
          num.obs, -1, 1, P.rademacher
        )

      } else if(boot.method =="pairwise") {

        ## Leave variable being tested untouched, resample remaining
        ## pairs of y,X thereby breaking any systematic relationship
        ## between variable being tested in y
        boot.index <- sample.int(num.obs, replace = TRUE)
        ydat.star <- ydat[boot.index]
        xdat.star <- xdat[boot.index,]
        for(i in index) xdat.star[,i] <- xdat[,i]

      }

      if(boot.type=="II") {

        ## Bootstrap II reuses the previous bootstrap optimum as a
        ## hot start and drops to nmulti=1 after the first
        ## re-selection unless the user explicitly supplied nmulti.

        if(boot.method == "pairwise") {

          bws.boot <- .np_npsig_bootstrap_bw_reselect(
            xdat = xdat.star,
            ydat = ydat.star,
            bws.seed = bws.boot.prev,
            extra.args = extra.args,
            bootstrap.iter = i.star
          )

        } else {

          bws.boot <- .np_npsig_bootstrap_bw_reselect(
            xdat = xdat,
            ydat = ydat.star,
            bws.seed = bws.boot.prev,
            extra.args = extra.args,
            bootstrap.iter = i.star
          )

        }

        bws.boot.prev <- bws.boot

        bws <- .np_npsig_replace_bandwidth(bws.original, bws.boot, index)

      }

      if (direct.pairwise || direct.type2) {

        In.vec[i.star] <- .np_npsig_streamed_response_statistic(
          bws = bws,
          xdat = if (identical(boot.method, "pairwise")) xdat.star else xdat,
          index = index,
          response.matrix = matrix(ydat.star, ncol = 1L),
          pivotal = pivot.use,
          context = sprintf("bootstrap replication %d", i.star)
        )

      } else if(boot.method == "pairwise") {

        npreg.boot <- .npreg_complete(txdat = xdat.star,
                            tydat = ydat.star,
                            bws = bws,
                            gradients = TRUE,
                            se = pivot.use,
                            ...)

      } else {

        npreg.boot <- .npreg_complete(txdat = xdat,
                            tydat = ydat.star,
                            bws = bws,
                            gradients = TRUE,
                            se = pivot.use,
                            ...)

      }

      if (!direct.pairwise && !direct.type2)
        In.vec[i.star] <- .np_npsig_statistic(
          npreg.boot,
          index = index,
          pivot = pivot.use,
          structural = if (pivot.use) .np_npsig_structure(bws,
            if (identical(boot.method, "pairwise")) xdat.star else xdat, index) else NULL,
          context = sprintf("bootstrap replication %d", i.star)
        )
      progress <- .np_progress_step(progress, done = i.star)
    }

    ## Compute the P-value

    P <- .np_npsig_upper_tail_p(In.vec, In)

    In.mat[,1] = In.vec

  } else {

    ## Individual test

    ## ii is the counter for successive elements of In and P...

    In.mat = matrix(data = 0, ncol = length(index), nrow = B)

    ii <- 0

    streamed.residual.ready <- FALSE
    if (streamed.iid) {
      progress <- .np_progress_step(progress)
      nn.stage <- "unrestricted gradient evaluation"
      streamed.unrestricted <- .npreg_complete(
        txdat = xdat,
        tydat = ydat,
        bws = bws,
        gradients = TRUE,
        se = any(pivot.plan$effective),
        ...
      )
      progress <- .np_progress_step(progress)
    }

    for(i in index) {
      
      ## Increment counter...
      
      ii <- ii + 1
      progress <- .np_npsig_progress_target(progress, tested.names[[ii]], ii)
      pivot.use <- pivot.plan$effective[[ii]]
      
      if(boot.type=="II") {
        
        ## Reset bw vals to original as the ith component of bws gets
        ## overwritten when index changes so needs to be set to its
        ## original value
        
        bws <- bws.original
        
      }

      ## Note - xdat must be a data frame
      
      ## Construct In, the average value of the squared derivatives of
      ## the jth element, discrete or continuous
      
      if (streamed.iid) {
        npreg.out <- streamed.unrestricted
      } else {
        progress <- .np_progress_step(progress)
        nn.stage <- "unrestricted gradient evaluation"
        npreg.out <- .npreg_complete(txdat = xdat,
                           tydat = ydat,
                           bws = bws,
                           gradients = TRUE,
                           se = pivot.use,
                           ...)
      }

      In[ii] <- .np_npsig_statistic(npreg.out, index = i, pivot = pivot.use,
                                    structural = structural[, ii, drop = FALSE])
      progress <- .np_progress_step(progress)

      if (.np_npsig_zero_effects(npreg.out, i,
            if (pivot.use) structural[, ii, drop = FALSE] else NULL)) {
        .np_npsig_advance_bootstrap_rng(num.obs, B, boot.method)
        P[[ii]] <- 1
        In.mat[, ii] <- NA_real_
        bootstrap.executed[[ii]] <- 0L
        bootstrap.reason[[ii]] <- "observed contrast identically zero"
        progress <- .np_npsig_progress_complete(progress, skipped = TRUE)
        next
      }
      
      if(boot.method != "pairwise") {

        ## Compute scale and mean of unrestricted residuals

        if (streamed.iid) {
          if (!streamed.residual.ready) {
            progress <- .np_progress_step(progress)
            nn.stage <- "unrestricted residual fit"
            # Same training response and smoother as the observed statistic.
            # Match npreg's residual arithmetic without repeating its fit.
            streamed.ei.unres <- scale(as.double(ydat) - streamed.unrestricted$mean)
            streamed.ei.unres.scale <- attr(streamed.ei.unres, "scaled:scale")
            streamed.ei.unres.center <- attr(streamed.ei.unres, "scaled:center")
            streamed.ei.unres <- NULL
            streamed.residual.ready <- TRUE
            progress <- .np_progress_step(progress)
          }
          ei.unres.scale <- streamed.ei.unres.scale
          ei.unres.center <- streamed.ei.unres.center
        } else {
          progress <- .np_progress_step(progress)
          nn.stage <- "unrestricted residual fit"
          ei.unres <- scale(.npreg_complete(bws = bws, txdat = xdat,
                                            tydat = ydat, residuals = TRUE)$resid)
          ei.unres.scale <- attr(ei.unres,"scaled:scale")
          ei.unres.center <- attr(ei.unres,"scaled:center")
          progress <- .np_progress_step(progress)
        }

        ## We now construct mhat.xi holding constant the variable whose
        ## significance is being tested at its median. First, make a copy
        ## of the data frame xdat
        
        xdat.eval <- xdat
        
        ## Impose the null by evaluating the conditional mean holding
        ## xdat[,i] constant at its median (numeric) or mode
        ## (factor/ordered) using uocquantile()
        
        xq <- uocquantile(xdat[,i], 0.5)
        if (is.factor(xdat[,i]) || is.ordered(xdat[,i])) {
          xdat.eval[,i] <- cast(xq, xdat[,i], same.levels = TRUE)
        } else {
          xdat.eval[,i] <- xq
        }
        
        progress <- .np_progress_step(progress)
        nn.stage <- "null-model evaluation"
        mhat.xi <-  .npreg_complete(txdat = xdat,
                          tydat = ydat,
                          exdat = xdat.eval,
                          bws = bws,
                          ...)$mean
        progress <- .np_progress_step(progress)
        
        ## Rescale and recenter the residuals under the null to those
        ## under the alternative
        
        ei <- as.numeric(scale(ydat-mhat.xi)*ei.unres.scale+ei.unres.center)
        
        ## Recenter the residuals to have mean zero
        
        ei <- ei - mean(ei)
        
      }
      
      if(boot.type=="II")
        bws.boot.prev <- bws.original

      nn.stage <- "bootstrap"
      if (streamed.iid) {
        tile.width <- if (pivot.use && is.factor(xdat[[i]]) &&
              .np_npsig_categorical_batch_eligible(bws, num.obs)) .np_npsig_categorical_batch_width(num.obs) else 8L
        for (tile.start in seq.int(1L, B, by = tile.width)) {
          tile.count <- min(tile.width, B - tile.start + 1L)
          donor.index <- NULL
          response.matrix <- NULL
          if (identical(boot.method, "iid")) {
            donor.index <- vapply(
              seq_len(tile.count),
              function(unused) sample.int(num.obs, replace = TRUE),
              integer(num.obs)
            )
          } else {
            wild.values <- if (identical(boot.method, "wild"))
              c(a, b, P.a) else c(-1, 1, P.rademacher)
            response.matrix <- vapply(
              seq_len(tile.count),
              function(unused)
                mhat.xi + ei * draw.wild.mult(
                  num.obs, wild.values[[1L]], wild.values[[2L]],
                  wild.values[[3L]]
                ),
              numeric(num.obs)
            )
          }
          tile.statistic <- .np_npsig_streamed_iid_tile(
            bws = bws,
            xdat = xdat,
            tested.index = i,
            donor.index = donor.index,
            response.matrix = response.matrix,
            null.mean = mhat.xi,
            residual.pool = ei,
            pivotal = pivot.use,
            structural = structural[, ii, drop = FALSE],
            context = sprintf("bootstrap replications %d-%d", tile.start,
                              tile.start + tile.count - 1L)
          )
          tile.rows <- tile.start:(tile.start + tile.count - 1L)
          In.vec[tile.rows] <- tile.statistic
          tile.done <- tile.rows[[length(tile.rows)]]
          progress <- .np_progress_step(progress, done = tile.done)
        }
      } else for (i.star in seq_len(B)) {
        if(boot.method == "iid") {
          
          ydat.star <- mhat.xi + ei[sample.int(num.obs, replace = TRUE)]
          
        } else if(boot.method == "wild") {
          
          ## Conduct a wild bootstrap. We generate a sample for ydat
          ## (ydat.star) drawn from the conditional mean evaluated
          ## holding the variable tested at its median, and add to that
          ## a wild bootstrap draw from the original disturbance vector
          
          ydat.star <- mhat.xi + ei * draw.wild.mult(num.obs, a, b, P.a)
          
        } else if(boot.method == "wild-rademacher") {
          
          ## Conduct a wild bootstrap. We generate a sample for ydat
          ## (ydat.star) drawn from the conditional mean evaluated
          ## holding the variable tested at its median, and add to that
          ## a wild bootstrap draw from the original disturbance vector
          
          ydat.star <- mhat.xi + ei * draw.wild.mult(
            num.obs, -1, 1, P.rademacher
          )
          
        } else if(boot.method =="pairwise") {
          
          ## Leave variable being tested untouched, resample remaining
          ## pairs of y,X thereby breaking any systematic relationship
          ## between variable being tested in y
          boot.index <- sample.int(num.obs, replace = TRUE)
          ydat.star <- ydat[boot.index]
          xdat.star <- xdat
          xdat.star[,-i] <- xdat[boot.index,-i]
          
        }
        
        if(boot.type=="II") {
          
          ## Bootstrap II reuses the previous bootstrap optimum as a
          ## hot start and drops to nmulti=1 after the first
          ## re-selection unless the user explicitly supplied nmulti.
          
          if(boot.method == "pairwise") {
            
            bws.boot <- .np_npsig_bootstrap_bw_reselect(
              xdat = xdat.star,
              ydat = ydat.star,
              bws.seed = bws.boot.prev,
              extra.args = extra.args,
              bootstrap.iter = i.star
            )
            
          } else {
            
            bws.boot <- .np_npsig_bootstrap_bw_reselect(
              xdat = xdat,
              ydat = ydat.star,
              bws.seed = bws.boot.prev,
              extra.args = extra.args,
              bootstrap.iter = i.star
            )
            
          }

          bws.boot.prev <- bws.boot
          
          bws <- .np_npsig_replace_bandwidth(bws.original, bws.boot, i)
          
        }
        
        if (direct.pairwise || direct.type2) {

          In.vec[i.star] <- .np_npsig_streamed_response_statistic(
            bws = bws,
            xdat = if (identical(boot.method, "pairwise")) xdat.star else xdat,
            index = i,
            response.matrix = matrix(ydat.star, ncol = 1L),
            pivotal = pivot.use,
            context = sprintf("bootstrap replication %d", i.star)
          )

        } else if(boot.method == "pairwise") {
          
          npreg.boot <- .npreg_complete(txdat = xdat.star,
                              tydat = ydat.star,
                              bws = bws,
                              gradients = TRUE,
                              se = pivot.use,
                              ...)
          
        } else {
          
          npreg.boot <- .npreg_complete(txdat = xdat,
                              tydat = ydat.star,
                              bws = bws,
                              gradients = TRUE,
                              se = pivot.use,
                              ...)
          
        }
        
        if (!direct.pairwise && !direct.type2)
          In.vec[i.star] <- .np_npsig_statistic(
            npreg.boot,
            index = i,
            pivot = pivot.use,
            structural = if (pivot.use) .np_npsig_structure(bws,
              if (identical(boot.method, "pairwise")) xdat.star else xdat, i) else NULL,
            context = sprintf("bootstrap replication %d", i.star)
          )
        progress <- .np_progress_step(progress, done = i.star)

      }

      ## Compute the P-value
      
      P[ii] <- .np_npsig_upper_tail_p(In.vec, In[ii])
      
      In.mat[,ii] = In.vec

      progress <- .np_npsig_progress_complete(progress)
      
    }
    
  } ## End invididual test

  progress <- .np_npsig_progress_complete(progress)
  progress <- .np_progress_end(progress)
  progress.active <- FALSE

  ## Return a list containing the statistic and its P-value
  ## bootstrapped In.vec for each variable...

  ## Restore seed

  .np_rng_scope_restore(seed.state)

  result <- sigtest(In = In,
          In.bootstrap = In.mat,
          P = P,
          bws = bws,
          ixvar = index,
          boot.method = boot.method,
          pivot = pivot,
          pivot.effective = pivot.plan$effective,
          joint = joint,
          boot.type = boot.type,
          boot.num = B,
          bootstrap.executed = bootstrap.executed,
          bootstrap.reason = bootstrap.reason)
  result <- .np_profile_describe(result, "Test predictor", xdat)
  .np_test_timed_result(result, started)
  }, continuous.names = names(xdat)[bws[["icon", exact = TRUE]]], context = {
    if (identical(nn.stage, "bootstrap")) {
      if (streamed.iid)
        sprintf("npsigtest during bootstrap replications %d-%d",
                tile.start, tile.start + tile.count - 1L)
      else
        sprintf("npsigtest during bootstrap replication %d", i.star)
    } else {
      paste("npsigtest during", nn.stage)
    }
  })
}

.np_npsig_default_test_args <- c(
  "B", "boot.method", "boot.type", "pivot", "joint", "index", "random.seed"
)

# Selector arguments must consume the same promises as the later test call.
# Keep data-mask arguments with their existing owners and never force a test
# control merely to construct the selector call.
.np_npsig_selector_promises <- function(call, frame, caller) {
  tagged <- call
  for (i in seq_along(tagged)[-1L]) tagged[[i]] <- i
  matched <- match.call(function(bws, xdat, ydat, ...) NULL,
                        tagged, expand.dots = FALSE)
  indices <- matched[["..."]]
  structural <- c("formula", "data", "subset", "na.action", "gdata",
                  ".np.formula.state")
  replacements <- list()
  for (i in seq_along(indices)) {
    index <- indices[[i]]
    name <- names(call)[index]
    if (length(name) && !is.na(name) &&
        name %in% c(structural, .np_npsig_default_test_args)) next
    expression <- call[[index]]
    reference <- .np_formula_promise_expression(
      substitute(...elt(I), list(I = i)), frame)
    call[[index]] <- reference
    replacements[[length(replacements) + 1L]] <-
      list(reference = reference, expression = expression)
  }
  list(call = call, replacements = replacements)
}

.np_npsig_restore_selector_call <- function(call, replacements) {
  if (!is.call(call) || !length(replacements)) return(call)
  restore <- function(arguments) {
    pairlist.input <- is.pairlist(arguments)
    for (i in seq_along(arguments)) for (replacement in replacements) {
      if (identical(arguments[[i]], replacement$reference)) {
        arguments[i] <- list(replacement$expression)
        break
      }
    }
    if (pairlist.input) arguments <- as.pairlist(arguments)
    arguments
  }
  call <- restore(call)
  if (!is.null(call[["..."]])) call[["..."]] <- restore(call[["..."]])
  call
}

npsigtest.default <- function(bws, xdat, ydat, ...){
  started <- proc.time()[["elapsed"]]
  sc <- .np_formula_expand_call(sys.call(), parent.frame())
  selector <- .np_npsig_selector_promises(sc, environment(), parent.frame())
  sc <- selector$call
  sc.names <- names(sc)

  ## here we check to see if the function was called with tdat = if it
  ## was, we need to catch that and map it to dat = otherwise the call
  ## is passed unadulterated to npudensbw

  bws.named <- any(sc.names == "bws")
  xdat.named <- any(sc.names == "xdat")
  ydat.named <- any(sc.names == "ydat")

  no.bws <- missing(bws)
  no.xdat <- missing(xdat)
  no.ydat <- missing(ydat)

  ## if bws was passed in explicitly, do not compute bandwidths

  if(xdat.named) {
    if ("data" %in% sc.names)
      .np_data_argument_preflight(substitute(xdat), "xdat", sys.call(), parent.frame(), value = xdat)
    xdat <- toFrame(xdat)
  }

  # A named formula is a selector input, not a fixed numeric bandwidth.
  # Match the established npRmpi handoff using the already-resolved value.
  sc.bw <- sc
  if (bws.named && no.xdat && no.ydat && inherits(bws, "formula")) {
    sc.bw$bws <- NULL
    sc.bw$formula <- bws
    bws.named <- FALSE
  }
  sc.bw[[1]] <- quote(npregbw)
  sc.bw[.np_npsig_default_test_args] <- NULL

  if(bws.named){
    sc.bw$bandwidth.compute <- FALSE
  }

  formula.index <- match("formula", names(substitute(list(...))[-1L]),
                         nomatch = 0L)
  formula.input <- if (formula.index > 0L) ...elt(formula.index) else NULL
  frame.state <- if (no.xdat && no.ydat &&
      (inherits(formula.input, "formula") ||
       (!no.bws && inherits(bws, "formula"))))
    new.env(parent = emptyenv()) else NULL
  if (!is.null(frame.state)) {
    sc.bw$.np.formula.state <- frame.state
    on.exit(rm(list = ls(frame.state, all.names = TRUE), envir = frame.state),
            add = TRUE)
  }

  tbw <- .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "xdat", ydat = "ydat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, xdat))
  
  if (is.call(tbw[["call", exact = TRUE]]))
    tbw[["call"]] <- .np_npsig_restore_selector_call(
      tbw[["call", exact = TRUE]], selector$replacements)

  call.args <- list(bws = tbw)
  if (!is.null(frame.state))
    call.args$.np.formula.state <- frame.state
  if(!no.xdat)
    call.args$xdat <- xdat
  if(!no.ydat)
    call.args$ydat <- ydat

  dots <- if (is.null(frame.state)) .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE) else
    .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment())
  dots[c("bws", "bandwidth.compute", "formula", "data", "xdat", "ydat")] <- NULL

  if (!is.null(frame.state))
    dots <- .np_formula_options(dots, "npsigtest.default")
  ev <- do.call(npsigtest, c(call.args, dots))

  ev$call <- .np_public_replay_call(match.call(expand.dots = FALSE), "npsigtest")
  environment(ev$call) <- parent.frame()
  return(.np_test_timed_result(ev, started))
}
