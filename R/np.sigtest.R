# This function implements an individual test of significance for both
# discrete (Racine, hart, Li, 2006, ER) and continuous variables
# (Racine, 1997, JBES). It accepts a data frame for explanatory data
# (mixed datatypes allowed), a vector for y for a regression model, an
# npregbw object, and a set of indices for the columns of X for which
# the test is to be run (default = all).

if (getRversion() >= "2.15.1")
  utils::globalVariables(".npsig_worker")

.npRmpi_npsig_extract_xy_from_bws <- function(obj) {
  if (!is.null(obj$call)) {
    call.names <- names(obj$call)
    if (!is.null(call.names) &&
        any(call.names == "xdat") &&
        any(call.names == "ydat")) {
      xdat <- .np_eval_bws_call_arg(obj, "xdat")
      ydat <- .np_eval_bws_call_arg(obj, "ydat")
      return(list(xdat = xdat, ydat = ydat))
    }
  }

  if (!is.null(obj$formula) && !is.null(obj$call)) {
    tt <- terms(obj$formula)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(obj$call), nomatch = 0)
    tmf <- obj$call[c(1, m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    mf.args <- as.list(tmf)[-1L]
    tmf <- .np_bws_formula_model_frame(obj, mf.args)

    ydat <- model.response(tmf)
    xdat <- tmf[, .np_formula_term_names(attr(attr(tmf, "terms"), "term.labels")), drop = FALSE]
    return(list(xdat = xdat, ydat = ydat))
  }

  stop("unable to extract xdat/ydat from bandwidth object")
}

.npRmpi_npsig_validate_index <- function(index, xdat) {
  if(anyNA(index)) stop("index must not contain missing values")
  if(any(index < 1 | index > NCOL(xdat), na.rm = TRUE)) stop(paste("invalid index provided: index entries must lie between 1 and ",NCOL(xdat),sep=""))
  if(length(unique(index)) < length(index)) stop("index contains repeated values (must be unique)")
  invisible(TRUE)
}

.npRmpi_with_local_regression <- function(expr) {
  old.disable <- getOption("npRmpi.autodispatch.disable")
  old.ctx <- getOption("npRmpi.autodispatch.context")
  old.local <- getOption("npRmpi.local.regression.mode")
  options(npRmpi.autodispatch.disable = TRUE)
  options(npRmpi.autodispatch.context = TRUE)
  options(npRmpi.local.regression.mode = TRUE)
  on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
  on.exit(options(npRmpi.autodispatch.context = old.ctx), add = TRUE)
  on.exit(options(npRmpi.local.regression.mode = old.local), add = TRUE)
  old.mode <- .Call("C_np_set_local_regression_mode", TRUE, PACKAGE = "npRmpi")
  on.exit(.Call("C_np_set_local_regression_mode", old.mode, PACKAGE = "npRmpi"), add = TRUE)
  force(expr)
}

.npRmpi_npsig_npreg_local <- function(...) {
  .npRmpi_with_local_regression(.npreg_complete(...))
}

.npRmpi_npsig_do_local <- function(extra.args = NULL, ...) {
  args <- c(list(...), if (length(extra.args)) extra.args else NULL)
  do.call(.npRmpi_npsig_npreg_local, args)
}

.npRmpi_npsig_do_leaf <- function(fun, extra.args = NULL, ...) {
  args <- c(list(...), if (length(extra.args)) extra.args else NULL)
  .npRmpi_autodispatch_untag(do.call(fun, args))
}

.npRmpi_npsig_npreg_leaf <- function(extra.args = NULL, ...) {
  .npRmpi_npsig_do_leaf(npreg, extra.args = extra.args, ...)
}

# Preserve the dispatched fit at ordinary entry and the collective fit inside
# a broadcast. Only an intentionally non-dispatched caller with idle workers
# needs the local owner; it cannot enter a native collective by itself.
.npRmpi_npsig_npreg_prepare <- function(extra.args = NULL, ...) {
  if (.npRmpi_autodispatch_active() || .npRmpi_npsig_collective_context())
    .npRmpi_npsig_do_leaf(.npreg_complete, extra.args = extra.args, ...)
  else
    .npRmpi_npsig_do_local(extra.args = extra.args, ...)
}

.npRmpi_npsig_collective_context <- function() {
  isTRUE(.npRmpi_autodispatch_called_from_bcast())
}

.npRmpi_npsig_bootstrap_seed_plan <- function(num.obs,
                                              boot.num,
                                              boot.method,
                                              draw.wild.mult,
                                              a,
                                              b,
                                              p.a) {
  seeds <- vector("list", boot.num)
  for (i.star in seq_len(boot.num)) {
    seeds[[i.star]] <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (boot.method == "iid" || boot.method == "pairwise") {
      sample.int(num.obs, replace = TRUE)
    } else if (boot.method == "wild") {
      draw.wild.mult(num.obs, a, b, p.a)
    } else if (boot.method == "wild-rademacher") {
      draw.wild.mult(num.obs, -1, 1, p.a)
    } else {
      stop(sprintf("unsupported bootstrap method '%s'", boot.method), call. = FALSE)
    }
  }
  seeds
}

# Check inside the existing rank-local failure envelope, not in the planner:
# a rank-specific RNG refusal before a collective can strand its peers.
# These bootstrap laws draw uniforms only; an unused custom normal is harmless.
.npRmpi_npsig_replay_check <- function(task.idx, seed.plan) {
  for (i in task.idx) {
    seed <- seed.plan[[i]]
    .np_bias_custom_replay_check(
      custom.uniform = as.integer(seed[[1L]]) %% 100L == 5L,
      custom.normal = FALSE, normal = FALSE)
  }
  invisible(NULL)
}

.npRmpi_npsig_gather_rank_chunks <- function(gathered, size) {
  size <- as.integer(size)[1L]
  if (is.na(size) || size < 1L)
    stop("invalid MPI gather size")

  if (is.matrix(gathered)) {
    if (!identical(ncol(gathered), size))
      stop("npsigtest MPI gather returned malformed matrix output", call. = FALSE)
    return(lapply(seq_len(size), function(j) gathered[, j]))
  }

  if (is.array(gathered)) {
    dims <- dim(gathered)
    if (length(dims) < 2L || !identical(dims[[length(dims)]], size))
      stop("npsigtest MPI gather returned malformed array output", call. = FALSE)
    return(lapply(seq_len(size), function(j) gathered[, j]))
  }

  if (is.list(gathered)) {
    if (!identical(length(gathered), size))
      stop("npsigtest MPI gather returned malformed list output", call. = FALSE)
    return(gathered)
  }

  chunks <- as.list(gathered)
  if (!identical(length(chunks), size))
    stop("npsigtest MPI gather returned malformed atomic output", call. = FALSE)
  chunks
}

.npRmpi_npsig_parallel_boot_values_collective <- function(boot.seeds,
                                                          worker,
                                                          progress.context = NULL,
                                                          comm = 1L) {
  n.boot <- length(boot.seeds)
  if (n.boot < 1L)
    return(numeric(0))

  size <- mpi.comm.size(comm)
  if (size < 2L) {
    local.idx <- seq_len(n.boot)
    return(as.numeric(worker(local.idx, boot.seeds)))
  }

  rank <- mpi.comm.rank(comm)
  local.idx <- seq_len(n.boot)
  local.idx <- local.idx[(local.idx - 1L) %% size == rank]
  local.vals <- as.numeric(unlist(.npRmpi_bootstrap_collective_apply(
    n.boot, if (is.null(progress.context$tile.width)) 8L else progress.context$tile.width,
    function(ids, pos) as.numeric(worker(ids, boot.seeds)),
    progress = if (!is.null(progress.context)) function(done) {
      progress.context$state <- .np_progress_step(progress.context$state, done = done)
    }, comm = comm), use.names = FALSE))

  gathered <- mpi.gather.Robj(local.vals, root = 0L, comm = comm)
  if (rank == 0L) {
    out <- numeric(n.boot)
    gathered <- .npRmpi_npsig_gather_rank_chunks(gathered = gathered, size = size)
    for (r in seq_len(size)) {
      idx.r <- seq_len(n.boot)
      idx.r <- idx.r[(idx.r - 1L) %% size == r - 1L]
      vals.r <- as.numeric(gathered[[r]])
      if (length(idx.r) != length(vals.r))
        stop("npsigtest MPI gather returned mismatched bootstrap chunk lengths", call. = FALSE)
      if (length(idx.r))
        out[idx.r] <- vals.r
    }
    mpi.bcast.Robj(out, rank = 0L, comm = comm)
    out
  } else {
    mpi.bcast.Robj(rank = 0L, comm = comm)
  }
}

.npRmpi_npsig_bootstrap_tasks <- function(n.boot, chunk.size) {
  starts <- seq.int(1L, n.boot, by = chunk.size)
  lapply(starts, function(start) {
    list(
      start = as.integer(start),
      bsz = as.integer(min(chunk.size, n.boot - start + 1L)),
      report.internal = TRUE
    )
  })
}

.npRmpi_npsig_parallel_boot_values <- function(boot.seeds,
                                               worker,
                                               required.bindings = NULL,
                                               what = "npsigtest",
                                               profile.where = NA_character_,
                                               progress.context = NULL,
                                               comm = 1L) {
  n.boot <- length(boot.seeds)
  if (n.boot < 1L)
    return(numeric(0))

  if (!is.null(progress.context)) {
    progress.context$fanout.active <- TRUE
    on.exit(progress.context$fanout.active <- FALSE, add = TRUE)
  }
  if (.npRmpi_npsig_collective_context()) {
    return(.npRmpi_npsig_parallel_boot_values_collective(
      boot.seeds = boot.seeds,
      worker = worker,
      progress.context = progress.context,
      comm = comm
    ))
  }

  if (!isTRUE(.npRmpi_has_active_slave_pool(comm = comm))) {
    return(as.numeric(worker(seq_len(n.boot), boot.seeds)))
  }

  workers <- max(1L, .npRmpi_bootstrap_worker_count(comm = comm))
  chunk.size <- max(1L, as.integer(floor(n.boot / workers)))
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = n.boot,
    chunk.size = chunk.size,
    comm = comm,
    include.master = TRUE
  )
  tasks <- .npRmpi_npsig_bootstrap_tasks(n.boot = n.boot, chunk.size = chunk.size)

  bindings <- c(list(.npsig_worker = worker), required.bindings)

  worker.chunk <- function(task, boot.seeds) {
    idx <- seq.int(task$start, length.out = task$bsz)
    vals <- as.numeric(.npsig_worker(idx, boot.seeds))
    matrix(vals, nrow = task$bsz, ncol = 1L)
  }

  out <- .npRmpi_bootstrap_run_fanout(
    tasks = tasks,
    worker = worker.chunk,
    ncol.out = 1L,
    what = what,
    profile.where = profile.where,
    comm = comm,
    master_local_chunk = TRUE,
    required.bindings = bindings,
    progress.context = progress.context,
    boot.seeds = boot.seeds
  )

  as.numeric(out[, 1L])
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

.npRmpi_npsig_bootstrap_bw_reselect <- function(xdat,
                                                ydat,
                                                bws.seed,
                                                extra.args = list(),
                                                bootstrap.iter,
                                                bw.fun = npregbw,
                                                localize = TRUE) {
  bw.args <- if (length(extra.args)) extra.args else list()
  bw.args[c("xdat", "ydat", "bws")] <- NULL

  user.nmulti <- !is.null(names(bw.args)) &&
    "nmulti" %in% names(bw.args) &&
    !is.null(bw.args$nmulti)

  if (!user.nmulti && bootstrap.iter > 1L)
    bw.args$nmulti <- 1L

  call.args <- c(list(xdat = xdat, ydat = ydat, bws = bws.seed), bw.args)

  result <- .np_progress_with_legacy_suppressed(
    if (localize) {
      .npRmpi_with_local_regression(do.call(bw.fun, call.args))
    } else {
      do.call(bw.fun, call.args)
    }
  )

  .npRmpi_autodispatch_untag(result)
}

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
    z <- .Call("C_np_sigtest_residual_block", level$kw, response, rows, PACKAGE = "npRmpi")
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
                  residual, scale, PACKAGE = "npRmpi")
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
        expr = .npRmpi_with_local_regression(.np_npsig_scalar_batch(bws, xdat, tested.index, payload, structural, context)))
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
          .npRmpi_with_local_regression(.np_with_compiled_fit_progress(
            label = "Fitting regression", total = fit.total,
            expr = .np_regression_direct(bws = bws, txdat = xdat,
              tydat = payload[, column], gradients = TRUE, se = TRUE,
              gradient.coordinate = tested.index,
              bootstrap.responses = if (replay && column == 1L)
                payload else NULL)))
        } else {
          .npRmpi_npsig_npreg_local(bws = bws, txdat = xdat,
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

  # Activate only this rank's native activity; worker renderers remain silent.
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

# Streamed statistics retain training-row identity for generalized-NN radii.
# This conservative screen can also admit multiplicity equal to k, where the
# training radius is positive but a later external null-model query can fail.
# The native tile alone decides whether this training probe raises a condition.
.np_npsig_streamed_gnn_zero_radius_candidate <- function(bws, xdat, index) {
  if (!identical(bws[["type", exact = TRUE]], "generalized_nn"))
    return(FALSE)

  categorical <- vapply(
    xdat[index],
    function(variable) is.factor(variable) || is.ordered(variable),
    logical(1L)
  )
  if (!any(categorical))
    return(FALSE)

  icon <- as.logical(bws[["icon", exact = TRUE]])
  bandwidth <- as.double(bws[["bw", exact = TRUE]][icon])
  continuous <- xdat[icon]
  n <- nrow(xdat)
  if (!length(continuous) || n < 2L || length(bandwidth) != length(continuous) ||
      anyNA(bandwidth) || any(!is.finite(bandwidth)) || any(bandwidth < 1))
    return(FALSE)

  # R's round() mirrors the native np_fround() tie-to-even conversion here.
  lookup.k <- pmin(round(bandwidth), n - 1L)
  any(vapply(seq_along(continuous), function(j) {
    values <- continuous[[j]]
    multiplicity <- tabulate(match(values, unique(values)))
    length(multiplicity) && max(multiplicity) >= lookup.k[[j]]
  }, logical(1L)))
}

.np_npsig_streamed_gnn_zero_radius_preflight <- function(bws, xdat, ydat,
                                                          index) {
  if (!.np_npsig_streamed_gnn_zero_radius_candidate(
        bws = bws, xdat = xdat, index = index))
    return(invisible(FALSE))

  categorical <- index[vapply(
    xdat[index],
    function(variable) is.factor(variable) || is.ordered(variable),
    logical(1L)
  )]
  .np_npsig_streamed_iid_tile(
    bws = bws,
    xdat = xdat,
    tested.index = categorical[[1L]],
    response.matrix = matrix(as.double(ydat), ncol = 1L),
    null.mean = as.double(ydat),
    residual.pool = as.double(ydat),
    pivotal = FALSE
  )
  invisible(TRUE)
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

  .npRmpi_require_active_slave_pool(where = "npsigtest()")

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

  ## Fast-fail contract for invalid index values must run before any
  ## expensive/distributed bandwidth/regression work.
  .npRmpi_npsig_validate_index(index = index, xdat = xdat)

  pivot.plan <- .np_npsig_pivot_plan(
    pivot = pivot,
    xdat = xdat,
    index = index,
    joint = joint
  )
  pivot <- pivot.plan$requested

  bws <- local({
    old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
    options(npRmpi.autodispatch.disable = TRUE)
    on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
    npregbw(xdat = xdat, ydat = ydat, bws = bws, bandwidth.compute = FALSE)
  })
  bws <- .npRmpi_autodispatch_untag(bws)

  if (is.factor(ydat))
    stop("dependent variable must be continuous.")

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

  tested.names <- names(xdat)[index]
  missing.names <- is.na(tested.names) | !nzchar(tested.names)
  tested.names[missing.names] <- paste("variable", index[missing.names])
  progress <- .np_npsig_progress_begin(tested.names, B, joint)
  progress <- .np_progress_show_now(progress)
  previous.fit.forward <- .np_progress_runtime$fit_forward
  .np_progress_runtime$fit_forward <- function() {
    # During fan-out, receipts update the shared context, not this local copy.
    # Native master-task heartbeats must retain those completed replications.
    active <- isTRUE(progress.context$fanout.active)
    current <- if (active) progress.context$state else progress
    progress <<- .np_progress_step(current, done = current$last_done)
    if (active) progress.context$state <- progress
  }
  on.exit(.np_progress_runtime$fit_forward <- previous.fit.forward, add = TRUE)
  progress.active <- TRUE
  progress.context <- new.env(parent = emptyenv())
  on.exit({
    if (isTRUE(progress.active)) {
      current <- progress.context[["state"]]
      if (!is.list(current) || !identical(current[["id"]], progress[["id"]]))
        current <- progress
      tryCatch(.np_progress_abort(current),
               error = function(e) NULL, interrupt = function(e) NULL)
    }
  }, add = TRUE)

  ## Save seed prior to setting.  The computational owner is selected before
  ## this boundary so unsupported calls enter the incumbent without RNG work.

  seed.state <- .np_rng_scope_capture(collective = .npRmpi_rng_scope_collective())
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)

  collective.mode <- .npRmpi_npsig_collective_context()
  if (boot.type == "II")
    bws.original <- bws

  num.obs <- nrow(xdat)
  npreg.eval.fun <- if (boot.type == "II") .npRmpi_npsig_npreg_leaf else .npRmpi_npsig_npreg_prepare

  nn.stage <- "unrestricted gradient evaluation"
  .np_with_nn_radius_context({

  if (streamed.iid) {
    nn.stage <- "bootstrap geometry preflight"
    .np_npsig_streamed_gnn_zero_radius_preflight(
      bws = bws, xdat = xdat, ydat = ydat, index = index
    )
    nn.stage <- "unrestricted gradient evaluation"
  }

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

    if (boot.type == "II")
      bws <- bws.original

    ## Note - xdat must be a data frame

    ## Construct In, the average value of the squared derivatives of
    ## the jth element, discrete or continuous

    progress <- .np_progress_step(progress)
    nn.stage <- "unrestricted gradient evaluation"
    npreg.out <- npreg.eval.fun(extra.args,
                                txdat = xdat,
                                tydat = ydat,
                                bws = bws,
                                gradients = TRUE,
                                se = pivot.use)

    In <- .np_npsig_statistic(npreg.out, index = index, pivot = pivot.use,
                              structural = structural)
    progress <- .np_progress_step(progress)

    if (all(.np_npsig_zero_effects(npreg.out, index,
                                  if (pivot.use) structural else NULL))) {
      .np_npsig_advance_bootstrap_rng(num.obs, B, boot.method)
      progress <- .np_npsig_progress_complete(progress, skipped = TRUE)
      progress <- .np_progress_end(progress)
      progress.active <- FALSE
      result <- sigtest(In = 0, In.bootstrap = matrix(NA_real_, B, 1L),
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
        npreg.unres <- npreg.eval.fun(extra.args,
                                      txdat = xdat,
                                      tydat = ydat,
                                      bws = bws,
                                      residuals = TRUE)
        scale(npreg.unres$resid)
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
      mhat.xi <-  npreg.eval.fun(extra.args,
                                 txdat = xdat,
                                 tydat = ydat,
                                 exdat = xdat.eval,
                                 bws = bws)$mean
      progress <- .np_progress_step(progress)

      ## Rescale and recenter the residuals under the null to those
      ## under the alternative
      
      ei <- as.numeric(scale(ydat-mhat.xi)*ei.unres.scale+ei.unres.center)
      
      ## Recenter the residuals to have mean zero

      ei <- ei - mean(ei)
      
    }

    if (boot.type == "II") {
      bws.boot.prev <- bws.original

      nn.stage <- "bootstrap"
      for (i.star in seq_len(B)) {
        if (boot.method == "iid") {
          ydat.star <- mhat.xi + ei[sample.int(num.obs, replace = TRUE)]
        } else if (boot.method == "wild") {
          ydat.star <- mhat.xi + ei * draw.wild.mult(num.obs, a, b, P.a)
        } else if (boot.method == "wild-rademacher") {
          ydat.star <- mhat.xi + ei * draw.wild.mult(
            num.obs, -1, 1, P.rademacher
          )
        } else {
          boot.index <- sample.int(num.obs, replace = TRUE)
          ydat.star <- ydat[boot.index]
          xdat.star <- xdat[boot.index,]
          for (jj in index)
            xdat.star[, jj] <- xdat[, jj]
        }

        if (boot.method == "pairwise") {
          bws.boot <- .npRmpi_npsig_bootstrap_bw_reselect(
            xdat = xdat.star,
            ydat = ydat.star,
            bws.seed = bws.boot.prev,
            extra.args = extra.args,
            bootstrap.iter = i.star,
            localize = FALSE
          )
        } else {
          bws.boot <- .npRmpi_npsig_bootstrap_bw_reselect(
            xdat = xdat,
            ydat = ydat.star,
            bws.seed = bws.boot.prev,
            extra.args = extra.args,
            bootstrap.iter = i.star,
            localize = FALSE
          )
        }

        bws.boot.prev <- bws.boot
        bws <- .np_npsig_replace_bandwidth(bws.original, bws.boot, index)

        if (boot.method == "pairwise") {
          npreg.boot <- .npRmpi_npsig_npreg_leaf(extra.args,
                                                 txdat = xdat.star,
                                                 tydat = ydat.star,
                                                 bws = bws,
                                                 gradients = TRUE,
                                                 se = pivot.use)
        } else {
          npreg.boot <- .npRmpi_npsig_npreg_leaf(extra.args,
                                                 txdat = xdat,
                                                 tydat = ydat.star,
                                                 bws = bws,
                                                 gradients = TRUE,
                                                 se = pivot.use)
        }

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
    } else {
      boot.seeds <- .npRmpi_npsig_bootstrap_seed_plan(
        num.obs = num.obs,
        boot.num = B,
        boot.method = boot.method,
        draw.wild.mult = draw.wild.mult,
        a = a,
        b = b,
        p.a = if (identical(boot.method, "wild-rademacher")) P.rademacher else P.a
      )
      post.boot.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

      tile.width <- if (streamed.iid && pivot.use &&
        .np_npsig_joint_factor_batch(bws, index, num.obs)) {
        .np_npsig_categorical_batch_width(num.obs)
      } else 8L

      joint.eval <- function(task.idx, seed.plan) {
        .npRmpi_npsig_replay_check(task.idx, seed.plan)
        out <- numeric(length(task.idx))
        if (streamed.iid) {
          for (tile.start in seq.int(1L, length(task.idx), by = tile.width)) {
            tile.count <- min(tile.width, length(task.idx) - tile.start + 1L)
            tile.position <- tile.start:(tile.start + tile.count - 1L)
            response.matrix <- vapply(
              tile.position,
              function(position) {
                assign(".Random.seed", seed.plan[[task.idx[position]]],
                       envir = .GlobalEnv)
                if (identical(boot.method, "iid")) {
                  donor <- sample.int(num.obs, replace = TRUE)
                  mhat.xi + ei[donor]
                } else {
                  wild.values <- if (identical(boot.method, "wild"))
                    c(a, b, P.a) else c(-1, 1, P.rademacher)
                  mhat.xi + ei * draw.wild.mult(
                    num.obs, wild.values[[1L]], wild.values[[2L]],
                    wild.values[[3L]]
                  )
                }
              },
              numeric(num.obs)
            )
            out[tile.position] <- .np_npsig_streamed_response_statistic(
              bws = bws,
              xdat = xdat,
              index = index,
              response.matrix = response.matrix,
              pivotal = pivot.use,
              structural = structural,
              context = sprintf("bootstrap replications %s",
                paste(task.idx[tile.position], collapse = ", "))
            )
            .npRmpi_bootstrap_task_checkpoint(max(tile.position))
          }
          return(out)
        }
        for (kk in seq_along(task.idx)) {
          assign(".Random.seed", seed.plan[[task.idx[kk]]], envir = .GlobalEnv)
          if (boot.method == "iid") {
            ydat.star <- mhat.xi + ei[sample.int(num.obs, replace = TRUE)]
            npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                 txdat = xdat,
                                                 tydat = ydat.star,
                                                 bws = bws,
                                                 gradients = TRUE,
                                                 se = pivot.use)
          } else if (boot.method == "wild") {
            ydat.star <- mhat.xi + ei * draw.wild.mult(num.obs, a, b, P.a)
            npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                 txdat = xdat,
                                                 tydat = ydat.star,
                                                 bws = bws,
                                                 gradients = TRUE,
                                                 se = pivot.use)
          } else if (boot.method == "wild-rademacher") {
            ydat.star <- mhat.xi + ei * draw.wild.mult(
              num.obs, -1, 1, P.rademacher
            )
            npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                 txdat = xdat,
                                                 tydat = ydat.star,
                                                 bws = bws,
                                                 gradients = TRUE,
                                                 se = pivot.use)
          } else {
            boot.index <- sample.int(num.obs, replace = TRUE)
            ydat.star <- ydat[boot.index]
            xdat.star <- xdat[boot.index,]
            for (jj in index)
              xdat.star[, jj] <- xdat[, jj]
            npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                 txdat = xdat.star,
                                                 tydat = ydat.star,
                                                 bws = bws,
                                                 gradients = TRUE,
                                                 se = pivot.use)
          }

          out[kk] <- .np_npsig_statistic(
            npreg.boot,
            index = index,
            pivot = pivot.use,
            structural = if (pivot.use && identical(boot.method, "pairwise"))
              .np_npsig_structure(bws, xdat.star, index) else structural,
            context = sprintf("bootstrap replication %d", task.idx[kk])
          )
          .npRmpi_bootstrap_task_checkpoint(kk)
        }
        out
      }

      joint.bindings <- list(
        tile.width = tile.width,
        .npRmpi_npsig_replay_check = .npRmpi_npsig_replay_check,
        boot.method = boot.method,
        xdat = xdat,
        ydat = ydat,
        bws = bws,
        index = index,
        pivot.use = pivot.use,
        structural = structural,
        .np_npsig_statistic = .np_npsig_statistic,
        .np_npsig_structure = .np_npsig_structure,
        .np_npsig_zero_effects = .np_npsig_zero_effects,
        num.obs = num.obs,
        draw.wild.mult = draw.wild.mult,
        a = a,
        b = b,
        P.a = P.a,
        extra.args = extra.args,
        streamed.iid = streamed.iid,
        .np_npsig_streamed_iid_tile = .np_npsig_streamed_iid_tile,
        .np_npsig_streamed_response_statistic =
          .np_npsig_streamed_response_statistic
      )
      if (boot.method != "pairwise")
        joint.bindings <- c(joint.bindings, list(mhat.xi = mhat.xi, ei = ei))

      progress.context$tile.width <- tile.width
      progress.context$state <- progress
      progress.context$done <- NULL
      progress.context$use.bootstrap.done <- TRUE
      progress.context$force.next <- TRUE

      nn.stage <- "bootstrap"
      In.vec <- .npRmpi_npsig_parallel_boot_values(
        boot.seeds = boot.seeds,
        worker = joint.eval,
        required.bindings = joint.bindings,
        what = "npsigtest",
        profile.where = "npsigtest:joint",
        progress.context = progress.context
      )
      assign(".Random.seed", post.boot.seed, envir = .GlobalEnv)
      progress <- progress.context$state
      progress <- .np_progress_step(progress, done = B)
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
      streamed.unrestricted <- npreg.eval.fun(
        extra.args,
        txdat = xdat,
        tydat = ydat,
        bws = bws,
        gradients = TRUE,
        se = any(pivot.plan$effective)
      )
      progress <- .np_progress_step(progress)
    }

    for(i in index) {
      
      ## Increment counter...
      
      ii <- ii + 1
      progress <- .np_npsig_progress_target(progress, tested.names[[ii]], ii)
      pivot.use <- pivot.plan$effective[[ii]]
      structural.test <- structural[, ii, drop = FALSE]

      if (boot.type == "II")
        bws <- bws.original

      ## Note - xdat must be a data frame
      
      ## Construct In, the average value of the squared derivatives of
      ## the jth element, discrete or continuous
      
      if (streamed.iid) {
        npreg.out <- streamed.unrestricted
      } else {
        progress <- .np_progress_step(progress)
        nn.stage <- "unrestricted gradient evaluation"
        npreg.out <- npreg.eval.fun(extra.args,
                                    txdat = xdat,
                                    tydat = ydat,
                                    bws = bws,
                                    gradients = TRUE,
                                    se = pivot.use)
      }

      In[ii] <- .np_npsig_statistic(npreg.out, index = i, pivot = pivot.use,
                                    structural = structural.test)
      progress <- .np_progress_step(progress)

      if (all(.np_npsig_zero_effects(npreg.out, i,
                                    if (pivot.use) structural.test else NULL))) {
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
          npreg.unres <- npreg.eval.fun(extra.args,
                                        txdat = xdat,
                                        tydat = ydat,
                                        bws = bws,
                                        residuals = TRUE)
          ei.unres <- scale(npreg.unres$resid)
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
        mhat.xi <-  npreg.eval.fun(extra.args,
                                   txdat = xdat,
                                   tydat = ydat,
                                   exdat = xdat.eval,
                                   bws = bws)$mean
        progress <- .np_progress_step(progress)
        
        ## Rescale and recenter the residuals under the null to those
        ## under the alternative
        
        ei <- as.numeric(scale(ydat-mhat.xi)*ei.unres.scale+ei.unres.center)
        
        ## Recenter the residuals to have mean zero
        
        ei <- ei - mean(ei)
        
      }

      if (boot.type == "II") {
        bws.boot.prev <- bws.original

        nn.stage <- "bootstrap"
        for (i.star in seq_len(B)) {
          if (boot.method == "iid") {
            ydat.star <- mhat.xi + ei[sample.int(num.obs, replace = TRUE)]
          } else if (boot.method == "wild") {
            ydat.star <- mhat.xi + ei * draw.wild.mult(num.obs, a, b, P.a)
          } else if (boot.method == "wild-rademacher") {
            ydat.star <- mhat.xi + ei * draw.wild.mult(
              num.obs, -1, 1, P.rademacher
            )
          } else {
            boot.index <- sample.int(num.obs, replace = TRUE)
            ydat.star <- ydat[boot.index]
            xdat.star <- xdat
            xdat.star[, -i] <- xdat[boot.index, -i]
          }

          if (boot.method == "pairwise") {
            bws.boot <- .npRmpi_npsig_bootstrap_bw_reselect(
              xdat = xdat.star,
              ydat = ydat.star,
              bws.seed = bws.boot.prev,
              extra.args = extra.args,
              bootstrap.iter = i.star,
              localize = FALSE
            )
          } else {
            bws.boot <- .npRmpi_npsig_bootstrap_bw_reselect(
              xdat = xdat,
              ydat = ydat.star,
              bws.seed = bws.boot.prev,
              extra.args = extra.args,
              bootstrap.iter = i.star,
              localize = FALSE
            )
          }

          bws.boot.prev <- bws.boot
          bws <- .np_npsig_replace_bandwidth(bws.original, bws.boot, i)

          if (boot.method == "pairwise") {
            npreg.boot <- .npRmpi_npsig_npreg_leaf(extra.args,
                                                   txdat = xdat.star,
                                                   tydat = ydat.star,
                                                   bws = bws,
                                                   gradients = TRUE,
                                                   se = pivot.use)
          } else {
            npreg.boot <- .npRmpi_npsig_npreg_leaf(extra.args,
                                                   txdat = xdat,
                                                   tydat = ydat.star,
                                                   bws = bws,
                                                   gradients = TRUE,
                                                   se = pivot.use)
          }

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
      } else {
        boot.seeds <- .npRmpi_npsig_bootstrap_seed_plan(
          num.obs = num.obs,
          boot.num = B,
          boot.method = boot.method,
          draw.wild.mult = draw.wild.mult,
          a = a,
          b = b,
          p.a = if (identical(boot.method, "wild-rademacher")) P.rademacher else P.a
        )
        post.boot.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

        indiv.eval <- function(task.idx, seed.plan) {
          .npRmpi_npsig_replay_check(task.idx, seed.plan)
          out <- numeric(length(task.idx))
          if (streamed.iid) {
            tile.width <- if (pivot.use && is.factor(xdat[[i]]) &&
              .np_npsig_categorical_batch_eligible(bws, num.obs)) .np_npsig_categorical_batch_width(num.obs) else 8L
            for (tile.start in seq.int(1L, length(task.idx), by = tile.width)) {
              tile.count <- min(tile.width, length(task.idx) - tile.start + 1L)
              tile.position <- tile.start:(tile.start + tile.count - 1L)
              donor.index <- NULL
              response.matrix <- NULL
              if (identical(boot.method, "iid")) {
                donor.index <- vapply(
                  tile.position,
                  function(position) {
                    assign(".Random.seed", seed.plan[[task.idx[position]]],
                           envir = .GlobalEnv)
                    sample.int(num.obs, replace = TRUE)
                  },
                  integer(num.obs)
                )
              } else {
                wild.values <- if (identical(boot.method, "wild"))
                  c(a, b, P.a) else c(-1, 1, P.rademacher)
                response.matrix <- vapply(
                  tile.position,
                  function(position) {
                    assign(".Random.seed", seed.plan[[task.idx[position]]],
                           envir = .GlobalEnv)
                    mhat.xi + ei * draw.wild.mult(
                      num.obs, wild.values[[1L]], wild.values[[2L]],
                      wild.values[[3L]]
                    )
                  },
                  numeric(num.obs)
                )
              }
              out[tile.position] <- .np_npsig_streamed_iid_tile(
                bws = bws,
                xdat = xdat,
                tested.index = i,
                donor.index = donor.index,
                response.matrix = response.matrix,
                null.mean = mhat.xi,
                residual.pool = ei,
                pivotal = pivot.use,
                structural = structural.test,
                context = sprintf("bootstrap replications %s",
                  paste(task.idx[tile.position], collapse = ", "))
              )
              .npRmpi_bootstrap_task_checkpoint(max(tile.position))
            }
            return(out)
          }
          for (kk in seq_along(task.idx)) {
            assign(".Random.seed", seed.plan[[task.idx[kk]]], envir = .GlobalEnv)
            if (boot.method == "iid") {
              ydat.star <- mhat.xi + ei[sample.int(num.obs, replace = TRUE)]
              npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                   txdat = xdat,
                                                   tydat = ydat.star,
                                                   bws = bws,
                                                   gradients = TRUE,
                                                   se = pivot.use)
            } else if (boot.method == "wild") {
              ydat.star <- mhat.xi + ei * draw.wild.mult(num.obs, a, b, P.a)
              npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                   txdat = xdat,
                                                   tydat = ydat.star,
                                                   bws = bws,
                                                   gradients = TRUE,
                                                   se = pivot.use)
            } else if (boot.method == "wild-rademacher") {
              ydat.star <- mhat.xi + ei * draw.wild.mult(
                num.obs, -1, 1, P.rademacher
              )
              npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                   txdat = xdat,
                                                   tydat = ydat.star,
                                                   bws = bws,
                                                   gradients = TRUE,
                                                   se = pivot.use)
            } else {
              boot.index <- sample.int(num.obs, replace = TRUE)
              ydat.star <- ydat[boot.index]
              xdat.star <- xdat
              xdat.star[, -i] <- xdat[boot.index, -i]
              if (direct.pairwise) {
                out[kk] <- .np_npsig_streamed_response_statistic(
                  bws = bws,
                  xdat = xdat.star,
                  index = i,
                  response.matrix = matrix(ydat.star, ncol = 1L),
                  pivotal = pivot.use,
                  structural = if (pivot.use)
                    .np_npsig_structure(bws, xdat.star, i) else NULL,
                  context = sprintf("bootstrap replication %d", task.idx[kk])
                )
              } else {
                npreg.boot <- .npRmpi_npsig_do_local(extra.args,
                                                     txdat = xdat.star,
                                                     tydat = ydat.star,
                                                     bws = bws,
                                                     gradients = TRUE,
                                                     se = pivot.use)
              }
            }

            if (!direct.pairwise)
              out[kk] <- .np_npsig_statistic(
                npreg.boot,
                index = i,
                pivot = pivot.use,
                structural = if (pivot.use && identical(boot.method, "pairwise"))
                  .np_npsig_structure(bws, xdat.star, i) else structural.test,
                context = sprintf("bootstrap replication %d", task.idx[kk])
              )
            .npRmpi_bootstrap_task_checkpoint(kk)
          }
          out
        }

        indiv.bindings <- list(
          .npRmpi_npsig_replay_check = .npRmpi_npsig_replay_check,
          boot.method = boot.method,
          xdat = xdat,
          ydat = ydat,
          bws = bws,
          i = i,
          pivot.use = pivot.use,
          structural.test = structural.test,
          .np_npsig_statistic = .np_npsig_statistic,
          .np_npsig_structure = .np_npsig_structure,
          .np_npsig_zero_effects = .np_npsig_zero_effects,
          num.obs = num.obs,
          draw.wild.mult = draw.wild.mult,
          a = a,
          b = b,
          P.a = P.a,
          extra.args = extra.args,
          streamed.iid = streamed.iid,
          direct.pairwise = direct.pairwise,
          .np_npsig_streamed_iid_tile = .np_npsig_streamed_iid_tile,
          .np_npsig_streamed_response_statistic =
            .np_npsig_streamed_response_statistic
        )
        if (boot.method != "pairwise")
          indiv.bindings <- c(indiv.bindings, list(mhat.xi = mhat.xi, ei = ei))

        progress.context$tile.width <- if (streamed.iid && pivot.use &&
          is.factor(xdat[[i]]) && .np_npsig_categorical_batch_eligible(bws, num.obs)) .np_npsig_categorical_batch_width(num.obs) else 8L
        progress.context$state <- progress
        progress.context$done <- progress$last_done
        progress.context$use.bootstrap.done <- TRUE
        progress.context$force.next <- TRUE

        nn.stage <- "bootstrap"
        In.vec <- .npRmpi_npsig_parallel_boot_values(
          boot.seeds = boot.seeds,
          worker = indiv.eval,
          required.bindings = indiv.bindings,
          what = "npsigtest",
          profile.where = "npsigtest:indiv",
          progress.context = progress.context
        )
        assign(".Random.seed", post.boot.seed, envir = .GlobalEnv)
        progress <- progress.context$state
        progress <- .np_progress_step(progress, done = B)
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
  }, continuous.names = names(xdat)[bws[["icon", exact = TRUE]]],
     context = paste("npsigtest during", nn.stage))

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
  .npRmpi_require_active_slave_pool(where = "npsigtest()")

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

  ## autodispatch normalizes calls via match.call(), which can turn an
  ## originally unnamed formula first argument into named bws=... .
  ## Preserve legacy formula behavior by rewriting npregbw() call shape.
  if (bws.named && no.xdat && no.ydat && inherits(bws, "formula")) {
    sc$`bws` <- NULL
    sc$formula <- bws
    sc.bw <- sc
    sc.bw[[1]] <- quote(npregbw)
    bws.named <- FALSE
  } else {
    sc.bw <- sc
    sc.bw[[1]] <- quote(npregbw)
  }
  sc.bw[.np_npsig_default_test_args] <- NULL

  if(xdat.named) {
    if ("data" %in% sc.names)
      .np_data_argument_preflight(substitute(xdat), "xdat", sys.call(), parent.frame(), value = xdat)
    xdat <- toFrame(xdat)
  }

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
