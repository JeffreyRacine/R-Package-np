npplregbw <-
  function(...){
    mc <- match.call(expand.dots = FALSE)
    npRejectRenamedScaleFactorSearchArgs(names(mc$...), where = "npplregbw")
    .np_validate_public_dots(mc[["..."]], "npplregbw")
    method <- if ("plmethod" %in% names(mc$...))
      match.arg(...elt(match("plmethod", names(mc$...))), c("robinson", "joint.cv"))
    if (identical(method, "robinson")) {
      cl <- match.call()
      cl$plmethod <- NULL
      cl[[1L]] <- npplregbw
      return(eval(cl, parent.frame()))
    }
    if (identical(method, "joint.cv") && !isTRUE(.np_pljoint_service$active) &&
        .npRmpi_autodispatch_called_from_bcast()) {
      cl <- match.call()
      cl[[1L]] <- npplregbw
      caller <- parent.frame()
      return(.np_pljoint_public(eval(cl, caller)))
    }
    target <- .np_bw_dispatch_target(dots = mc$...,
                                     data_arg_names = c("xdat", "ydat", "zdat"),
                                     eval_env = parent.frame(),
                                     promise.frame = environment())
    .np_shape_guard(target)
    if (inherits(target, "pljointbandwidth") ||
        (identical(method, "joint.cv") && inherits(target, "plbandwidth")))
      stop("use npplreg() to replay saved partially linear bandwidths")
    if (identical(method, "joint.cv") && !inherits(target, "formula")) {
      value <- .np_pljoint_bandwidth(...)
      value$call <- .np_public_replay_call(mc, "npplregbw")
      return(value)
    }
    UseMethod("npplregbw", target)
  }

npplregbw.formula <-
  function(formula, data, subset, na.action, call, ...){
    mf <- match.call(expand.dots = FALSE)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(mf), nomatch = 0)
    mf <- mf[c(1,m)]
    formula.call <- .np_bw_formula_from_call(call_obj = call, eval_env = parent.frame())
    formula.obj <- .np_bw_resolve_formula(formula_obj = formula,
                                        formula_call = formula.call,
                                        eval_env = parent.frame())
    spec <- .np_plreg_formula_spec(formula.obj)
    mf[["formula"]] <- spec$joint
    capture <- new.env(parent = emptyenv())
    frame.args <- as.list(mf[-1L])
    frame.args$.np.capture <- capture
    frame <- do.call(.np_formula_model_frame, frame.args,
                     envir = parent.frame())
    roles <- .np_plreg_formula_split(frame, spec$terms, spec$xterms)
    dots <- list(...)
    .np_formula_frame_store(dots[[".np.formula.state", exact = TRUE]], frame)
    dots$.np.formula.state <- NULL
    .npRmpi.bw.metadata <- .npRmpi_bw_formula_plan(
      "npplregbw", .np_formula_call_public(match.call(expand.dots = FALSE)), parent.frame(),
      formula, frame, capture$na.action, terms = attr(roles$yz, "terms"), xterms = attr(roles$x, "terms"),
      chromoly = spec$chromoly, ynames = names(roles$yz)[attr(attr(roles$yz, "terms"), "response")])
    tbw <- do.call(npplregbw,
                  c(list(xdat = .npRmpi_plreg_role_wire(roles$x), ydat = model.response(roles$yz),
                         zdat = roles$yz[, .np_formula_term_names(spec$chromoly[[3L]]), drop = FALSE]),
                    .np_formula_options(dots, "npplregbw.formula")))
    if (inherits(tbw, "pljointbandwidth")) {
      tbw$call <- .np_public_replay_call(match.call(expand.dots = FALSE), "npplregbw")
      return(.np_pljoint_formula_bw(tbw, spec, formula.obj, frame, roles, capture$na.action))
    }

    .npRmpi_bw_formula_finish(tbw, .npRmpi.bw.metadata)
  }


npplregbw.NULL =
  function(xdat = stop("invoked without data `xdat'"),
           ydat = stop("invoked without data `ydat'"),
           zdat = stop("invoked without data `zdat'"),
           bws, ...){
    bw.labels <- list()
  .np_reject_native_data(substitute(list(...))[-1L])
  .np_reject_native_frame_args(substitute(list(...))[-1L])

    .npRmpi_require_active_slave_pool(where = "npplregbw()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    mc <- match.call(expand.dots = FALSE)
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L],
                                      environment(), omit.subset = FALSE)
    dot.names <- names(dots)
    nomad.requested <- "nomad" %in% dot.names &&
      (npValidateNomadControl(dots$nomad, "nomad") %in% c("true", "auto"))
    degree.select.value <- if ("degree.select" %in% dot.names) {
      match.arg(as.character(dots$degree.select[[1L]]),
                c("manual", "coordinate", "exhaustive"))
    } else {
      "manual"
    }
    automatic.degree.search <- isTRUE(nomad.requested) ||
      !identical(degree.select.value, "manual")
    regtype.value <- if ("regtype" %in% dot.names) {
      match.arg(as.character(dots$regtype[[1L]]), c("lc", "ll", "lp"))
    } else if (isTRUE(nomad.requested)) {
      "lp"
    } else {
      "lc"
    }
    search.engine.value <- if ("search.engine" %in% dot.names) {
      match.arg(as.character(dots$search.engine[[1L]]), c("nomad+powell", "cell", "nomad"))
    } else if (isTRUE(nomad.requested)) {
      "nomad+powell"
    } else {
      "nomad+powell"
    }
    .np_nomad_validate_inner_multistart(
      call_names = names(mc),
      dot.args = dots,
      regtype = regtype.value,
      automatic.degree.search = automatic.degree.search,
      search.engine = search.engine.value
    )
    if (.npRmpi_autodispatch_active() &&
        !isTRUE(automatic.degree.search) &&
        !isTRUE(.npRmpi_autodispatch_called_from_bcast()))
      return(.npRmpi_autodispatch_call(.np_omit_missing_na_call(mc, environment()),
        parent.frame(), owner.name = "npplregbw.NULL"))

    ## maintain x names and 'toFrame'
    bw.labels$x <- .np_bw_vector_label(xdat, substitute(xdat), parent.frame())
    xdat <- toFrame(xdat)

    ## maintain z names and 'toFrame'
    bw.labels$z <- .np_bw_vector_label(zdat, substitute(zdat), parent.frame())
    zdat <- toFrame(zdat)

    ## bandwidths

    bws = matrix(data = 0, nrow = 1+ncol(xdat), ncol = ncol(zdat))

    tbw <- npplregbw.default(xdat = xdat, ydat = ydat, zdat = zdat,
                             bws = bws, ...)

    ## clean up (possible) inconsistencies due to recursion ...
    environment(mc) <- parent.frame()
    tbw$call <- .np_public_replay_call(mc, "npplregbw")

    tbw <-
      updateBwNameMetadata(nameList = list(ynames = .npplregbw_sanitize_yname(deparse(substitute(ydat)))),
                           bws = tbw)

    .np_bw_finish_names(tbw, bw.labels)
  }

npplregbw.plbandwidth =
  function(xdat = stop("invoked without data `xdat'"),
           ydat = stop("invoked without data `ydat'"),
           zdat = stop("invoked without data `zdat'"),
           bws, nmulti, ...){
  .np_reject_native_data(substitute(list(...))[-1L])
  .np_reject_native_frame_args(substitute(list(...))[-1L])

    ## n observations
    ## rows are observations, columns are variables
    ## x is n x k
    ## y is n x 1
    ## z is n x p

    if (missing(nmulti)){
      nmulti <- npDefaultNmulti(dim(zdat)[2])
    }
    nmulti <- npValidateNmulti(nmulti)
    .npRmpi_require_active_slave_pool(where = "npplregbw()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    if (.npRmpi_autodispatch_active() &&
        !isTRUE(.npRmpi_autodispatch_called_from_bcast()))
      return(.npRmpi_autodispatch_call(.np_omit_missing_na_call(match.call(), environment()), parent.frame(), owner.name = "npplregbw.plbandwidth"))

    xdat = toFrame(xdat)
    zdat = toFrame(zdat)
    .np_require_numeric_response(ydat, "npplregbw", "ydat")

    ## catch and destroy NA's
    keep.rows <- rep_len(TRUE, nrow(xdat))
    rows.omit <- na.action(na.omit(data.frame(xdat,ydat,zdat)))
    if (length(rows.omit) > 0L)
      keep.rows[as.integer(rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Training data has no rows without NAs")

    xdat <- .np_data_rows(xdat, keep.rows)
    ydat <- .np_data_rows(ydat, keep.rows, frame = FALSE)
    zdat <- .np_data_rows(zdat, keep.rows)

    ## y on z
    total.groups <- 1L + ncol(xdat)
    .np_progress_bandwidth_set_coordinator(
      total_groups = total.groups,
      local_total = nmulti
    )
    total.time <-
      system.time({
        .np_progress_bandwidth_set_coordinator_group(1L, "E[y|z]")
        bws$bw$yzbw  <- .npregbw_auxiliary(xdat = zdat, ydat = ydat,
                                bws = bws$bw$yzbw, nmulti = nmulti, ...)

        ## x on z

        for (i in seq_len(ncol(xdat))) {
          .np_progress_bandwidth_set_coordinator_group(i + 1L, sprintf("E[%s|z]", names(xdat)[[i]]))
          bws$bw[[i+1]] <- .npregbw_auxiliary(xdat=zdat, ydat=xdat[,i],
                  bws = bws$bw[[i+1]], nmulti = nmulti, ...)
        }
      }, gcFirst = FALSE)[["elapsed"]]
    num.feval <- sum(sapply(bws$bw, function(bwi) {
      if (is.null(bwi$num.feval) || identical(bwi$num.feval, NA)) 0 else bwi$num.feval
    }))
    num.feval.fast <- sum(sapply(bws$bw, function(bwi) {
      if (is.null(bwi$num.feval.fast) || identical(bwi$num.feval.fast, NA)) 0 else bwi$num.feval.fast
    }))
    fval <- {
      fv <- unlist(lapply(bws$bw, function(bwi) bwi$fval))
      if (length(fv) == 0 || all(!is.finite(fv))) NA else sum(fv[is.finite(fv)])
    }
    bws <- plbandwidth(bws = bws$bw,
                       regtype = bws$regtype,
                       basis = bws$basis,
                       degree = bws$degree,
                       bernstein.basis = bws$bernstein.basis,
                       bwmethod = bws$method,
                       bwscaling = bws$scaling,
                       bwtype = bws$type,
                       ckertype = bws$ckertype,
                       ckerorder = bws$ckerorder,
                       ckerbound = bws$ckerbound,
                       ckerlb = bws$ckerlb,
                       ckerub = bws$ckerub,
                       ukertype = bws$ukertype,
                       okertype = bws$okertype,
                       xdati = bws$xdati,
                       ydati = bws$ydati,
                       zdati = bws$zdati,
                       xnames = bws$xnames,
                       ynames = bws$ynames,
                       znames = bws$znames,
                       nobs = NROW(xdat),
                       fval = fval,
                       num.feval = num.feval,
                       num.feval.fast = num.feval.fast,
                       rows.omit = rows.omit,
                       total.time = total.time)
    bws$bw <- .npplregbw_retain_child_training(bws$bw, xdat, ydat, zdat)
    bws$degree.policy <- if (isTRUE(bws$child.degree.common)) "common-child-degree" else "child-specific"
    bws

  }

.npplregbw_retain_child_training <- function(children, xdat, ydat, zdat,
                                           literal.response.call = FALSE) {
  # These calls were made inside package activations, not user formula frames.
  # Keep the native samples needed by an extracted child without serializing
  # an enclosing namespace and the constructor's transient search state.
  for (i in seq_along(children)) {
    children[[i]] <- .np_bws_retain_native_training(
      children[[i]], xdat = zdat,
      ydat = if (i == 1L) ydat else xdat[, i - 1L])
    # Compact constructor expressions must not become caller-data fallbacks.
    # Restore only an existing response argument, without creating a call.
    if (literal.response.call && !is.null(children[[i]]$call) &&
        "ydat" %in% names(children[[i]]$call) &&
        is.language(children[[i]]$call[["ydat"]]))
      children[[i]]$call[["ydat"]] <-
        children[[i]][[".np.native.training", exact = TRUE]][["ydat", exact = TRUE]]
  }
  children
}

.npplregbw_sanitize_yname <- function(yname) {
  yname <- paste(yname, collapse = " ")
  if (!nzchar(yname) || nchar(yname) > 80L || grepl("^c\\(", yname))
    return("y")
  yname
}

.npplregbw_build_plbandwidth <- function(xdat,
                                         ydat,
                                         zdat,
                                         bws,
                                         bandwidth.compute,
                                         reg.args,
                                         outer.args,
                                         child.degree = NULL) {
  yname <- .npplregbw_sanitize_yname(deparse(substitute(ydat)))

  plband <- list()
  child.reg.args <- reg.args
  if (!is.null(child.degree))
    child.reg.args$degree <- child.degree[[1L]]
  plband$yzbw <- do.call(
    .npregbw_auxiliary,
    c(list(xdat = zdat, ydat = if (any(vapply(child.reg.args, function(value)
      is.language(value) || typeof(value) == "bytecode", logical(1)))) ydat else quote(ydat), bws = bws[1, ]), child.reg.args)
  )

  for (i in seq_len(dim(xdat)[2])) {
    child.reg.args <- reg.args
    if (!is.null(child.degree))
      child.reg.args$degree <- child.degree[[i + 1L]]
    plband[[i + 1L]] <- do.call(
      .npregbw_auxiliary,
      c(list(xdat = zdat, ydat = if (any(vapply(child.reg.args, function(value)
      is.language(value) || typeof(value) == "bytecode", logical(1)))) xdat[, i] else quote(xdat[, i]), bws = bws[i + 1L, ]), child.reg.args)
    )
  }

  plbw.args <- c(
    list(
      bws = .npplregbw_retain_child_training(plband, xdat, ydat, zdat,
                                           literal.response.call = TRUE),
      nobs = dim(xdat)[1],
      fval = {
        fv <- unlist(lapply(plband, function(bwi) bwi$fval))
        if (length(fv) == 0 || all(!is.finite(fv))) NA else sum(fv[is.finite(fv)])
      },
      num.feval = sum(sapply(plband, function(bwi) {
        if (is.null(bwi$num.feval) || identical(bwi$num.feval, NA)) 0 else bwi$num.feval
      })),
      num.feval.fast = sum(sapply(plband, function(bwi) {
        if (is.null(bwi$num.feval.fast) || identical(bwi$num.feval.fast, NA)) 0 else bwi$num.feval.fast
      })),
      xdati = untangle(xdat),
      ydati = untangle(data.frame(ydat)),
      zdati = untangle(zdat),
      xnames = names(xdat),
      ynames = yname,
      znames = names(zdat),
      bandwidth.compute = bandwidth.compute
    ),
    outer.args
  )

  tbw <- do.call(plbandwidth, plbw.args)
  if (!is.null(child.degree)) {
    degree.keys <- vapply(child.degree, paste, collapse = ",", character(1L))
    tbw$degree.policy <- if (length(unique(degree.keys)) <= 1L) "common-child-degree" else "child-specific"
  }
  tbw
}

.npplregbw_build_plbandwidth_bcast_payload <- function(xdat, ydat, zdat,
                                                       bws, reg.args,
                                                       outer.args,
                                                       child.degree = NULL) {
  old.messages <- getOption("np.messages")
  if (!identical(as.integer(mpi.comm.rank(1L)), 0L))
    options(np.messages = FALSE)
  on.exit(options(np.messages = old.messages), add = TRUE)

  # Child construction here is metadata-only (bandwidth.compute = FALSE
  # in reg.args). Complete the error exchange before leaving the broadcast;
  # workers must return normally to their existing command loop.
  value <- .npRmpi_capture_local_work(.npplregbw_build_plbandwidth(
    xdat = xdat, ydat = ydat, zdat = zdat, bws = bws,
    bandwidth.compute = TRUE, reg.args = reg.args,
    outer.args = outer.args, child.degree = child.degree
  ))
  rank <- as.integer(mpi.comm.rank(1L))
  size <- as.integer(mpi.comm.size(1L))
  failed.rank <- mpi.allreduce(
    if (inherits(value, "npRmpi_local_failure")) rank else size,
    type = 1L, op = "min", comm = 1L
  )
  if (failed.rank < size) {
    shared.failure <- mpi.bcast.Robj(if (rank == failed.rank) value else NULL,
                                    rank = failed.rank, comm = 1L)
    return(if (rank == failed.rank) value else shared.failure)
  }
  value
}

.npplregbw_build_plbandwidth_collective <- function(xdat, ydat, zdat,
                                                    bws, reg.args,
                                                    outer.args,
                                                    child.degree = NULL) {
  # Only preparation is collective here. The following public parent RPC
  # remains the numerical search and result-publication owner.
  if (.npRmpi_autodispatch_active() &&
      .npRmpi_has_active_slave_pool(comm = 1L) &&
      !isTRUE(.npRmpi_autodispatch_called_from_bcast()) &&
      !isTRUE(getOption("npRmpi.local.regression.mode", FALSE))) {
    mc <- substitute(
      get(".npplregbw_build_plbandwidth_bcast_payload",
          envir = asNamespace("npRmpi"), inherits = FALSE)(
        XDAT, YDAT, ZDAT, BWS, REGARGS, OUTERARGS, CHILDDEGREE),
      list(XDAT = xdat, YDAT = ydat, ZDAT = zdat, BWS = bws,
           REGARGS = reg.args, OUTERARGS = outer.args,
           CHILDDEGREE = child.degree)
    )
    value <- .npRmpi_bcast_cmd_expr(mc, comm = 1L, caller.execute = TRUE)
    if (inherits(value, "npRmpi_local_failure"))
      .npRmpi_raise_completed_failure(value)
    return(value)
  }

  .npplregbw_build_plbandwidth(
    xdat = xdat, ydat = ydat, zdat = zdat, bws = bws,
    bandwidth.compute = TRUE, reg.args = reg.args,
    outer.args = outer.args, child.degree = child.degree
  )
}

.npplregbw_run_fixed_degree <- function(xdat,
                                        ydat,
                                        zdat,
                                        bws,
                                        reg.args,
                                        outer.args,
                                        opt.args,
                                        child.degree = NULL) {
  tbw <- .npplregbw_build_plbandwidth_collective(
    xdat = xdat,
    ydat = ydat,
    zdat = zdat,
    bws = bws,
    reg.args = reg.args,
    outer.args = outer.args,
    child.degree = child.degree
  )

  do.call(
    npplregbw.plbandwidth,
    c(list(xdat = xdat, ydat = ydat, zdat = zdat, bws = tbw), opt.args)
  )
}

.npplregbw_run_fixed_degree_bcast_payload <- function(xdat, ydat, zdat, bws, reg.args, outer.args, opt.args, child.degree = NULL) {
  old.messages <- getOption("np.messages")
  rank <- tryCatch(as.integer(mpi.comm.rank(1L)), error = function(e) 0L)

  if (!isTRUE(rank == 0L))
    options(np.messages = FALSE)

  on.exit(options(np.messages = old.messages), add = TRUE)

  .npplregbw_run_fixed_degree(
    xdat = xdat,
    ydat = ydat,
    zdat = zdat,
    bws = bws,
    reg.args = reg.args,
    outer.args = outer.args,
    opt.args = opt.args,
    child.degree = child.degree
  )
}

.npplregbw_child_nomad_call_args <- function(zdat,
                                             response,
                                             bw.start,
                                             reg.args,
                                             opt.args,
                                             degree.search,
                                             nomad.inner.nmulti,
                                             random.seed) {
  kernel.arg.names <- c(
    "basis", "bwmethod", "bwscaling", "bwtype", "ckertype", "ckerorder",
    "ckerbound", "ckerlb", "ckerub", "ukertype", "okertype",
    "scale.factor.search.lower"
  )
  optimizer.arg.names <- c(
    "ftol", "itmax", "nmulti", "nomad.remin", "powell.remin", "small", "tol",
    "scale.factor.search.lower",
    "scale.factor.init.lower", "scale.factor.init.upper", "scale.factor.init",
    "lbd.init", "hbd.init", "dfac.init",
    "scale.init.categorical.sample", "transform.bounds", "nomad.opts"
  )
  child.base.args <- list(
    xdat = zdat,
    ydat = response,
      bandwidth.compute = TRUE,
      regtype = "lp",
      nomad = TRUE,
      search.engine = degree.search$engine,
      degree.select = degree.search$degree.select,
      bernstein.basis = degree.search$bernstein.basis,
      degree.min = degree.search$lower,
      degree.max = degree.search$upper,
      degree.start = degree.search$start.degree,
      degree.restarts = degree.search$restarts,
      degree.max.cycles = degree.search$max.cycles,
      degree.verify = degree.search$verify,
      nomad.nmulti = nomad.inner.nmulti,
      random.seed = random.seed
  )
  if (!all(as.numeric(bw.start) == 0)) {
    child.base.args$bws <- bw.start
  }
  child.args <- c(
    child.base.args,
    reg.args[intersect(names(reg.args), kernel.arg.names)],
    opt.args[intersect(names(opt.args), optimizer.arg.names)]
  )
  child.args[c("degree", "degree.engine")] <- NULL
  child.args <- child.args[!duplicated(names(child.args), fromLast = TRUE)]
  child.args
}

.npplregbw_child_specific_nomad_search <- function(xdat,
                                                   ydat,
                                                   zdat,
                                                   bws,
                                                   reg.args,
                                                   outer.args,
                                                   opt.args,
                                                   degree.search,
                                                   nomad.inner.nmulti = 0L,
                                                   random.seed = 42L,
                                                   yname = deparse(substitute(ydat)),
                                                   source = "explicit",
                                                   reason = NULL) {
  if (isTRUE(degree.search$verify))
    stop("npplreg child-specific NOMAD does not support degree.verify")

  if (is.null(degree.search$degree.select) ||
      identical(degree.search$degree.select, "manual"))
    stop("npplreg child-specific NOMAD requires automatic child degree search")

  xdat <- toFrame(xdat)
  zdat <- toFrame(zdat)
  child.responses <- .npplregbw_child_responses(xdat = xdat, ydat = ydat, yname = yname)
  child.names <- c("yzbw", names(xdat))
  child.labels <- c("E[y|z]", sprintf("E[%s|z]", names(xdat)))
  child.list <- vector("list", length(child.responses))
  names(child.list) <- child.names

  total.start <- proc.time()[3L]
  .np_progress_bandwidth_set_coordinator(
    total_groups = length(child.responses),
    local_total = 1L
  )

  for (i in seq_along(child.responses)) {
    child.context <- sprintf("%s (%d/%d)", child.labels[[i]], i, length(child.responses))
    .np_progress_bandwidth_set_coordinator_group(i, child.context)
    old.context <- .np_progress_runtime$bandwidth_context_label
    .np_progress_bandwidth_set_context(child.context)
    child.list[[i]] <- tryCatch({
      child.args <- .npplregbw_child_nomad_call_args(
        zdat = zdat,
        response = child.responses[[i]]$values,
        bw.start = bws[i, ],
        reg.args = reg.args,
        opt.args = opt.args,
        degree.search = degree.search,
        nomad.inner.nmulti = nomad.inner.nmulti,
        random.seed = random.seed
      )
      if (!any(vapply(child.args, function(value)
        is.language(value) || typeof(value) == "bytecode", logical(1))))
        child.args$ydat <- quote(child.responses[[i]]$values)
      do.call(.npregbw_auxiliary, child.args)
    }, finally = {
      .np_progress_bandwidth_set_context(old.context)
    })
    child.list[[i]]$ynames <- child.responses[[i]]$name
  }

  total.time <- proc.time()[3L] - total.start
  child.fval <- vapply(child.list, function(bwi) {
    if (is.null(bwi$fval) || !length(bwi$fval)) NA_real_ else as.numeric(bwi$fval[1L])
  }, numeric(1L))
  child.baseline.fval <- vapply(child.list, function(bwi) {
    if (is.null(bwi$degree.search$baseline.fval) ||
        !length(bwi$degree.search$baseline.fval)) NA_real_ else as.numeric(bwi$degree.search$baseline.fval[1L])
  }, numeric(1L))
  child.feval <- vapply(child.list, function(bwi) {
    if (is.null(bwi$num.feval) || identical(bwi$num.feval, NA)) 0 else as.numeric(bwi$num.feval[1L])
  }, numeric(1L))
  child.feval.fast <- vapply(child.list, function(bwi) {
    if (is.null(bwi$num.feval.fast) || identical(bwi$num.feval.fast, NA)) 0 else as.numeric(bwi$num.feval.fast[1L])
  }, numeric(1L))
  child.nomad.time <- vapply(child.list, function(bwi) {
    if (is.null(bwi$nomad.time) || !length(bwi$nomad.time)) NA_real_ else as.numeric(bwi$nomad.time[1L])
  }, numeric(1L))
  child.powell.time <- vapply(child.list, function(bwi) {
    if (is.null(bwi$powell.time) || !length(bwi$powell.time)) NA_real_ else as.numeric(bwi$powell.time[1L])
  }, numeric(1L))

  common.degree <- {
    degree.keys <- vapply(child.list, function(bwi) paste(as.integer(bwi$degree), collapse = ","), character(1L))
    length(unique(degree.keys)) <= 1L
  }
  object.degree <- if (isTRUE(common.degree)) {
    as.integer(child.list[[1L]]$degree)
  } else {
    as.integer(child.list[[1L]]$degree)
  }

  plbw.args <- c(
    list(
      bws = .npplregbw_retain_child_training(child.list, xdat, ydat, zdat,
                                           literal.response.call = TRUE),
      nobs = dim(xdat)[1],
      fval = if (all(!is.finite(child.fval))) NA_real_ else sum(child.fval[is.finite(child.fval)]),
      num.feval = sum(child.feval),
      num.feval.fast = sum(child.feval.fast),
      xdati = untangle(xdat),
      ydati = untangle(data.frame(ydat)),
      zdati = untangle(zdat),
      xnames = names(xdat),
      ynames = child.responses[[1L]]$name,
      znames = names(zdat),
      bandwidth.compute = TRUE,
      total.time = total.time
    ),
    utils::modifyList(
      outer.args,
      list(
        regtype = "lp",
        degree = object.degree,
        bernstein.basis = degree.search$bernstein.basis
      )
    )
  )
  tbw <- do.call(plbandwidth, plbw.args)
  tbw$degree.policy <- if (isTRUE(common.degree)) "common-child-degree" else "child-specific"
  tbw$nomad.time <- if (all(!is.finite(child.nomad.time))) NA_real_ else sum(child.nomad.time[is.finite(child.nomad.time)])
  tbw$powell.time <- if (all(!is.finite(child.powell.time))) NA_real_ else sum(child.powell.time[is.finite(child.powell.time)])
  tbw$total.time <- sum(c(tbw$nomad.time, tbw$powell.time), na.rm = TRUE)
  tbw$child.fval <- child.fval
  tbw$child.baseline.fval <- child.baseline.fval
  tbw$child.num.feval <- child.feval
  tbw$child.num.feval.fast <- child.feval.fast
  tbw$child.nomad.time <- child.nomad.time
  tbw$child.powell.time <- child.powell.time

  selected.degrees <- lapply(child.list, function(bwi) as.integer(bwi$degree))
  names(selected.degrees) <- child.names
  baseline.degrees <- lapply(child.list, function(bwi) {
    if (!is.null(bwi$degree.search$baseline.degree)) as.integer(bwi$degree.search$baseline.degree) else integer(0L)
  })
  names(baseline.degrees) <- child.names

  list(
    method = degree.search$engine,
    source = source,
    reason = reason,
    direction = "min",
    verify = FALSE,
    completed = TRUE,
    certified = TRUE,
    interrupted = FALSE,
    baseline = list(
      degree = baseline.degrees,
      objective = if (all(!is.finite(child.baseline.fval))) NA_real_ else sum(child.baseline.fval[is.finite(child.baseline.fval)])
    ),
    best = list(
      degree = selected.degrees,
      objective = as.numeric(tbw$fval[1L]),
      child.fval = child.fval
    ),
    best_payload = tbw,
    nomad.time = tbw$nomad.time,
    powell.time = tbw$powell.time,
    optim.time = tbw$total.time,
    n.unique = NA_integer_,
    n.visits = NA_integer_,
    n.cached = NA_integer_,
    grid.size = NA_integer_,
    best.restart = NA_integer_,
    restart.starts = NULL,
    restart.degree.starts = NULL,
    restart.bandwidth.starts = NULL,
    restart.start.info = NULL,
    restart.results = NULL,
    trace = data.frame(
      child = child.names,
      label = child.labels,
      degree = vapply(selected.degrees, paste, collapse = ",", character(1L)),
      objective = child.fval,
      num.feval = child.feval,
      num.feval.fast = child.feval.fast,
      stringsAsFactors = FALSE
    )
  )
}

.npplregbw_child_responses <- function(xdat, ydat, yname = deparse(substitute(ydat))) {
  yname <- .npplregbw_sanitize_yname(yname)
  xdat <- toFrame(xdat)
  yvec <- as.double(ydat)
  out <- vector("list", ncol(xdat) + 1L)
  out[[1L]] <- list(values = yvec, name = yname)
  if (ncol(xdat) > 0L) {
    for (i in seq_len(ncol(xdat))) {
      out[[i + 1L]] <- list(values = xdat[[i]], name = names(xdat)[i])
    }
  }
  out
}

.npplregbw_child_degree_names <- function(xdat) {
  c("yzbw", names(toFrame(xdat)))
}

.npplregbw_validate_child_degree_entry <- function(value, ncon, child_name) {
  npValidateGlpDegree(
    regtype = "lp",
    degree = value,
    ncon = ncon,
    argname = sprintf("degree for npplreg child '%s'", child_name)
  )
}

.npplregbw_normalize_child_degree <- function(degree,
                                              regtype,
                                              ncon,
                                              child.names,
                                              degree.select) {
  out <- list(
    degree.for.spec = degree,
    child.degree = NULL,
    child.degree.common = TRUE
  )

  if (!identical(regtype, "lp") || is.null(degree))
    return(out)

  degree.select <- match.arg(degree.select, c("manual", "coordinate", "exhaustive"))
  nchild <- length(child.names)

  if (is.list(degree) && !is.data.frame(degree)) {
    if (!identical(degree.select, "manual"))
      stop("child-specific npplreg degree lists are fixed-degree controls; use degree.select='manual'")
    if (length(degree) != nchild)
      stop(sprintf("npplreg degree list must have one entry per child regression (%d expected, got %d)",
                   nchild, length(degree)))
    if (!is.null(names(degree)) && all(nzchar(names(degree)))) {
      missing.names <- setdiff(child.names, names(degree))
      if (length(missing.names))
        stop(sprintf("npplreg degree list is missing child %s",
                     paste(sQuote(missing.names), collapse = ", ")))
      degree <- degree[child.names]
    }
    child.degree <- Map(
      function(value, child_name) .npplregbw_validate_child_degree_entry(value, ncon, child_name),
      degree,
      child.names
    )
  } else if (is.matrix(degree) || is.data.frame(degree)) {
    if (!identical(degree.select, "manual"))
      stop("child-specific npplreg degree matrices are fixed-degree controls; use degree.select='manual'")
    degree.matrix <- as.matrix(degree)
    if (nrow(degree.matrix) != nchild || ncol(degree.matrix) != ncon) {
      stop(sprintf(
        "npplreg degree matrix must have %d rows (yzbw plus x children) and %d columns (continuous z predictors)",
        nchild,
        ncon
      ))
    }
    if (!is.null(rownames(degree.matrix)) && all(nzchar(rownames(degree.matrix)))) {
      missing.names <- setdiff(child.names, rownames(degree.matrix))
      if (length(missing.names))
        stop(sprintf("npplreg degree matrix is missing child row %s",
                     paste(sQuote(missing.names), collapse = ", ")))
      degree.matrix <- degree.matrix[child.names, , drop = FALSE]
    }
    child.degree <- lapply(seq_len(nchild), function(i) {
      .npplregbw_validate_child_degree_entry(degree.matrix[i, ], ncon, child.names[[i]])
    })
    names(child.degree) <- child.names
  } else {
    common.degree <- .npplregbw_validate_child_degree_entry(degree, ncon, "all")
    child.degree <- replicate(nchild, common.degree, simplify = FALSE)
    names(child.degree) <- child.names
  }

  degree.keys <- vapply(child.degree, paste, collapse = ",", character(1L))
  out$degree.for.spec <- child.degree[[1L]]
  out$child.degree <- child.degree
  out$child.degree.common <- length(unique(degree.keys)) <= 1L
  out
}

.npplregbw_degree_search_controls <- function(regtype,
                                              regtype.named,
                                              bandwidth.compute,
                                              ncon,
                                              nobs,
                                              basis,
                                              degree.select,
                                              search.engine,
                                              degree.min,
                                              degree.max,
                                              degree.start,
                                              degree.restarts,
                                              degree.max.cycles,
                                              degree.verify,
                                              bernstein.basis,
                                              bernstein.named,
                                              nomad.source = "explicit",
                                              nomad.auto.filled = character()) {
  degree.select <- match.arg(degree.select, c("manual", "coordinate", "exhaustive"))
  if (identical(degree.select, "manual"))
    return(NULL)
  resolved <- .np_degree_resolve_auto_engine(
    search.engine = search.engine,
    degree.select = degree.select,
    ncon = ncon,
    source = nomad.source,
    auto.filled = nomad.auto.filled
  )
  search.engine <- .np_degree_search_engine_controls(resolved$search.engine)
  degree.select <- resolved$degree.select

  regtype.requested <- if (isTRUE(regtype.named)) match.arg(regtype, c("lc", "ll", "lp")) else "lc"
  if (!identical(regtype.requested, "lp"))
    stop("automatic degree search currently requires regtype='lp'")
  if (!isTRUE(bandwidth.compute))
    stop("automatic degree search requires bandwidth.compute=TRUE")
  if (ncon < 1L)
    stop("automatic degree search requires at least one continuous smoothing predictor")

  bern.auto <- if (isTRUE(bernstein.named)) bernstein.basis else TRUE
  bern.auto <- npValidateGlpBernstein(regtype = "lp", bernstein.basis = bern.auto)

  bounds <- .np_degree_normalize_bounds(
    ncon = ncon,
    degree.min = degree.min,
    degree.max = degree.max,
    default.max = 3L
  )

  baseline.degree <- rep.int(0L, ncon)
  default.start.degree <- if (identical(search.engine, "cell")) {
    baseline.degree
  } else {
    rep.int(1L, ncon)
  }
  start.degree <- if (is.null(degree.start)) {
    pmax(bounds$lower, pmin(bounds$upper, default.start.degree))
  } else {
    start.raw <- npValidateGlpDegree(regtype = "lp", degree = degree.start, ncon = ncon, argname = "degree.start")
    out.of.range <- vapply(seq_len(ncon), function(j) !(start.raw[j] %in% bounds$candidates[[j]]), logical(1))
    if (any(out.of.range))
      stop("degree.start must lie within the searched degree candidates for every continuous smoothing predictor")
    start.raw
  }

  list(
    method = if (identical(search.engine, "cell")) degree.select else search.engine,
    engine = search.engine,
    degree.select = degree.select,
    candidates = bounds$candidates,
    lower = bounds$lower,
    upper = bounds$upper,
    grid.size = bounds$grid.size,
    singleton = bounds$singleton,
    fixed.degree = bounds$fixed.degree,
    baseline.degree = baseline.degree,
    start.degree = start.degree,
    start.user = !is.null(degree.start),
    basis = if (missing(basis) || is.null(basis)) "glp" else as.character(basis[1L]),
    nobs = as.integer(nobs[1L]),
    restarts = npValidateNonNegativeInteger(degree.restarts, "degree.restarts"),
    max.cycles = npValidatePositiveInteger(degree.max.cycles, "degree.max.cycles"),
    verify = npValidateScalarLogical(degree.verify, "degree.verify"),
    bernstein.basis = bern.auto,
    source = resolved$source,
    reason = resolved$reason
  )
}

.npplregbw_attach_degree_search <- function(bws, search_result) {
  metadata <- .np_degree_search_metadata(search_result, default_direction = "min")

  if (!is.null(search_result$nomad.time))
    bws$nomad.time <- as.numeric(search_result$nomad.time[1L])
  if (!is.null(search_result$powell.time))
    bws$powell.time <- as.numeric(search_result$powell.time[1L])
  if (!is.null(search_result$optim.time) && is.finite(search_result$optim.time))
    bws$total.time <- as.numeric(search_result$optim.time[1L])
  if (is.null(bws$timing.profile) && is.list(search_result$best$timing.profile))
    bws$timing.profile <- search_result$best$timing.profile
  bws <- .np_attach_nomad_restart_summary(bws, search_result)
  bws$degree.search <- metadata
  bws
}

npplregbw.default =
  function(xdat = stop("invoked without data `xdat'"),
           ydat = stop("invoked without data `ydat'"),
           zdat = stop("invoked without data `zdat'"),
           bandwidth.compute = TRUE,
           bws,
           degree = NULL,
           degree.select = c("manual", "coordinate", "exhaustive"),
           search.engine = c("nomad+powell", "cell", "nomad"),
           nomad = FALSE,
           nomad.nmulti = 0L,
           degree.min = NULL,
           degree.max = NULL,
           degree.start = NULL,
           degree.restarts = 0L,
           degree.max.cycles = 20L,
           degree.verify = FALSE,
           scale.factor.search.lower = NULL,
           ftol, itmax, nmulti, nomad.remin, powell.remin, small, tol,
           ...){
    bw.labels <- list()
  .np_reject_native_data(substitute(list(...))[-1L])
  .np_reject_native_frame_args(substitute(list(...))[-1L])

    bandwidth.compute <- npValidateScalarLogical(bandwidth.compute, "bandwidth.compute")
    .npRmpi_require_active_slave_pool(where = "npplregbw()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }

    ## maintain x names and 'toFrame'
    bw.labels$x <- .np_bw_vector_label(xdat, substitute(xdat), parent.frame())
    xdat <- toFrame(xdat)

    ## maintain z names and 'toFrame'
    bw.labels$z <- .np_bw_vector_label(zdat, substitute(zdat), parent.frame())
    zdat <- toFrame(zdat)
    .np_require_numeric_response(ydat, "npplregbw", "ydat")

    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    npRejectUnsupportedBwsolver(dots, "npplregbw")
    dot.names <- names(dots)
    mc <- match.call(expand.dots = FALSE)
    mc.names <- names(mc)
    nomad.shortcut <- .np_prepare_nomad_shortcut(
      nomad = nomad,
      call_names = unique(c(mc.names, dot.names)),
      preset = list(
        regtype = "lp",
        search.engine = "nomad+powell",
        degree.select = "coordinate",
        bernstein.basis = TRUE,
        degree.min = 0L,
        degree.max = 10L,
        degree.verify = FALSE,
        bwtype = "fixed"
      ),
      values = list(
        regtype = if ("regtype" %in% dot.names) dots$regtype else NULL,
        search.engine = if ("search.engine" %in% mc.names) search.engine else NULL,
        degree.select = if ("degree.select" %in% mc.names) degree.select else NULL,
        bernstein.basis = if ("bernstein.basis" %in% dot.names) dots$bernstein.basis else NULL,
        degree.min = if ("degree.min" %in% mc.names) degree.min else NULL,
        degree.max = if ("degree.max" %in% mc.names) degree.max else NULL,
        degree.verify = if ("degree.verify" %in% mc.names) degree.verify else NULL,
        bwtype = if ("bwtype" %in% dot.names) dots$bwtype else NULL,
        degree = if (!missing(degree)) degree else NULL
      ),
      where = "npplregbw"
    )

    if (isTRUE(nomad.shortcut$enabled)) {
      if (!missing(degree))
        stop("nomad=TRUE does not support an explicit degree; remove degree or set nomad=FALSE")
      if ("regtype" %in% dot.names &&
          !identical(as.character(match.arg(nomad.shortcut$values$regtype, c("lc", "ll", "lp")))[1L], "lp"))
        stop("nomad=TRUE requires regtype='lp'")
      if ("bwtype" %in% dot.names &&
          !(as.character(match.arg(nomad.shortcut$values$bwtype, c("fixed", "generalized_nn", "adaptive_nn")))[1L] %in%
              c("fixed", "generalized_nn", "adaptive_nn")))
        stop("nomad=TRUE requires bwtype='fixed', 'generalized_nn', or 'adaptive_nn'")
      if ("degree.select" %in% mc.names &&
          identical(as.character(match.arg(nomad.shortcut$values$degree.select, c("manual", "coordinate", "exhaustive")))[1L], "manual"))
        stop("nomad=TRUE requires automatic degree search; use degree.select='coordinate' or 'exhaustive'")
      if (!identical(nomad.shortcut$metadata$source, "auto") &&
          "search.engine" %in% mc.names &&
          !(as.character(match.arg(nomad.shortcut$values$search.engine, c("nomad+powell", "cell", "nomad")))[1L] %in%
              c("nomad", "nomad+powell")))
        stop("nomad=TRUE requires search.engine='nomad' or 'nomad+powell'")
      if ("degree.verify" %in% mc.names &&
          isTRUE(npValidateScalarLogical(nomad.shortcut$values$degree.verify, "degree.verify")))
        stop("nomad=TRUE currently requires degree.verify=FALSE")
    }

    regtype.arg <- if (!is.null(nomad.shortcut$values$regtype)) nomad.shortcut$values$regtype else "lc"
    basis.arg <- if ("basis" %in% dot.names) dots$basis else "glp"
    degree.arg <- if (!missing(degree)) degree else NULL
    bernstein.arg <- if (!is.null(nomad.shortcut$values$bernstein.basis)) nomad.shortcut$values$bernstein.basis else FALSE
    ncon.z <- sum(untangle(zdat)$icon)
    child.degree.setup <- .npplregbw_normalize_child_degree(
      degree = degree.arg,
      regtype = regtype.arg,
      ncon = ncon.z,
      child.names = .npplregbw_child_degree_names(xdat),
      degree.select = if (!is.null(nomad.shortcut$values$degree.select)) nomad.shortcut$values$degree.select else "manual"
    )
    degree.for.spec <- child.degree.setup$degree.for.spec

    spec.mc.names <- dot.names
    if (!missing(degree))
      spec.mc.names <- c(spec.mc.names, "degree")
    if (isTRUE(nomad.shortcut$enabled))
      spec.mc.names <- unique(c(spec.mc.names, "regtype", "bernstein.basis"))
    degree.select.value <- if (!is.null(nomad.shortcut$values$degree.select)) nomad.shortcut$values$degree.select else "manual"
    degree.setup <- npSetupGlpDegree(
      regtype = regtype.arg,
      degree = degree.for.spec,
      ncon = ncon.z,
      degree.select = degree.select.value
    )
    scale.factor.search.lower <- npResolveScaleFactorLowerBound(scale.factor.search.lower)

    spec <- npResolveCanonicalConditionalRegSpec(
      mc.names = spec.mc.names,
      regtype = regtype.arg,
      basis = basis.arg,
      degree = degree.setup,
      bernstein.basis = bernstein.arg,
      ncon = ncon.z,
      where = "npplregbw"
    )

    random.seed.value <- .np_degree_extract_random_seed(dots)
    degree.search <- .npplregbw_degree_search_controls(
      regtype = regtype.arg,
      regtype.named = isTRUE(nomad.shortcut$enabled) || ("regtype" %in% dot.names),
      bandwidth.compute = bandwidth.compute,
      ncon = ncon.z,
      nobs = NROW(zdat),
      basis = spec$basis.engine,
      degree.select = degree.select.value,
      search.engine = if (!is.null(nomad.shortcut$values$search.engine)) nomad.shortcut$values$search.engine else "nomad+powell",
      degree.min = nomad.shortcut$values$degree.min,
      degree.max = nomad.shortcut$values$degree.max,
      degree.start = if ("degree.start" %in% mc.names) degree.start else NULL,
      degree.restarts = if ("degree.restarts" %in% mc.names) degree.restarts else 0L,
      degree.max.cycles = if ("degree.max.cycles" %in% mc.names) degree.max.cycles else 20L,
      degree.verify = if (!is.null(nomad.shortcut$values$degree.verify)) nomad.shortcut$values$degree.verify else FALSE,
      bernstein.basis = bernstein.arg,
      bernstein.named = isTRUE(nomad.shortcut$enabled) || ("bernstein.basis" %in% dot.names),
      nomad.source = nomad.shortcut$metadata$source,
      nomad.auto.filled = nomad.shortcut$metadata$auto.filled
    )
    nomad.inner <- .np_nomad_validate_inner_multistart(
      call_names = mc.names,
      dot.args = dots,
      nomad.nmulti = nomad.nmulti,
      regtype = regtype.arg,
      automatic.degree.search = !is.null(degree.search),
      search.engine = if (is.null(degree.search)) "" else degree.search$engine
    )
    nomad.inner.named <- nomad.inner$named
    nomad.inner.nmulti <- nomad.inner$nmulti
    if (.npRmpi_autodispatch_active() &&
        is.null(degree.search) &&
        !isTRUE(.npRmpi_autodispatch_called_from_bcast()))
      return(.npRmpi_autodispatch_call(.np_omit_missing_na_call(match.call(), environment()), parent.frame(), owner.name = "npplregbw.default"))

    reg.args <- list(
      regtype = spec$regtype.engine,
      basis = spec$basis.engine,
      degree = spec$degree.engine,
      bernstein.basis = spec$bernstein.basis.engine,
      bandwidth.compute = FALSE,
      scale.factor.search.lower = scale.factor.search.lower
    )
    if (!is.null(degree.search))
      reg.args$bernstein.basis <- degree.search$bernstein.basis
    kernel.arg.names <- intersect(
      c("bwmethod", "bwscaling", "bwtype", "ckertype", "ckerorder",
        "ckerbound", "ckerlb", "ckerub", "ukertype", "okertype"),
      dot.names
    )
    if (length(kernel.arg.names))
      reg.args[kernel.arg.names] <- dots[kernel.arg.names]
    outer.args <- reg.args[setdiff(names(reg.args), "bandwidth.compute")]
    outer.args$regtype <- spec$regtype
    outer.args$basis <- spec$basis
    outer.args$degree <- spec$degree
    outer.args$bernstein.basis <- spec$bernstein.basis
    outer.args$scale.factor.search.lower <- scale.factor.search.lower

    opt.args <- list()
    margs <- c("regtype", "basis", "degree", "bernstein.basis",
               "bwmethod", "bwscaling", "bwtype", "ckertype", "ckerorder",
               "ckerbound", "ckerlb", "ckerub", "ukertype", "okertype",
               "scale.factor.search.lower",
               "scale.factor.init.lower", "scale.factor.init.upper", "scale.factor.init",
               "lbd.init", "hbd.init", "dfac.init",
               "scale.init.categorical.sample", "transform.bounds", "nomad.opts",
               "ftol", "itmax", "nmulti", "nomad.remin", "powell.remin", "small", "tol")
    m <- match(margs, mc.names, nomatch = 0)
    any.m <- any(m != 0)

    if (bandwidth.compute) {
      if (!missing(nmulti)) nmulti <- npValidateNmulti(nmulti)
      if (!missing(powell.remin)) powell.remin <- npValidateScalarLogical(powell.remin, "powell.remin")
      if (!missing(nomad.remin)) nomad.remin <- npValidateScalarLogical(nomad.remin, "nomad.remin")
      if (!missing(itmax)) itmax <- npValidatePositiveInteger(itmax, "itmax")
      if (!missing(ftol)) ftol <- npValidatePositiveFiniteNumeric(ftol, "ftol")
      if (!missing(tol)) tol <- npValidatePositiveFiniteNumeric(tol, "tol")
      if (!missing(small)) small <- npValidatePositiveFiniteNumeric(small, "small")
      if (any.m) {
        nms <- mc.names[m]
        opt.args[nms] <- mget(nms, envir = environment(), inherits = FALSE)
      }
      dotted.opt.names <- intersect(
        c("scale.factor.init.lower", "scale.factor.init.upper",
          "scale.factor.init", "lbd.init", "hbd.init", "dfac.init",
          "scale.init.categorical.sample", "transform.bounds", "nomad.opts"),
        dot.names
      )
      if (length(dotted.opt.names)) {
        opt.args[dotted.opt.names] <- dots[dotted.opt.names]
      }
      opt.args$scale.factor.search.lower <- scale.factor.search.lower

      if (!is.null(degree.search)) {
        # Keep search setup, degree admission and all child fits on one sample.
        train.df <- data.frame(xdat, ydat, zdat)
        rows.omit <- attr(na.omit(train.df), "na.action")
        keep.rows <- rep_len(TRUE, NROW(xdat))
        if (length(rows.omit)) keep.rows[as.integer(rows.omit)] <- FALSE
        if (!any(keep.rows)) stop("Data has no rows without NAs")
        search.xdat <- .np_data_rows(xdat, keep.rows)
        search.ydat <- .np_data_rows(ydat, keep.rows, frame = FALSE)
        search.zdat <- .np_data_rows(zdat, keep.rows)
        degree.search$nobs <- sum(keep.rows)

        eval_fun <- function(degree.vec) {
          cell.reg.args <- reg.args
          cell.reg.args$regtype <- "lp"
          cell.reg.args$degree <- as.integer(degree.vec)
          cell.reg.args$bernstein.basis <- degree.search$bernstein.basis
          cell.outer.args <- outer.args
          cell.outer.args$regtype <- "lp"
          cell.outer.args$degree <- as.integer(degree.vec)
          cell.outer.args$bernstein.basis <- degree.search$bernstein.basis
          cell.bws <- .npplregbw_run_fixed_degree(
            xdat = search.xdat,
            ydat = search.ydat,
            zdat = search.zdat,
            bws = bws,
            reg.args = cell.reg.args,
            outer.args = cell.outer.args,
            opt.args = opt.args
          )
          list(
            objective = as.numeric(cell.bws$fval[1L]),
            payload = cell.bws,
            num.feval = if (!is.null(cell.bws$num.feval)) as.numeric(cell.bws$num.feval[1L]) else NA_real_,
            nn.cache = cell.bws$nn.cache
          )
        }

        if (isTRUE(degree.search$singleton)) {
          search.result <- .np_degree_singleton_search_result(
            degree.search = degree.search,
            eval_result = eval_fun(degree.search$fixed.degree),
            direction = "min",
            objective_name = "fval"
          )
        } else if (identical(degree.search$engine, "cell")) {
          search.result <- .np_degree_search(
            method = degree.search$method,
            candidates = degree.search$candidates,
            baseline_degree = degree.search$baseline.degree,
            start_degree = degree.search$start.degree,
            restarts = degree.search$restarts,
            max_cycles = degree.search$max.cycles,
            verify = degree.search$verify,
            eval_fun = eval_fun,
            direction = "min",
            trace_level = "full",
            objective_name = "fval",
            source = degree.search$source,
            reason = degree.search$reason
          )
        } else {
          search.result <- .npplregbw_child_specific_nomad_search(
            xdat = search.xdat,
            ydat = search.ydat,
            zdat = search.zdat,
            bws = bws,
            reg.args = reg.args,
            outer.args = outer.args,
            opt.args = opt.args,
            degree.search = degree.search,
            nomad.inner.nmulti = nomad.inner.nmulti,
            random.seed = random.seed.value,
            yname = deparse(substitute(ydat)),
            source = degree.search$source,
            reason = degree.search$reason
          )
      }
        tbw <- .npplregbw_attach_degree_search(
          bws = search.result$best_payload,
          search_result = search.result
        )
        tbw$rows.omit <- if (length(rows.omit)) rows.omit else NA
        tbw$nobs.omit <- length(rows.omit)
        mc <- match.call(expand.dots = FALSE)
        environment(mc) <- parent.frame()
        tbw$call <- .np_public_replay_call(mc, "npplregbw")
        tbw <- .np_attach_nomad_shortcut(tbw, nomad.shortcut$metadata)
        return(.np_bw_finish_names(.np_bws_retain_native_training(tbw, xdat = xdat, ydat = ydat, zdat = zdat), bw.labels))
      }
    }

    stored.data <- NULL
    if (!bandwidth.compute) {
      .np_require_paired_rows(xdat, ydat, "xdat", "ydat")
      .np_require_paired_rows(xdat, zdat, "xdat", "zdat")
      stored.data <- list(xdat = xdat, ydat = ydat, zdat = zdat)
      keep <- complete.cases(xdat, ydat, zdat)
      if (!any(keep)) stop("Data has no rows without NAs")
      xdat <- .np_data_rows(xdat, keep)
      ydat <- .np_data_rows(ydat, keep, frame = FALSE)
      zdat <- .np_data_rows(zdat, keep)
    }
    tbw <- .npplregbw_build_plbandwidth(
      xdat = xdat,
      ydat = ydat,
      zdat = zdat,
      bws = bws,
      bandwidth.compute = bandwidth.compute,
      reg.args = reg.args,
      outer.args = outer.args,
      child.degree = child.degree.setup$child.degree
    )

    if (bandwidth.compute) {
      tbw <- .np_progress_select_bandwidth_enhanced(
        "Selecting partially linear regression bandwidth",
        do.call(npplregbw.plbandwidth, c(list(xdat = xdat, ydat = ydat, zdat = zdat, bws = tbw), opt.args))
      )
    }

    mc <- match.call(expand.dots = FALSE)
    environment(mc) <- parent.frame()
    tbw$call <- .np_public_replay_call(mc, "npplregbw")
    tbw <- .np_attach_nomad_shortcut(tbw, nomad.shortcut$metadata)

    if (!is.null(stored.data)) {
      tbw$rows.omit <- if (all(keep)) NA else which(!keep)
      tbw$nobs.omit <- sum(!keep)
      xdat <- stored.data$xdat
      ydat <- stored.data$ydat
      zdat <- stored.data$zdat
    }
    return(.np_bw_finish_names(.np_bws_retain_native_training(tbw, xdat = xdat, ydat = ydat, zdat = zdat), bw.labels))
  }
