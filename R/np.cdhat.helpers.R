.npcdhat_physical_bandwidth <- function(bws, role) {
  .np_physical_bandwidth(bws, role)
}

.npcdhat_make_xbw <- function(bws, txdat) {
  spec <- npConditionalRegEngineSpec(
    bws,
    where = "conditional hat"
  )

  # Keep the canonical metadata builder and finalizer, without re-entering the
  # public search/argument/progress setup for every conditional bootstrap fit.
  # Rebuild from this draw's actual X data; NN geometry is not cached or frozen.
  ydat <- rep.int(0.0, nrow(txdat))
  reg.args <- list(
    regtype = spec$reg.engine,
    basis = spec$basis.engine,
    degree = spec$degree.engine,
    bernstein.basis = spec$bernstein.engine,
    bwtype = bws$type,
    ckertype = bws$cxkertype,
    ckerorder = bws$cxkerorder,
    ckerbound = bws$cxkerbound,
    ckerlb = bws$cxkerlb,
    ckerub = bws$cxkerub,
    ukertype = bws$uxkertype,
    okertype = bws$oxkertype
  )

  xbw <- .npregbw_build_rbandwidth(
    xdat = txdat, ydat = ydat, bws = .npcdhat_physical_bandwidth(bws, "x"),
    bandwidth.compute = FALSE, reg.args = reg.args, yname = "ydat"
  )
  npregbw.rbandwidth(
    xdat = txdat, ydat = ydat, bws = xbw, bandwidth.compute = FALSE
  )
}

.npcdhat_retained_kbandwidth <- function(ckertype, ...) {
  # The supplied order is retained metadata, not a fresh explicit request.
  withCallingHandlers(kbandwidth.numeric(ckertype = ckertype, ...),
    warning = function(w) {
      if (identical(ckertype, "uniform") &&
          identical(conditionMessage(w), unname(.np_io_prefix_text(
            "ignoring kernel order specified with uniform kernel type"))))
        invokeRestart("muffleWarning")
    })
}

.npcdhat_make_xkbw <- function(bws, txdat) {
  .npcdhat_retained_kbandwidth(
    bw = .npcdhat_physical_bandwidth(bws, "x"),
    bwscaling = FALSE,
    bwtype = bws$type,
    ckertype = bws$cxkertype,
    ckerorder = bws$cxkerorder,
    ckerbound = bws$cxkerbound,
    ckerlb = bws$cxkerlb,
    ckerub = bws$cxkerub,
    ukertype = bws$uxkertype,
    okertype = .np_density_okertype(bws$oxkertype),
    nobs = nrow(txdat),
    xdati = untangle(txdat),
    ydati = NULL,
    xnames = names(txdat),
    ynames = NULL
  )
}

.npcdhat_make_ybw <- function(bws, tydat) {
  .npcdhat_retained_kbandwidth(
    bw = .npcdhat_physical_bandwidth(bws, "y"),
    bwscaling = FALSE,
    bwtype = bws$type,
    ckertype = bws$cykertype,
    ckerorder = bws$cykerorder,
    ckerbound = bws$cykerbound,
    ckerlb = bws$cykerlb,
    ckerub = bws$cykerub,
    ukertype = bws$uykertype,
    okertype = .np_density_okertype(bws$oykertype),
    nobs = nrow(tydat),
    xdati = untangle(tydat),
    ydati = NULL,
    xnames = names(tydat),
    ynames = NULL
  )
}

.npcdhat_resolve_x_s <- function(bws, txdat, s = NULL, deriv = NULL, where = "npcdhat") {
  if (is.null(s) && is.null(deriv))
    return(NULL)

  txdat <- toFrame(txdat)
  ncon <- sum(bws$ixcon)
  con.names <- names(txdat)[bws$ixcon]
  .npreghat_resolve_s(s = s, deriv = deriv, ncon = ncon, con.names = con.names)
}

.npcdhat_has_x_derivative <- function(s) {
  length(s) > 0L && any(s > 0L)
}

.npcdhat_validate_lp_x_s <- function(degree, s, ncon, where = "npcdhat") {
  if (!.npcdhat_has_x_derivative(s))
    return(invisible(NULL))

  degree <- as.integer(degree)
  s <- as.integer(s)
  ncon <- as.integer(ncon)
  if (length(degree) != ncon || length(s) != ncon) {
    stop(sprintf("%s received incoherent local-polynomial derivative metadata", where),
         call. = FALSE)
  }

  first.derivative.request <- (sum(s) == 1L) && all(s %in% c(0L, 1L))
  lp.degree0.lc.derivative.route <- first.derivative.request &&
    npGlpDegree0FirstDerivativeLcOk(
      regtype.engine = "lp",
      degree.engine = degree,
      gradient.order = rep.int(1L, ncon),
      ncon = ncon
    )

  if (any(s > degree) && !lp.degree0.lc.derivative.route) {
    stop(sprintf("%s requested derivative order in 's' exceeds local polynomial degree", where),
         call. = FALSE)
  }

  invisible(NULL)
}

.npcdhat_use_adaptive_ratio <- function(bws, x.s = NULL) {
  spec <- npConditionalRegEngineSpec(
    bws,
    where = "conditional hat adaptive ratio"
  )
  identical(bws$type, "adaptive_nn") &&
    !.npcdhat_has_x_derivative(x.s) &&
    (identical(spec$reg.engine, "lc") ||
       all(spec$degree.engine == 0L))
}

.npcdhat_make_xhat_matrix <- function(bws,
                                      txdat,
                                      exdat,
                                      s = NULL,
                                      train.is.eval = FALSE,
                                      return.norm = FALSE,
                                      allow.empty.rows = FALSE) {
  train.is.eval <- npValidateScalarLogical(train.is.eval, "train.is.eval")
  if (train.is.eval && nrow(exdat) != nrow(txdat))
    stop("conditional X hat received inconsistent training-identity rows")
  eval.arg <- if (train.is.eval) NULL else exdat
  xbw <- .npcdhat_make_xbw(bws = bws, txdat = txdat)
  spec <- npConditionalRegEngineSpec(
    xbw,
    where = "conditional hat regression bandwidth",
    ncon.field = "ncon"
  )
  regtype <- spec$reg.engine
  basis <- spec$basis.engine
  degree <- spec$degree.engine
  bernstein <- spec$bernstein.engine

  if (npIsCanonicalLp0(
        regtype.engine = regtype,
        degree.engine = degree,
        ncon = xbw$ncon
      )) {
    if (.npcdhat_has_x_derivative(s)) {
      if (!identical(xbw[["ckertype", exact = TRUE]], "beta")) {
        return(.npreghat_exact_lp_matrix_from_regression_core(
          bws = xbw,
          txdat = txdat,
          exdat = eval.arg,
          s = s,
          basis = basis,
          degree = degree,
          bernstein.basis = bernstein
        ))
      }
      return(.npreghat_exact_lc_derivative_matrix_from_npksum_chunked(
        bws = xbw,
        txdat = txdat,
        exdat = eval.arg,
        s = s
      ))
    }

    return(.npreghat_exact_lc_matrix_from_kernel_weights(
      bws = xbw,
      txdat = txdat,
      exdat = eval.arg,
      allow.empty.rows = allow.empty.rows
    ))
  }

  if (identical(regtype, "lp")) {
    .npcdhat_validate_lp_x_s(
      degree = degree,
      s = s,
      ncon = xbw$ncon,
      where = "npcdhat"
    )

    if (identical(xbw$type, "generalized_nn") &&
        any(degree > 1L) && train.is.eval) {
      return(.npreghat_exact_matrix_from_core(
        bws = xbw,
        txdat = txdat,
        exdat = NULL,
        s = s,
        allow.empty.rows = allow.empty.rows
      ))
    }

    if (identical(xbw$type, "generalized_nn") && any(degree > 1L)) {
      H <- matrix(NA_real_, nrow = nrow(exdat), ncol = nrow(txdat))
      empty.rows <- NULL
      for (i in seq_len(nrow(exdat))) {
        row <- .npreghat_exact_matrix_from_core(
          bws = xbw,
          txdat = txdat,
          exdat = exdat[i, , drop = FALSE],
          s = s,
          allow.empty.rows = allow.empty.rows
        )
        H[i, ] <- row[1L, ]
        flags <- attr(row, ".np.empty.rows", exact = TRUE)
        if (!is.null(flags)) {
          if (is.null(empty.rows)) empty.rows <- integer(nrow(exdat))
          empty.rows[i] <- flags[1L]
        }
      }
      if (!is.null(empty.rows)) attr(H, ".np.empty.rows") <- empty.rows
      return(H)
    }

    return(.npreghat_exact_lp_matrix_from_kernel_weights(
      bws = xbw,
      txdat = txdat,
      exdat = eval.arg,
      s = s,
      basis = basis,
      degree = degree,
      bernstein.basis = bernstein,
      return.norm = return.norm,
      allow.empty.rows = allow.empty.rows
    ))
  }

  .npreghat_exact_matrix_from_core(
    bws = xbw,
    txdat = txdat,
    exdat = eval.arg,
    s = s,
    allow.empty.rows = allow.empty.rows
  )
}

.npRmpi_hat_operator_row_tasks <- function(neval, workers) {
  neval <- as.integer(neval)
  workers <- as.integer(workers)
  if (is.na(neval) || neval < 1L || is.na(workers) || workers < 1L)
    return(NULL)

  n.tasks <- min(neval, workers + 1L)
  if (n.tasks < 2L)
    return(NULL)

  base <- neval %/% n.tasks
  extra <- neval %% n.tasks
  sizes <- rep.int(base, n.tasks)
  if (extra > 0L)
    sizes[seq_len(extra)] <- sizes[seq_len(extra)] + 1L

  starts <- cumsum(c(1L, sizes[-length(sizes)]))
  lapply(seq_along(sizes), function(i) {
    rows <- seq.int(starts[[i]], length.out = sizes[[i]])
    list(rows = as.integer(rows), bsz = as.integer(length(rows)))
  })
}

.npRmpi_hat_operator_row_fanout <- function(fun.name,
                                            bws,
                                            tdat,
                                            edat,
                                            y = NULL,
                                            output = c("matrix", "apply"),
                                            target.dist = NULL,
                                            what = fun.name,
                                            comm = 1L, s = 0L) {
  output <- match.arg(output)

  if (!fun.name %in% c("npudisthat", "npudenshat")
      || (!identical(output, "apply") && !(fun.name == "npudenshat" && s > 0L)))
    return(NULL)

  if (!isTRUE(getOption("npRmpi.hat.operator.fanout", TRUE)) ||
      !isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) ||
      isTRUE(getOption("npRmpi.autodispatch.context", FALSE)) ||
      isTRUE(getOption("npRmpi.autodispatch.disable", FALSE)) ||
      isTRUE(.npRmpi_autodispatch_called_from_bcast()))
    return(NULL)

  rank <- tryCatch(as.integer(mpi.comm.rank(comm = comm)), error = function(e) NA_integer_)
  if (is.na(rank) || rank != 0L)
    return(NULL)

  workers <- tryCatch(.npRmpi_bootstrap_worker_count(comm = comm), error = function(e) 0L)
  if (is.na(workers) || workers < 1L)
    return(NULL)

  neval <- nrow(edat)
  if (identical(fun.name, "npudisthat") &&
      (is.null(target.dist) || length(target.dist) != neval))
    return(NULL)

  work.size <- as.double(nrow(tdat)) * as.double(neval) *
    if (identical(output, "matrix") || is.null(y)) 1.0 else as.double(ncol(as.matrix(y)))
  min.work <- suppressWarnings(as.numeric(getOption("npRmpi.hat.operator.fanout.min.work", 2e7))[1L])
  if (!is.finite(min.work) || is.na(min.work) || min.work < 0)
    min.work <- 2e7
  if (work.size < min.work)
    return(NULL)

  tasks <- .npRmpi_hat_operator_row_tasks(neval = neval, workers = workers)
  if (!length(tasks) || length(tasks) < 2L)
    return(NULL)

  ncol.out <- if (identical(output, "apply")) {
    if (is.null(y))
      return(NULL)
    ncol(as.matrix(y))
  } else {
    nrow(tdat)
  }

  worker <- function(task) {
    old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
    old.ctx <- getOption("npRmpi.autodispatch.context", FALSE)
    options(npRmpi.autodispatch.disable = TRUE)
    options(npRmpi.autodispatch.context = TRUE)
    on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
    on.exit(options(npRmpi.autodispatch.context = old.ctx), add = TRUE)

    rows <- as.integer(task$rows)
    out <- if (identical(fun.name, "npudisthat")) {
      .np_udisthat_local_chunk(
        bws = bws,
        tdat = tdat,
        edat = edat[rows, , drop = FALSE],
        y = y,
        output = output,
        target.dist = target.dist[rows],
        n.train = nrow(tdat)
      )
    } else {
      .np_udenshat_local_chunk(
        bws = bws, s = s,
        tdat = tdat,
        edat = edat[rows, , drop = FALSE],
        y = if (identical(output, "apply")) y else NULL,
        output = output,
        n.train = nrow(tdat)
      )
    }
    out <- as.matrix(out)
    if (!identical(dim(out), c(length(rows), as.integer(ncol.out))))
      out <- matrix(as.numeric(out), nrow = length(rows), ncol = as.integer(ncol.out))
    out
  }

  .npRmpi_bootstrap_run_fanout(
    progress.unit = "row",
    tasks = tasks,
    worker = worker,
    ncol.out = ncol.out,
    what = what,
    progress.label = sprintf("%s evaluation rows", what),
    profile.where = what,
    comm = comm,
    prefer.local.single_worker = FALSE,
    master_local_chunk = TRUE,
    required.bindings = c(if (identical(output, "apply")) list(y = y), list(
      fun.name = fun.name, s = s,
      bws = bws,
      tdat = tdat,
      edat = edat,
      output = output,
      target.dist = if (is.null(target.dist)) NA_real_ else target.dist,
      ncol.out = ncol.out,
      .np_udisthat_local_chunk = .np_udisthat_local_chunk,
      .np_udenshat_local_chunk = .np_udenshat_local_chunk
    ))
  )
}

# External hat rows only. Keep the validation, normalization, and
# identities of all training rows with the original operator.
.np_hat_query <- function(bws, training, evaluation, train.is.eval) {
  if (train.is.eval || !is.data.frame(evaluation) ||
      !identical(bws[["ckerbound"]], "none") ||
      identical(bws[["ckertype"]], "beta") ||
      !.np_profile_query_type(bws[["type"]], FALSE)) return(NULL)
  n <- nrow(evaluation)
  .np_profile_query(n, bws[["ncon"]], evaluation,
                    eligible = n >= 16L && as.double(nrow(training))*n <= 4194304)
}

.np_direct_operator_matrix <- function(kbw,
                                       txdat,
                                       exdat,
                                       operator,
                                       where,
                                       train.is.eval = FALSE) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  train.is.eval <- npValidateScalarLogical(train.is.eval, "train.is.eval")
  if (train.is.eval && nrow(exdat) != nrow(txdat))
    stop(sprintf("%s received inconsistent training-identity rows", where))
  op.info <- .np_operator_kernel_weight_scale(
    bws = kbw,
    operator = operator,
    nvars = ncol(txdat),
    where = where
  )
  query <- .np_hat_query(op.info$bws, txdat, exdat, train.is.eval)
  if (!is.null(query)) exdat <- .np_data_rows(exdat, query$first)
  kw <- .np_kernel_weights_direct(
    bws = op.info$bws,
    txdat = txdat,
    exdat = if (train.is.eval) NULL else exdat,
    bandwidth.divide = op.info$bandwidth.divide,
    operator = op.info$operator
  )

  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = nrow(txdat))
  if (nrow(kw) != nrow(txdat) || ncol(kw) != nrow(exdat))
    stop(sprintf("%s returned unexpected operator shape", where))

  out <- t(kw) / op.info$scale
  if (is.null(query)) out else .np_profile_gather(out, query)
}

.np_direct_operator_apply <- function(kbw,
                                      txdat,
                                      exdat,
                                      operator,
                                      rhs,
                                      where,
                                      train.is.eval = FALSE,
                                      separate.columns = FALSE) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  train.is.eval <- npValidateScalarLogical(train.is.eval, "train.is.eval")
  if (train.is.eval && nrow(exdat) != nrow(txdat))
    stop(sprintf("%s received inconsistent training-identity rows", where))
  rhs <- as.matrix(rhs)
  storage.mode(rhs) <- "double"

  if (nrow(rhs) != nrow(txdat))
    stop(sprintf("%s received RHS with unexpected number of rows", where))

  op.info <- .np_operator_kernel_weight_scale(
    bws = kbw,
    operator = operator,
    nvars = ncol(txdat),
    where = where
  )
  query <- .np_hat_query(op.info$bws, txdat, exdat, train.is.eval)
  if (!is.null(query)) exdat <- .np_data_rows(exdat, query$first)
  kw <- .np_kernel_weights_direct(
    bws = op.info$bws,
    txdat = txdat,
    exdat = if (train.is.eval) NULL else exdat,
    bandwidth.divide = op.info$bandwidth.divide,
    operator = op.info$operator
  )

  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = nrow(txdat))
  if (nrow(kw) != nrow(txdat) || ncol(kw) != nrow(exdat))
    stop(sprintf("%s returned unexpected operator shape", where))

  if (separate.columns && ncol(rhs) > 1L) {
    # Reuse the kernel weights while preserving the single-column BLAS reductions.
    out <- do.call(cbind, lapply(seq_len(ncol(rhs)), function(j)
      crossprod(kw, rhs[, j, drop = FALSE]) / op.info$scale))
  } else {
    out <- crossprod(kw, rhs) / op.info$scale
  }
  if (is.null(query)) out else .np_profile_gather(out, query)
}

.np_native_output_extent <- function(..., where) {
  factors <- as.double(c(...))
  extent <- prod(factors)

  if (!length(factors) || any(!is.finite(factors)) ||
      any(factors < 0.0) || any(factors != floor(factors)) ||
      !is.finite(extent) || extent > .Machine$integer.max) {
    stop(sprintf("%s exceeds the native output-size capacity", where),
         call. = FALSE)
  }

  as.integer(extent)
}

.np_local_operator_ksum <- function(kbw,
                                    txdat,
                                    exdat,
                                    operator,
                                    rhs,
                                    return.kernel.weights = FALSE,
                                    where,
                                    train.is.eval = FALSE) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  train.is.eval <- npValidateScalarLogical(train.is.eval, "train.is.eval")
  if (train.is.eval && nrow(exdat) != nrow(txdat))
    stop(sprintf("%s received inconsistent training-identity rows", where))
  rhs <- as.matrix(rhs)
  storage.mode(rhs) <- "double"

  if (nrow(rhs) != nrow(txdat))
    stop(sprintf("%s received RHS with unexpected number of rows", where))

  op.info <- .np_operator_kernel_weight_scale(
    bws = kbw,
    operator = operator,
    nvars = ncol(txdat),
    where = where
  )
  bws <- op.info$bws

  txdat <- adjustLevels(txdat, bws$xdati, allowNewCells = TRUE)
  exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
  npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")

  txm <- toMatrix(txdat)
  tuno <- txm[, bws$iuno, drop = FALSE]
  tcon <- txm[, bws$icon, drop = FALSE]
  tord <- txm[, bws$iord, drop = FALSE]
  if (train.is.eval) {
    euno <- data.frame()
    econ <- data.frame()
    eord <- data.frame()
  } else {
    exm <- toMatrix(exdat)
    euno <- exm[, bws$iuno, drop = FALSE]
    econ <- exm[, bws$icon, drop = FALSE]
    eord <- exm[, bws$iord, drop = FALSE]
  }

  tnrow <- nrow(txdat)
  enrow <- if (train.is.eval) tnrow else nrow(exdat)
  nksum <- .np_native_output_extent(
    enrow,
    max(1L, ncol(rhs)),
    where = sprintf("%s kernel-sum result", where)
  )
  nkw <- if (isTRUE(return.kernel.weights)) {
    .np_native_output_extent(
      tnrow,
      enrow,
      where = sprintf("%s kernel-weight result", where)
    )
  } else {
    0L
  }

  operator.num <- ALL_OPERATORS[op.info$operator]
  myopti <- list(
    num_obs_train = tnrow,
    num_obs_eval = enrow,
    num_uno = bws$nuno,
    num_ord = bws$nord,
    num_con = bws$ncon,
    int_LARGE_SF = SF_ARB,
    BANDWIDTH_reg_extern = switch(bws$type,
      fixed = BW_FIXED,
      generalized_nn = BW_GEN_NN,
      adaptive_nn = BW_ADAP_NN
    ),
    int_MINIMIZE_IO = if (isTRUE(getOption("np.messages"))) IO_MIN_FALSE else IO_MIN_TRUE,
    kerneval = switch(bws$ckertype,
      gaussian = CKER_GAUSS + bws$ckerorder / 2 - 1,
      epanechnikov = CKER_EPAN + bws$ckerorder / 2 - 1,
      uniform = CKER_UNI,
      beta = CKER_COORDINATE
    ),
    ukerneval = switch(bws$ukertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR
    ),
    okerneval = switch(bws$okertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_LR,
      nliracine = OKER_NLR,
      racineliyan = OKER_RLY
    ),
    miss.ex = train.is.eval,
    leave.one.out = FALSE,
    bandwidth.divide = op.info$bandwidth.divide,
    mcv.numRow = attr(bws$xmcv, "num.row"),
    wncol = 0L,
    yncol = ncol(rhs),
    int_do_tree = if (identical(bws[["ckertype", exact = TRUE]], "beta")) {
      DO_TREE_NO
    } else {
      npDoTreeOrCategoricalCompress(
        ncon = bws$ncon,
        ncat = bws$nuno + bws$nord,
        bws = bws
      )
    },
    return.kernel.weights = isTRUE(return.kernel.weights),
    permutation.operator = PERMUTATION_OPERATORS[["none"]],
    compute.score = FALSE,
    compute.ocg = FALSE,
    suppress.parallel = 1L
  )
  myopti <- c(myopti, npContinuousKernelDescriptorOptions(bws))
  myopti <- c(myopti, list(
    divide.returned.kernel.weights = identical(bws$type, "adaptive_nn"),
    categorical.compress = npStrictLogicalOption("np.categorical.compress", TRUE),
    tree.outer.blas = FALSE
  ))

  cker.bounds.c <- npKernelBoundsMarshal(bws$ckerlb[bws$icon], bws$ckerub[bws$icon])

  asDouble <- function(data) {
    if (is.null(data)) as.double(0.0) else as.double(data)
  }

  myout <- .Call(
    "C_np_kernelsum",
    asDouble(tuno), asDouble(tord), asDouble(tcon),
    asDouble(rhs), as.double(0.0),
    asDouble(euno), asDouble(eord), asDouble(econ),
    as.double(c(bws$bw[bws$icon], bws$bw[bws$iuno], bws$bw[bws$iord])),
    as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")),
    as.integer(c(operator.num[bws$icon], operator.num[bws$iuno], operator.num[bws$iord])),
    as.integer(myopti), as.double(1.0),
    nksum,
    as.integer(0L),
    as.integer(nkw),
    as.double(cker.bounds.c$lb),
    as.double(cker.bounds.c$ub),
    PACKAGE = "npRmpi"
  )

  out <- myout[["ksum"]]
  if (ncol(rhs) == 1L) {
    out <- matrix(out, nrow = enrow, ncol = 1L)
  } else {
    out <- t(matrix(out, nrow = ncol(rhs), ncol = enrow))
  }

  kw <- NULL
  if (isTRUE(return.kernel.weights))
    kw <- matrix(as.double(myout[["kernel.weights"]]), nrow = tnrow, ncol = enrow)

  list(ksum = out, kernel.weights = kw)
}

.np_exact_operator_apply <- function(kbw,
                                     txdat,
                                     exdat,
                                     operator,
                                     rhs,
                                     where,
                                     train.is.eval = FALSE) {
  rhs <- as.matrix(rhs)
  storage.mode(rhs) <- "double"

  query <- .np_hat_query(kbw, txdat, exdat, train.is.eval)
  if (!is.null(query)) exdat <- .np_data_rows(exdat, query$first)
  out <- .np_local_operator_ksum(
    kbw = kbw,
    txdat = txdat,
    exdat = exdat,
    operator = operator,
    rhs = rhs,
    return.kernel.weights = FALSE,
    where = where,
    train.is.eval = train.is.eval
  )$ksum

  if (!is.matrix(out))
    out <- matrix(out, nrow = nrow(exdat), ncol = ncol(rhs))

  if (ncol(out) == 1L) out <- out[, 1L, drop = FALSE]
  if (is.null(query)) out else .np_profile_gather(out, query)
}

.np_exact_operator_matrix <- function(kbw,
                                      txdat,
                                      exdat,
                                      operator,
                                      where,
                                      train.is.eval = FALSE) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)

  query <- .np_hat_query(kbw, txdat, exdat, train.is.eval)
  if (!is.null(query)) exdat <- .np_data_rows(exdat, query$first)
  probe <- .np_local_operator_ksum(
    kbw = kbw,
    txdat = txdat,
    exdat = exdat,
    operator = operator,
    rhs = matrix(1.0, nrow = nrow(txdat), ncol = 1L),
    return.kernel.weights = TRUE,
    where = where,
    train.is.eval = train.is.eval
  )

  kw <- probe$kernel.weights
  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = nrow(txdat))
  if (nrow(kw) != nrow(txdat) || ncol(kw) != nrow(exdat))
    stop(sprintf("%s returned unexpected kernel-weight shape", where))

  H.raw <- t(kw)
  row.sum <- drop(H.raw %*% rep.int(1.0, nrow(txdat)))
  row.sum[abs(row.sum) < .Machine$double.xmin] <- .Machine$double.xmin
  row.scale <- as.vector(probe$ksum[, 1L]) / row.sum

  out <- sweep(H.raw, 1L, row.scale, "*")
  if (is.null(query)) out else .np_profile_gather(out, query)
}

.npcdhat_make_kernel_matrix <- function(kbw,
                                        txdat,
                                        exdat,
                                        operator,
                                        train.is.eval = FALSE) {
  if (!identical(kbw$type, "fixed")) {
    return(.np_exact_operator_matrix(
      kbw = kbw,
      txdat = txdat,
      exdat = exdat,
      operator = operator,
      where = "conditional hat exact kernel matrix",
      train.is.eval = train.is.eval
    ))
  }

  .np_direct_operator_matrix(
    kbw = kbw,
    txdat = txdat,
    exdat = exdat,
    operator = operator,
    where = "conditional hat direct kernel matrix",
    train.is.eval = train.is.eval
  )
}

.npcdhat_ratio_matrix <- function(bws,
                                  txdat,
                                  tydat,
                                  exdat,
                                  eydat,
                                  operator,
                                  train.is.eval = FALSE,
                                  allow.empty.rows = FALSE) {
  xkbw <- .npcdhat_make_xkbw(bws = bws, txdat = txdat)
  ybw <- .npcdhat_make_ybw(bws = bws, tydat = tydat)
  Kx <- .np_conditional_literal_kernel_matrix(
    kbw = xkbw,
    txdat = txdat,
    exdat = exdat,
    operator = rep.int("normal", ncol(txdat)),
    train.is.eval = train.is.eval
  )
  Ky <- .np_conditional_literal_kernel_matrix(
    kbw = ybw,
    txdat = tydat,
    exdat = eydat,
    operator = rep.int(operator, ncol(tydat)),
    train.is.eval = train.is.eval
  )

  denom <- rowSums(Kx) / nrow(txdat)
  if (length(denom) &&
      !anyNA(denom) &&
      min(denom) > -Inf &&
      max(denom) < Inf &&
      !any(denom == 0.0))
    return(sweep((Kx * Ky) / nrow(txdat), 1L, denom, "/"))

  divisor <- .np_normalization_denominator(
    denom, "conditional hat", allow.empty.rows = allow.empty.rows,
    zero.rows = rowSums(abs(Kx)) == 0.0)
  .np_normalization_finish(
    sweep((Kx * Ky) / nrow(txdat), 1L, divisor, "/"),
    divisor, "conditional hat", TRUE)
}

.npcdhat_copy_empty_rows <- function(value, source) {
  flags <- attr(source, ".np.empty.rows", exact = TRUE)
  if (!is.null(flags)) attr(value, ".np.empty.rows") <- flags
  value
}

.npcdhat_uses_fitted_quadratic_row <- function(bws, operator, s) {
  (identical(operator, "integral") || identical(operator, "normal")) &&
    !.npcdhat_has_x_derivative(s) &&
    identical(bws[["type"]], "fixed") && identical(bws[["regtype"]], "lp") &&
    identical(bws[["basis"]], "glp") && isTRUE(bws[["bernstein.basis"]]) &&
    length(bws[["degree"]]) == 1L && bws[["degree"]] == 2L &&
    bws$xndim == 1L && bws$yndim == 1L && bws$xncon == 1L && bws$yncon == 1L &&
    identical(bws[["cxkertype"]], "gaussian") && identical(bws[["cykertype"]], "gaussian") &&
    bws$cxkerorder == 2L && bws$cykerorder == 2L &&
    identical(bws[["cxkerbound"]], "none") && identical(bws[["cykerbound"]], "none")
}

.npcdhat_quadratic_matrix <- function(bws, txdat, tydat, exdat, eydat, operator, allow.empty.rows) {
  # With fixed bandwidths the fitted conditioning weights depend only on x.
  # Keep the joint training data and its original order for the fitted solve.
  unique.x <- !duplicated(exdat[[1L]])
  unique.y <- !duplicated(eydat[[1L]])
  Hx <- .np_conditional_eval_selected(bws, txdat, tydat,
    exdat[unique.x, , drop = FALSE], eydat[unique.x, , drop = FALSE],
    cdf = identical(operator, "integral"),
    gradients = FALSE, categorical.effects = FALSE, se = FALSE,
    allow.external = allow.empty.rows, projection.request = "quadratic-conditional-hat")
  Gy <- .np_conditional_literal_kernel_matrix(.npcdhat_make_ybw(bws, tydat), tydat,
    eydat[unique.y, , drop = FALSE], operator = operator)
  flags <- attr(Hx, ".np.empty.rows", exact = TRUE)
  if (!all(unique.x)) {
    index <- match(exdat[[1L]], exdat[[1L]][unique.x])
    Hx <- Hx[index, , drop = FALSE]
    flags <- flags[index]
  }
  if (!all(unique.y))
    Gy <- Gy[match(eydat[[1L]], eydat[[1L]][unique.y]), , drop = FALSE]
  out <- Hx * Gy
  if (!is.null(flags)) attr(out, ".np.empty.rows") <- flags
  out
}

.npcdhat_exact_matrix <- function(bws,
                                  txdat,
                                  tydat,
                                  exdat,
                                  eydat,
                                  operator,
                                  x.s = NULL,
                                  train.is.eval = FALSE,
                                  allow.empty.rows = FALSE) {
  if (.npcdhat_uses_fitted_quadratic_row(bws, operator, x.s))
    return(.npcdhat_quadratic_matrix(bws, txdat, tydat, exdat, eydat, operator, allow.empty.rows))

  if (.npcdhat_use_adaptive_ratio(bws = bws, x.s = x.s)) {
    return(.npcdhat_ratio_matrix(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      exdat = exdat,
      eydat = eydat,
      operator = operator,
      train.is.eval = train.is.eval,
      allow.empty.rows = allow.empty.rows
    ))
  }

  ybw <- .npcdhat_make_ybw(bws = bws, tydat = tydat)
  Hx <- .np_conditional_literal_xhat_matrix(
    bws = bws,
    txdat = txdat,
    exdat = exdat,
    s = x.s,
    train.is.eval = train.is.eval,
    allow.empty.rows = allow.empty.rows
  )
  Gy <- .np_conditional_literal_kernel_matrix(
    kbw = ybw,
    txdat = tydat,
    exdat = eydat,
    operator = rep.int(operator, ncol(tydat)),
    train.is.eval = train.is.eval
  )

  .npcdhat_copy_empty_rows(Hx * Gy, Hx)
}

.npcdhat_exact_apply <- function(bws,
                                 txdat,
                                 tydat,
                                 exdat,
                                 eydat,
                                 rhs,
                                 operator,
                                 x.s = NULL,
                                 train.is.eval = FALSE,
                                 allow.empty.rows = FALSE,
                                 return.norm = FALSE) {
  if (!return.norm && .npcdhat_uses_fitted_quadratic_row(bws, operator, x.s)) {
    H <- .npcdhat_quadratic_matrix(bws, txdat, tydat, exdat, eydat, operator, allow.empty.rows)
    return(.npcdhat_copy_empty_rows(H %*% rhs, H))
  }

  if (.npcdhat_use_adaptive_ratio(bws = bws, x.s = x.s)) {
    H <- .npcdhat_ratio_matrix(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      exdat = exdat,
      eydat = eydat,
      operator = operator,
      train.is.eval = train.is.eval,
      allow.empty.rows = allow.empty.rows
    )
    out <- H %*% rhs
    empty.rows <- attr(H, ".np.empty.rows", exact = TRUE)
    if (!is.null(empty.rows))
      attr(out, ".np.empty.rows") <- empty.rows
    return(out)
  }

  ybw <- .npcdhat_make_ybw(bws = bws, tydat = tydat)
  Hx <- .np_conditional_literal_xhat_matrix(
    bws = bws,
    txdat = txdat,
    exdat = exdat,
    s = x.s,
    train.is.eval = train.is.eval,
    return.norm = return.norm,
    allow.empty.rows = allow.empty.rows
  )
  norms <- if (return.norm) Hx[["norm", exact = TRUE]] else NULL
  if (return.norm) Hx <- Hx[["hat", exact = TRUE]]
  Gy <- .np_conditional_literal_kernel_matrix(
    kbw = ybw,
    txdat = tydat,
    exdat = eydat,
    operator = rep.int(operator, ncol(tydat)),
    train.is.eval = train.is.eval
  )

  out <- .npcdhat_copy_empty_rows((Hx * Gy) %*% rhs, Hx)
  if (return.norm) list(value = out, norm = norms) else out
}

.npRmpi_cdhat_apply_row_tasks <- function(neval, workers, ntrain) {
  neval <- as.integer(neval)
  workers <- as.integer(workers)
  ntrain <- as.integer(ntrain)
  if (is.na(neval) || neval < 1L ||
      is.na(workers) || workers < 1L ||
      is.na(ntrain) || ntrain < 1L)
    return(NULL)

  max.entries <- suppressWarnings(as.numeric(getOption("npRmpi.cdhat.apply.fanout.max.entries", 2.5e7))[1L])
  if (!is.finite(max.entries) || is.na(max.entries) || max.entries < 1)
    max.entries <- 2.5e7

  memory.block <- max(1L, as.integer(floor(max.entries / as.double(ntrain))))
  balance.block <- max(1L, as.integer(ceiling(neval / as.double(workers + 1L))))
  block.size <- min(memory.block, balance.block)
  block.size <- min(block.size, neval)

  starts <- seq.int(1L, neval, by = block.size)
  lapply(starts, function(st) {
    en <- min(neval, st + block.size - 1L)
    rows <- seq.int(st, en)
    list(rows = as.integer(rows), bsz = as.integer(length(rows)))
  })
}

.npRmpi_cdhat_collect_empty_rows <- function(out, parts, tasks) {
  if (length(parts) != length(tasks))
    stop("conditional hat received malformed chunk metadata", call. = FALSE)
  flags <- lapply(parts, attr, which = ".np.empty.rows", exact = TRUE)
  if (all(vapply(flags, is.null, logical(1L)))) return(out)
  full <- integer(nrow(out))
  seen <- logical(nrow(out))
  for (i in seq_along(tasks)) {
    rows <- tasks[[i]][["rows", exact = TRUE]]
    flag <- flags[[i]]
    if (!is.integer(rows) || anyNA(rows) || any(rows < 1L | rows > nrow(out)) ||
        anyDuplicated(rows) || any(seen[rows]) || nrow(parts[[i]]) != length(rows) ||
        (!is.null(flag) && (!is.integer(flag) || length(flag) != length(rows) ||
                           anyNA(flag) || any(!flag %in% 0:1))))
      stop("conditional hat received malformed empty-row metadata", call. = FALSE)
    seen[rows] <- TRUE
    if (!is.null(flag)) full[rows] <- flag
  }
  if (!all(seen)) stop("conditional hat received incomplete chunk metadata", call. = FALSE)
  if (any(full)) attr(out, ".np.empty.rows") <- full
  out
}

.npRmpi_cdhat_apply_fanout <- function(bws,
                                        txdat,
                                        tydat,
                                        exdat,
                                        eydat,
                                        rhs,
                                        operator,
                                        x.s = NULL,
                                        what = "conditional hat apply",
                                        comm = 1L,
                                        return.norm = FALSE,
                                        allow.empty.rows = TRUE) {
  if (!isTRUE(getOption("npRmpi.cdhat.apply.fanout", TRUE)) ||
      !isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) ||
      isTRUE(getOption("npRmpi.autodispatch.context", FALSE)) ||
      isTRUE(getOption("npRmpi.autodispatch.disable", FALSE)) ||
      isTRUE(.npRmpi_autodispatch_called_from_bcast()))
    return(NULL)

  rank <- tryCatch(as.integer(mpi.comm.rank(comm = comm)), error = function(e) NA_integer_)
  if (is.na(rank) || rank != 0L)
    return(NULL)

  workers <- tryCatch(.npRmpi_bootstrap_worker_count(comm = comm), error = function(e) 0L)
  if (is.na(workers) || workers < 2L)
    return(NULL)

  neval <- nrow(exdat)
  ntrain <- nrow(txdat)
  point.ncol <- ncol(as.matrix(rhs))
  ncol.out <- point.ncol + if (return.norm) 3L else 0L
  work.size <- as.double(ntrain) * as.double(neval) * as.double(point.ncol)
  min.work <- suppressWarnings(as.numeric(getOption("npRmpi.cdhat.apply.fanout.min.work", 5e7))[1L])
  if (!is.finite(min.work) || is.na(min.work) || min.work < 0)
    min.work <- 5e7
  if (work.size < min.work)
    return(NULL)

  tasks <- .npRmpi_cdhat_apply_row_tasks(neval = neval, workers = workers, ntrain = ntrain)
  if (!length(tasks) || length(tasks) < 2L)
    return(NULL)

  ## Row tasks own distinct evaluation points; only the outer fanout may
  ## communicate. Reuse the scoped R/native local-owner contract.
  worker <- function(task) .npRmpi_with_local_regression({
    rows <- as.integer(task$rows)
    x.s.worker <- if (length(x.s)) x.s else NULL
    out <- .npcdhat_exact_apply(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      exdat = exdat[rows, , drop = FALSE],
      eydat = eydat[rows, , drop = FALSE],
      rhs = rhs,
      operator = operator,
      x.s = x.s.worker,
      allow.empty.rows = allow.empty.rows,
      return.norm = return.norm
    )
    if (return.norm) {
      value <- as.matrix(out[["value", exact = TRUE]])
      norm <- out[["norm", exact = TRUE]]
      if (!identical(dim(value), c(length(rows), as.integer(point.ncol))) ||
          !is.matrix(norm) || !identical(dim(norm), c(length(rows), 3L)))
        stop("internal conditional hat-norm worker payload mismatch")
      out <- .npcdhat_copy_empty_rows(cbind(value, norm), value)
    }
    out <- as.matrix(out)
    if (!identical(dim(out), c(length(rows), as.integer(ncol.out))))
      out <- matrix(as.numeric(out), nrow = length(rows), ncol = as.integer(ncol.out))
    out
  })

  result <- .npRmpi_bootstrap_run_fanout(
    progress.unit = "row",
    tasks = tasks,
    worker = worker,
    ncol.out = ncol.out,
    what = what,
    progress.label = sprintf("%s evaluation rows", what),
    profile.where = paste0("mpi.applyLB:", what),
    comm = comm,
    prefer.local.single_worker = FALSE,
    master_local_chunk = TRUE,
    required.bindings = list(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      exdat = exdat,
      eydat = eydat,
      rhs = rhs,
      operator = operator,
      x.s = if (is.null(x.s)) integer(0L) else x.s,
      ncol.out = ncol.out,
      point.ncol = point.ncol,
      return.norm = return.norm,
      allow.empty.rows = allow.empty.rows
    ),
    metadata.reducer = if (allow.empty.rows) .npRmpi_cdhat_collect_empty_rows else NULL
  )
  if (return.norm) {
    if (!is.matrix(result) || !identical(dim(result), c(neval, as.integer(ncol.out))))
      stop("internal conditional hat-norm fanout payload mismatch")
    return(list(value = .npcdhat_copy_empty_rows(
                  result[, seq_len(point.ncol), drop = FALSE], result),
                norm = result[, point.ncol + seq_len(3L), drop = FALSE]))
  }

  result
}

.npcdhat_core <- function(bws,
                          txdat,
                          tydat,
                          exdat,
                          eydat,
                          y,
                          output,
                          operator,
                          x.deriv = NULL,
                          x.s = NULL,
                          class_name,
                          where,
                          return.norm = FALSE,
                          allow.external = NULL,
                          .np.defer.empty.rows = FALSE) {
  output <- match.arg(output, c("matrix", "apply"))

  if (xor(is.null(exdat), is.null(eydat)))
    stop("evaluation data must be supplied for both 'exdat' and 'eydat'")

  no.exy <- is.null(exdat)
  if (is.null(allow.external)) allow.external <- !no.exy
  allow.external <- npValidateScalarLogical(allow.external, "allow.external") && !no.exy
  .np.defer.empty.rows <- npValidateScalarLogical(.np.defer.empty.rows, ".np.defer.empty.rows")

  txdat <- toFrame(txdat)
  tydat <- toFrame(tydat)

  if (!no.exy) {
    exdat <- toFrame(exdat)
    eydat <- toFrame(eydat)

    if (!(txdat %~% exdat))
      stop("'txdat' and 'exdat' are not similar data frames!")
    if (!(tydat %~% eydat))
      stop("'tydat' and 'eydat' are not similar data frames!")
  }

  if (!is.null(y)) {
    y <- .np_hat_response(y, NULL)
    if (is.factor(y) || is.vector(y)) {
      y <- matrix(as.double(y), ncol = 1L)
    } else {
      y <- as.matrix(y)
      storage.mode(y) <- "double"
    }

    if (nrow(y) != nrow(txdat))
      stop("number of rows in 'y' must match the number of training rows in 'txdat'")
  }

  keep.rows <- rep_len(TRUE, nrow(txdat))
  rows.omit.train <- attr(stats::na.omit(data.frame(txdat, tydat)), "na.action")
  if (!is.null(y))
    rows.omit.train <- union(rows.omit.train, attr(stats::na.omit(as.data.frame(y)), "na.action"))

  if (length(rows.omit.train) > 0L)
    keep.rows[as.integer(rows.omit.train)] <- FALSE

  if (!any(keep.rows))
    stop("Training data has no rows without NAs")

  txdat <- .np_data_rows(txdat, keep.rows)
  tydat <- .np_data_rows(tydat, keep.rows)
  if (!is.null(y))
    y <- y[keep.rows, , drop = FALSE]

  if (!no.exy) {
    keep.eval <- rep_len(TRUE, nrow(exdat))
    rows.omit.eval <- attr(stats::na.omit(data.frame(exdat, eydat)), "na.action")
    if (length(rows.omit.eval) > 0L)
      keep.eval[as.integer(rows.omit.eval)] <- FALSE

    if (!any(keep.eval))
      stop("Evaluation data has no rows without NAs")

    exdat <- .np_data_rows(exdat, keep.eval)
    eydat <- .np_data_rows(eydat, keep.eval)
  } else {
    exdat <- txdat
    eydat <- tydat
  }

  if (!is.null(x.s) || !is.null(x.deriv)) {
    x.s <- .npcdhat_resolve_x_s(
      bws = bws,
      txdat = txdat,
      s = x.s,
      deriv = x.deriv,
      where = where
    )
  } else {
    x.s <- NULL
  }

  if (identical(output, "apply")) {
    if (is.null(y))
      stop("argument 'y' is required when output='apply'")

    out <- if (no.exy) NULL else .npRmpi_cdhat_apply_fanout(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      exdat = exdat,
      eydat = eydat,
      rhs = y,
      operator = operator,
      x.s = x.s,
      what = paste0(where, " apply"),
      allow.empty.rows = allow.external,
      return.norm = return.norm
    )
    if (is.null(out)) {
      out <- .npcdhat_exact_apply(
        bws = bws,
        txdat = txdat,
        tydat = tydat,
        exdat = exdat,
        eydat = eydat,
        rhs = y,
        operator = operator,
        x.s = x.s,
        train.is.eval = no.exy,
        allow.empty.rows = allow.external,
        return.norm = return.norm
      )
    }
    norms <- if (return.norm) out[["norm", exact = TRUE]] else NULL
    if (return.norm) out <- out[["value", exact = TRUE]]
    empty.rows <- attr(out, ".np.empty.rows", exact = TRUE)
    if (!is.null(empty.rows)) {
      attr(out, ".np.empty.rows") <- NULL
      den <- rep.int(1.0, length(empty.rows))
      den[empty.rows == 1L] <- NA_real_
      out <- .np_normalization_finish(out, den, where, .np.defer.empty.rows)
    }
    if (ncol(out) == 1L)
      out <- .npcdhat_copy_empty_rows(as.vector(out), out)
    if (return.norm) return(list(value = out, norm = norms))
    return(out)
  }

  H <- .npcdhat_exact_matrix(
    bws = bws,
    txdat = txdat,
    tydat = tydat,
    exdat = exdat,
    eydat = eydat,
    operator = operator,
    x.s = x.s,
    train.is.eval = no.exy,
    allow.empty.rows = allow.external
  )
  empty.rows <- attr(H, ".np.empty.rows", exact = TRUE)
  if (!is.null(empty.rows)) {
    attr(H, ".np.empty.rows") <- NULL
    den <- rep.int(1.0, length(empty.rows))
    den[empty.rows == 1L] <- NA_real_
    H <- .np_normalization_finish(H, den, where, .np.defer.empty.rows)
  }

  class(H) <- c(class_name, "matrix")
  attr(H, "bws") <- bws
  attr(H, "txdat") <- txdat
  attr(H, "tydat") <- tydat
  attr(H, "exdat") <- exdat
  attr(H, "eydat") <- eydat
  attr(H, "trainiseval") <- no.exy
  attr(H, "rows.omit.train") <- rows.omit.train
  attr(H, "s") <- x.s
  attr(H, "call") <- match.call(expand.dots = FALSE)

  if (!is.null(y)) {
    Hy <- H %*% y
    if (ncol(Hy) == 1L)
      Hy <- as.vector(Hy)
    attr(H, "Hy") <- Hy
  }

  H
}
npConditionalCategoricalFirstDifferences <- function(hat.fun,
                                                      bws,
                                                      txdat,
                                                      tydat,
                                                      exdat = NULL,
                                                      eydat = NULL,
                                                      where,
                                                      allow.external = NULL,
                                                      base.rows = NULL,
                                                      .np.defer.empty.rows = FALSE,
                                                      gradient.target = NULL,
                                                      se.demand = FALSE) {
  if (!is.function(hat.fun))
    stop(sprintf("%s received an invalid conditional hat evaluator", where),
         call. = FALSE)

  eval.x <- if (is.null(exdat)) txdat else exdat
  eval.y <- if (is.null(eydat)) tydat else eydat
  out <- matrix(NA_real_, nrow = nrow(eval.x), ncol = bws$xndim)
  cat.idx <- which(bws$ixuno | bws$ixord)
  se.idx <- cat.idx[.np_conditional_cat_se_demand(se.demand, length(cat.idx))]
  errors <- if (length(se.idx)) out else NULL
  unavailable <- 0L
  if (!is.null(gradient.target)) {
    gradient.target <- .np_plot_resolve_conditional_gradient_index(
      bws, gradient.target, where)
    if (!gradient.target %in% cat.idx)
      stop(sprintf("%s requires a categorical gradient target", where),
           call. = FALSE)
    cat.idx <- gradient.target
  }
  if (!length(cat.idx))
    return(out)

  rhs <- rep.int(1.0, nrow(txdat))
  empty.rows <- NULL
  eval.hat <- function(z) {
    if (!is.null(allow.external)) {
      value <- .np_conditional_higher_hat(list(
        bws = bws, txdat = txdat, tydat = tydat, exdat = z,
        eydat = eval.y, y = rhs), cdf = identical(hat.fun, npcdisthat),
        base.rows = base.rows, allow.external = allow.external, return.norm = FALSE)
      flags <- attr(value, ".np.empty.rows", exact = TRUE)
      if (!is.null(flags))
        empty.rows <<- if (is.null(empty.rows)) flags else pmax(empty.rows, flags)
      return(as.vector(value))
    }
    as.vector(hat.fun(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      exdat = z,
      eydat = eval.y,
      y = rhs,
      output = "apply"
    ))
  }

  for (jj in cat.idx) {
    frames <- npCategoricalFirstDifferenceFrames(
      exdat = eval.x,
      index = jj,
      where = where
    )
    upper <- eval.hat(frames$upper)
    lower <- eval.hat(frames$lower)
    out[, jj] <- upper - lower
    if (jj %in% se.idx) {
      keep <- which(is.finite(upper) & is.finite(lower))
      if (length(keep)) {
        pair <- .np_conditional_lp_pair_se(bws, txdat, tydat,
          frames$upper[keep, , drop = FALSE], frames$lower[keep, , drop = FALSE],
          eval.y[keep, , drop = FALSE], cdf = identical(hat.fun, npcdisthat))
        errors[keep, jj] <- pair[, 1L]
        unavailable <- unavailable + sum(pair[, 6L] != 0)
      }
    }
  }
  out <- .npreg_finish_empty_rows(out, empty.rows, defer = .np.defer.empty.rows, owner = where)
  if (unavailable) .np_warning(paste0(where, ": categorical contrast standard errors ",
    "are unavailable at ", unavailable, " endpoint pair(s): the accepted local ",
    "fit has a nonsmooth or nonfinite influence. These standard errors are NA."),
    call. = FALSE)
  attr(out, ".np.categorical.se") <- errors
  out
}
