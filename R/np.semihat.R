.np_semihat_require_class <- function(bws, class.name, fn.name) {
  if (!missing(bws)) .np_shape_guard(bws)
  if (!inherits(bws, class.name))
    stop(sprintf("argument 'bws' must inherit from class '%s' in %s()", class.name, fn.name))
}

.npRmpi_with_local_hat_helper <- function(expr) {
  old.ctx <- getOption("npRmpi.autodispatch.context", FALSE)
  old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
  options(npRmpi.autodispatch.context = TRUE)
  options(npRmpi.autodispatch.disable = TRUE)
  on.exit(options(npRmpi.autodispatch.context = old.ctx), add = TRUE)
  on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
  force(expr)
}

.np_semihat_make_regbw_args <- function(source, xdat, ydat, bw) {
  xdat <- toFrame(xdat)
  ncon.target <- sum(untangle(xdat)$icon)
  spec <- npCanonicalConditionalRegSpec(
    regtype = if (is.null(source$regtype)) "lc" else as.character(source$regtype),
    basis = if (is.null(source$basis)) "glp" else as.character(source$basis),
    degree = source$degree,
    bernstein.basis = isTRUE(source$bernstein.basis),
    ncon = ncon.target,
    where = "npscoef"
  )

  collapse_bound <- function(v, nm) {
    if (is.null(v))
      return(NULL)
    vv <- as.double(v)
    if (ncon.target <= 0L)
      return(NULL)
    if (length(vv) <= 1L || length(vv) == ncon.target ||
        length(vv) == ncol(xdat))
      return(vv)
    if (ncon.target == 1L) {
      uu <- unique(vv)
      if (length(uu) == 1L)
        return(uu)
      stop(sprintf("cannot collapse %s with %d distinct values to scalar helper bound", nm, length(uu)),
           call. = FALSE)
    }
    stop(sprintf("%s length (%d) is incompatible with helper continuous dimension (%d)",
                 nm, length(vv), ncon.target),
         call. = FALSE)
  }

  args <- list(
    xdat = xdat,
    ydat = ydat,
    bws = as.double(bw),
    regtype = spec$regtype.engine,
    bandwidth.compute = FALSE
  )

  # Forward the full compatible estimator/bandwidth option contract.
  args$basis <- spec$basis.engine
  args$degree <- spec$degree.engine
  args$bernstein.basis <- spec$bernstein.basis.engine
  if (!is.null(source$method) && source$method %in% c("cv.ls", "cv.aic", "cv.mae"))
    args$bwmethod <- source$method
  if (!is.null(source$scaling))
    args$bwscaling <- isTRUE(source$scaling)
  if (!is.null(source$type))
    args$bwtype <- source$type
  if (!is.null(source$ckertype))
    args$ckertype <- source$ckertype
  if (!is.null(source$ckerorder))
    args$ckerorder <- source$ckerorder
  if (!is.null(source$ckerbound))
    args$ckerbound <- source$ckerbound
  if (!is.null(source$ckerlb))
    args$ckerlb <- collapse_bound(source$ckerlb, "ckerlb")
  if (!is.null(source$ckerub))
    args$ckerub <- collapse_bound(source$ckerub, "ckerub")
  if (!is.null(source$ukertype))
    args$ukertype <- source$ukertype
  if (!is.null(source$okertype))
    args$okertype <- source$okertype

  args
}

.np_semihat_kernel_choice <- function(value, choices, where = "regression preparation") {
  kernel <- if (is.null(value) || !length(value)) "gaussian" else as.character(value)[1L]
  if (!kernel %in% choices)
    stop(sprintf("kernel '%s' is not supported by this %s", kernel, where),
         call. = FALSE)
  kernel
}

.np_semihat_make_regbw_state <- function(source, xdat, ydat, bw,
                                          kernel.choices = c("gaussian", "epanechnikov", "uniform")) {
  resolve_choice <- function(value, choices, default = choices[1L]) {
    if (is.null(value) || !length(value))
      return(default)
    cand <- as.character(value)[1L]
    if (!cand %in% choices)
      return(default)
    cand
  }

  xdat <- toFrame(xdat)
  if (!(is.vector(ydat) || is.factor(ydat)))
    stop("'ydat' must be a vector")

  args <- .np_semihat_make_regbw_args(source = source, xdat = xdat, ydat = ydat, bw = bw)
  xdati <- untangle(xdat)
  ydati <- untangle(data.frame(ydat))
  xmat <- toMatrix(xdat)
  rcon <- xmat[, xdati$icon, drop = FALSE]
  nobs <- nrow(xdat)
  ncon <- sum(xdati$icon)
  method <- resolve_choice(if (!is.null(args$bwmethod)) args$bwmethod else source$method,
                           c("cv.ls", "cv.aic", "cv.mae"))
  bwtype <- resolve_choice(if (!is.null(args$bwtype)) args$bwtype else source$type,
                           c("fixed", "generalized_nn", "adaptive_nn"))
  # Kernel support belongs to the caller; never substitute another kernel.
  kernel <- if (!is.null(args$ckertype)) args$ckertype else source$ckertype
  ckertype <- .np_semihat_kernel_choice(kernel, kernel.choices)
  ckerorder <- if (!is.null(args$ckerorder)) args$ckerorder else source$ckerorder
  ckerbound <- resolve_choice(if (!is.null(args$ckerbound)) args$ckerbound else source$ckerbound,
                              c("none", "range", "fixed"))
  ukertype <- resolve_choice(if (!is.null(args$ukertype)) args$ukertype else source$ukertype,
                             c("aitchisonaitken", "liracine"))
  okertype <- resolve_choice(if (!is.null(args$okertype)) args$okertype else source$okertype,
                             c("liracine", "wangvanryzin", "racineliyan", "nliracine"))
  scaling <- if (!is.null(args$bwscaling)) isTRUE(args$bwscaling) else FALSE
  bw.vec <- stats::setNames(as.double(args$bws), names(xdat))
  sfactor <- bandwidth <- bw.vec
  nconfac <- nobs^(-1.0 / (2.0 * ckerorder + ncon))
  ncatfac <- nobs^(-2.0 / (2.0 * ckerorder + ncon))
  sdev <- if (ncon > 0L) EssDee(rcon) else numeric(0)

  if (sum(xdati$iuno) > 0L) {
    if (scaling) {
      bandwidth[xdati$iuno] <- bandwidth[xdati$iuno] * ncatfac
    } else {
      sfactor[xdati$iuno] <- sfactor[xdati$iuno] / ncatfac
    }
  }

  if (sum(xdati$iord) > 0L) {
    if (scaling) {
      bandwidth[xdati$iord] <- bandwidth[xdati$iord] * ncatfac
    } else {
      sfactor[xdati$iord] <- sfactor[xdati$iord] / ncatfac
    }
  }

  # Continuous NN coordinates remain counts in both metadata fields.
  if (ncon > 0L && bwtype == "fixed") {
    dfactor <- sdev * nconfac
    if (scaling) {
      bandwidth[xdati$icon] <- bandwidth[xdati$icon] * dfactor
    } else {
      sfactor[xdati$icon] <- sfactor[xdati$icon] / dfactor
    }
  }

  out <- rbandwidth(
    bw = bw.vec,
    regtype = args$regtype,
    basis = args$basis,
    degree = args$degree,
    bernstein.basis = args$bernstein.basis,
    bwmethod = method,
    bwscaling = scaling,
    bwtype = bwtype,
    ckertype = ckertype,
    ckerorder = ckerorder,
    ckerbound = ckerbound,
    ckerlb = args$ckerlb,
    ckerub = args$ckerub,
    ukertype = ukertype,
    okertype = okertype,
    fval = NA,
    ifval = NA,
    num.feval = NA,
    num.feval.fast = NA,
    fval.history = NA,
    eval.history = NA,
    invalid.history = NA,
    nobs = nobs,
    xdati = xdati,
    ydati = ydati,
    xnames = names(xdat),
    ynames = if (!is.null(source$ynames) && length(source$ynames)) source$ynames else "y",
    sfactor = sfactor,
    bandwidth = bandwidth,
    rows.omit = NA,
    nconfac = nconfac,
    ncatfac = ncatfac,
    sdev = sdev,
    bandwidth.compute = FALSE,
    timing = NA,
    total.time = c(elapsed = 0.0)
  )
  out$call <- call(".np_semihat_make_regbw_state")
  out
}

.npscoef_canonical_spec <- function(source, zdat, where = "npscoef") {
  zdat <- toFrame(zdat)
  npCanonicalConditionalRegSpec(
    regtype = if (is.null(source$regtype)) "lc" else as.character(source$regtype),
    basis = if (is.null(source$basis)) "glp" else as.character(source$basis),
    degree = source$degree,
    bernstein.basis = isTRUE(source$bernstein.basis),
    ncon = sum(untangle(zdat)$icon),
    where = where
  )
}

.np_estimator_loo_ksum <- function(..., bws,
                                   bandwidth.divide = identical(bws$type, "adaptive_nn")) {
  # ANN scales vary by donor, so unlike fixed/GNN they cannot be cancelled
  # from a local moment system. Keep explicit caller scaling for other roles.
  do.call(npksum, c(list(...), list(bws = bws,
    bandwidth.divide = bandwidth.divide, .np.internal.fold.geometry = TRUE)))
}

.npscoef_npksum <- function(...) {
  .np_estimator_loo_ksum(..., .np.internal.tree.outer.blas = TRUE)
}

.np_indexhat_scalar_source <- function(bws) {
  source <- bws
  source[["ckertype"]] <- .np_index_kernel(bws)
  if (identical(as.character(source$ckerbound)[1L], "range")) {
    # The scalar index has its own range; original predictor-space bounds do not collapse.
    source$ckerlb <- NULL
    source$ckerub <- NULL
  }
  source
}

.np_indexhat_rbw <- function(bws, idx.train) {
  source <- .np_indexhat_scalar_source(bws)
  .np_semihat_make_regbw_state(
    source = source,
    xdat = idx.train,
    ydat = rep.int(0.0, nrow(idx.train)),
    bw = bws$bw
  )
}

.np_indexhat_numeric_y <- function(y) {
  if (is.factor(y) || is.vector(y))
    return(matrix(as.double(y), ncol = 1L))

  as.matrix(y)
}

.np_indexhat_kbw <- function(bws, idx.train) {
  resolve_choice <- function(value, choices, default = choices[1L]) {
    if (is.null(value) || !length(value))
      return(default)
    cand <- as.character(value)[1L]
    if (!cand %in% choices)
      return(default)
    cand
  }

  collapse_bound <- function(v, nm) {
    if (is.null(v))
      return(NULL)
    vv <- as.double(v)
    if (length(vv) <= 1L)
      return(vv)
    uu <- unique(vv)
    if (length(uu) == 1L)
      return(uu)
    stop(sprintf("cannot collapse %s with %d distinct values to scalar helper bound",
                 nm, length(uu)),
         call. = FALSE)
  }

  bwtype <- resolve_choice(bws$type, c("fixed", "generalized_nn", "adaptive_nn"))
  ckertype <- .np_index_kernel(bws)
  ckerbound <- resolve_choice(bws$ckerbound, c("none", "range", "fixed"))
  ukertype <- resolve_choice(bws$ukertype, c("aitchisonaitken", "liracine"))
  okertype <- resolve_choice(bws$okertype, c("liracine", "wangvanryzin", "racineliyan", "nliracine"))
  bound.args <- if (identical(ckerbound, "fixed")) {
    list(ckerlb = collapse_bound(bws$ckerlb, "ckerlb"),
         ckerub = collapse_bound(bws$ckerub, "ckerub"))
  } else {
    list(ckerlb = NULL, ckerub = NULL)
  }

  .np_retained_uniform_constructor(kbandwidth.numeric,
    bw = c(bws$bw),
    bwtype = bwtype,
    bwscaling = FALSE,
    ckertype = ckertype,
    ckerorder = bws$ckerorder,
    ckerbound = ckerbound,
    ckerlb = bound.args$ckerlb,
    ckerub = bound.args$ckerub,
    ukertype = ukertype,
    okertype = okertype,
    nobs = nrow(idx.train),
    xdati = untangle(idx.train),
    ydati = bws$ydati,
    xnames = "index",
    ynames = bws$ynames,
    xdat = idx.train
  )
}

.np_indexhat_core <- function(bws,
                              idx.train,
                              idx.eval,
                              y = NULL,
                              output = c("matrix", "apply"),
                              ridge = 0.0, allow.empty.rows = FALSE) {
  output <- match.arg(output)
  kbw <- .np_indexhat_kbw(bws = bws, idx.train = idx.train)
  spec <- .npindex_resolve_spec(bws, where = "npindexhat")
  regtype <- spec$regtype.engine

  if (identical(regtype, "lc") && identical(output, "apply") && !is.null(y)) {
    y <- .np_indexhat_numeric_y(y)
    if (nrow(y) != nrow(idx.train))
      stop("number of rows in 'y' must equal number of training rows")
    if (.np_indexhat_lc_moment_candidate(y, idx.train, idx.eval)) {
      args <- .np_indexhat_lc_kernel_args(bws, idx.train, idx.eval, kernel.bws = kbw)
      # The core/plot matrix owner divides fixed-bandwidth weights too.
      args$bandwidth.divide <- TRUE
      return(.np_indexhat_lc_moment_apply(y, args, allow.empty.rows))
    }
  }

  kw <- .np_kernel_weights_direct(
    bws = kbw,
    txdat = idx.train,
    exdat = idx.eval,
    bandwidth.divide = TRUE,
    kernel.pow = 1.0
  )

  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = nrow(idx.train))

  ntrain <- nrow(idx.train)
  neval <- nrow(idx.eval)
  if (nrow(kw) != ntrain || ncol(kw) != neval)
    stop("single-index hat kernel-weight matrix shape mismatch", call. = FALSE)

  if (!is.null(y)) {
    y <- .np_indexhat_numeric_y(y)
    if (nrow(y) != ntrain)
      stop("number of rows in 'y' must equal number of training rows")
  }

  if (identical(regtype, "lc")) {
    den <- .np_normalization_denominator(
      colSums(kw), "single-index hat", allow.empty.rows = allow.empty.rows,
      zero.rows = colSums(abs(kw)) == 0.0)
    if (identical(output, "matrix"))
      return(.np_normalization_finish(.np_lc_hat_normalize(kw, den), den,
                                      "single-index hat", TRUE))

    out <- .np_lc_hat_normalize(kw, den) %*% y
    return(.np_normalization_finish(
      if (ncol(out) == 1L) as.vector(out) else out, den, "single-index hat", TRUE))
  }

  degree <- spec$degree.engine

  W <- W.lp(
    xdat = idx.train,
    degree = degree,
    basis = spec$basis.engine,
    bernstein.basis = spec$bernstein.basis.engine
  )
  W.eval <- W.lp(
    xdat = idx.train,
    exdat = idx.eval,
    degree = degree,
    basis = spec$basis.engine,
    bernstein.basis = spec$bernstein.basis.engine
  )

  if (!is.matrix(W))
    W <- matrix(W, nrow = ntrain)
  if (!is.matrix(W.eval))
    W.eval <- matrix(W.eval, nrow = neval)
  if (nrow(W.eval) != neval)
    W.eval <- matrix(W.eval, nrow = neval, byrow = FALSE)

  if (identical(output, "matrix")) {
    H <- matrix(NA_real_, nrow = neval, ncol = ntrain)
  } else {
    out <- matrix(0.0, nrow = neval, ncol = ncol(y))
  }

  for (i in seq_len(neval)) {
    solve.out <- .npreghat_solve_eval(
      W = W,
      w.eval = W.eval[i, ],
      k = kw[, i],
      ridge.base = ridge
    )

    if (is.null(solve.out))
      stop(sprintf("failed to solve single-index hat system at evaluation row %d", i),
           call. = FALSE)

    h.row <- kw[, i] * drop(W %*% solve.out$v)

    if (identical(output, "matrix")) {
      H[i, ] <- h.row
    } else {
      out[i, ] <- drop(crossprod(h.row, y))
    }
  }

  if (identical(output, "matrix"))
    H
  else if (ncol(out) == 1L)
    as.vector(out)
  else
    out
}

.np_indexhat_lc_kernel_args <- function(bws, idx.train, idx.eval, kernel.bws = NULL) {
  collapse_bound <- function(v, nm) {
    if (is.null(v))
      return(NULL)
    vv <- as.double(v)
    if (length(vv) <= 1L)
      return(vv)
    uu <- unique(vv)
    if (length(uu) == 1L)
      return(uu)
    stop(sprintf("cannot collapse %s with %d distinct values to scalar helper bound",
                 nm, length(uu)),
         call. = FALSE)
  }

  list(
    txdat = idx.train,
    exdat = idx.eval,
    bws = if (!is.null(kernel.bws)) kernel.bws else if (identical(bws$type, "adaptive_nn"))
      .np_indexhat_kbw(bws, idx.train) else bws$bw,
    bwtype = bws$type,
    ckertype = .np_index_kernel(bws),
    ckerorder = bws$ckerorder,
    ckerbound = bws$ckerbound,
    ckerlb = if (identical(bws$ckerbound, "fixed"))
      collapse_bound(bws$ckerlb, "ckerlb") else NULL,
    ckerub = if (identical(bws$ckerbound, "fixed"))
      collapse_bound(bws$ckerub, "ckerub") else NULL
  )
}

.np_indexhat_lc_kernel_weights <- function(bws, idx.train, idx.eval) {
  args <- .np_indexhat_lc_kernel_args(bws, idx.train, idx.eval)
  args$.np.internal.bandwidth.divide.weights <- identical(bws$type, "adaptive_nn")
  args$return.kernel.weights <- TRUE
  kw <- .npRmpi_with_local_regression(do.call(.np_retained_uniform_constructor,
    c(list(constructor = .np_index_kernel_sum), args)))$kw

  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = nrow(idx.train))
  if (nrow(kw) != nrow(idx.train) || ncol(kw) != nrow(idx.eval))
    stop("single-index lc kernel-weight matrix shape mismatch", call. = FALSE)
  kw
}

.np_indexhat_lc_moment_candidate <- function(y, idx.train, idx.eval) {
  # Keep matrix/BLAS semantics for non-finite inputs: npksum omits NA rows.
  is.numeric(y) && all(is.finite(y)) &&
    all(is.finite(as.matrix(idx.train))) && all(is.finite(as.matrix(idx.eval)))
}

.np_indexhat_zero_moment_rows <- function(args, denominator) {
  # Exceptional rows only: preserve the lean healthy owner and O(n) workspace.
  empty <- rep.int(FALSE, length(denominator))
  rows <- which(is.finite(denominator) & denominator == 0.0)
  nonnegative <- args$ckertype %in% c("uniform", "beta") ||
    (identical(as.integer(args$ckerorder), 2L) &&
       args$ckertype %in% c("gaussian", "epanechnikov", "truncated gaussian"))
  if (nonnegative) {
    # A finite zero sum of nonnegative computed weights certifies all-zero
    # arithmetic, not geometric absence. No diagnostic kernel pass is needed.
    empty[rows] <- TRUE
    return(empty)
  }
  for (i in rows) {
    probe <- args
    probe$exdat <- args$exdat[i, , drop = FALSE]
    probe$return.kernel.weights <- TRUE
    kw <- .npRmpi_with_local_regression(do.call(.np_index_kernel_sum, probe))$kw
    empty[i] <- length(kw) > 0L && all(is.finite(kw)) && all(kw == 0.0)
  }
  empty
}

.np_indexhat_lc_moment_apply <- function(y, args, allow.empty.rows = FALSE) {
  moments <- .npRmpi_with_local_regression(do.call(.np_retained_uniform_constructor,
    c(list(constructor = .np_index_kernel_moments, y = y), args)))
  den <- .np_normalization_denominator(
    moments$denominator, "single-index hat", allow.empty.rows = allow.empty.rows,
    zero.rows = .np_indexhat_zero_moment_rows(args, moments$denominator))
  out <- t(sweep(moments$numerator, 2L,
                 den, "/"))
  colnames(out) <- colnames(y)
  .np_normalization_finish(if (ncol(out) == 1L) as.vector(out) else out,
                            den, "single-index hat", TRUE)
}

.np_indexhat_lc_mean <- function(bws,
                                 idx.train,
                                 idx.eval,
                                 y = NULL,
                                 output = c("matrix", "apply"),
                                 allow.empty.rows = FALSE) {
  output <- match.arg(output)
  if (identical(output, "apply")) {
    if (is.null(y))
      stop("argument 'y' is required when output='apply'")
    y <- .np_indexhat_numeric_y(y)
    if (nrow(y) != nrow(idx.train))
      stop("number of rows in 'y' must equal number of training rows")
    if (.np_indexhat_lc_moment_candidate(y, idx.train, idx.eval))
      return(.np_indexhat_lc_moment_apply(
        y, .np_indexhat_lc_kernel_args(bws, idx.train, idx.eval), allow.empty.rows))
  }

  kw <- .np_indexhat_lc_kernel_weights(bws, idx.train, idx.eval)
  den <- .np_normalization_denominator(
    colSums(kw), "single-index hat", allow.empty.rows = allow.empty.rows,
    zero.rows = colSums(abs(kw)) == 0.0)
  H <- .np_lc_hat_normalize(kw, den)
  if (identical(output, "matrix"))
    return(.np_normalization_finish(H, den, "single-index hat", TRUE))
  out <- H %*% y
  .np_normalization_finish(if (ncol(out) == 1L) as.vector(out) else out,
                            den, "single-index hat", TRUE)
}

.np_indexhat_lc_derivative <- function(bws,
                                       idx.train,
                                       idx.eval,
                                       y = NULL,
                                       output = c("matrix", "apply")) {
  output <- match.arg(output)
  out <- .npRmpi_with_local_hat_helper(.npreghat_complete(
    bws = .np_indexhat_rbw(bws = bws, idx.train = idx.train),
    txdat = idx.train,
    exdat = idx.eval,
    y = y,
    output = output,
    s = 1L
  ))

  if (!identical(output, "matrix"))
    return(out)

  matrix(
    as.double(out),
    nrow = nrow(out),
    ncol = ncol(out),
    dimnames = dimnames(out)
  )
}

.np_indexhat_lp_mean_matrix <- function(bws, idx.train, idx.eval) {
  out <- .npRmpi_with_local_hat_helper(.npreghat_complete(
    bws = .np_indexhat_rbw(bws = bws, idx.train = idx.train),
    txdat = idx.train,
    exdat = idx.eval,
    output = "matrix",
    s = 0L
  ))

  matrix(
    as.double(out),
    nrow = nrow(out),
    ncol = ncol(out),
    dimnames = dimnames(out)
  )
}

.np_indexhat_gradient_matrix <- function(bws, idx.train, idx.eval) {
  out <- .npRmpi_with_local_hat_helper(.npreghat_complete(
    bws = .np_indexhat_rbw(bws = bws, idx.train = idx.train),
    txdat = idx.train,
    exdat = idx.eval,
    output = "matrix",
    s = 1L
  ))

  matrix(
    as.double(out),
    nrow = nrow(out),
    ncol = ncol(out),
    dimnames = dimnames(out)
  )
}

.np_indexhat_exact <- function(bws,
                               idx.train,
                               idx.eval,
                               y = NULL,
                               output = c("matrix", "apply"),
                               s = 0L, allow.empty.rows = FALSE) {
  output <- match.arg(output)
  spec <- .npindex_resolve_spec(bws, where = "npindexhat")
  regtype.engine <- spec$regtype.engine

  if (npIsCanonicalLp0Spec(spec, ncon = 1L)) {
    if (s == 1L) {
      return(.np_indexhat_lc_derivative(
        bws = bws,
        idx.train = idx.train,
        idx.eval = idx.eval,
        y = y,
        output = output
      ))
    }

    return(.np_indexhat_lc_mean(
      bws = bws,
      idx.train = idx.train,
      idx.eval = idx.eval,
      y = y,
      output = output,
      allow.empty.rows = allow.empty.rows
    ))
  }

  rbw <- .np_indexhat_rbw(bws = bws, idx.train = idx.train)

  lp.mean.owner.safe <- identical(regtype.engine, "lp") &&
    identical(output, "matrix") &&
    s == 0L &&
    !identical(bws$type, "fixed") &&
    !(
      identical(bws$type, "generalized_nn") &&
        all(as.integer(spec$degree.engine) == 1L) &&
        (
          !identical(spec$basis.engine, "glp") ||
            isTRUE(spec$bernstein.basis.engine)
        )
    )

  if (lp.mean.owner.safe) {
    return(.np_indexhat_lp_mean_matrix(
      bws = bws,
      idx.train = idx.train,
      idx.eval = idx.eval
    ))
  }

  lp.grad.owner.safe <- identical(output, "matrix") &&
    s == 1L &&
    identical(regtype.engine, "lp") &&
    !(
      identical(bws$type, "generalized_nn") &&
        all(as.integer(spec$degree.engine) == 1L) &&
        (
          !identical(spec$basis.engine, "glp") ||
            isTRUE(spec$bernstein.basis.engine)
        )
    )

  if (lp.grad.owner.safe) {
    return(.np_indexhat_gradient_matrix(
      bws = bws,
      idx.train = idx.train,
      idx.eval = idx.eval
    ))
  }

  if (s == 1L) {
    fit_one <- function(ycol) {
      fit <- .npRmpi_with_local_regression(.np_regression_direct(
        bws = rbw,
        txdat = idx.train,
        tydat = ycol,
        exdat = idx.eval,
        gradients = TRUE,
        gradient.order = 1L
      ))
      fit$grad[, 1L]
    }

    if (identical(output, "apply")) {
      if (is.null(y))
        stop("argument 'y' is required when output='apply'")

      y <- .np_indexhat_numeric_y(y)
      if (nrow(y) != nrow(idx.train))
        stop("number of rows in 'y' must equal number of training rows")

      out <- vapply(
        seq_len(ncol(y)),
        function(j) fit_one(y[, j]),
        numeric(nrow(idx.eval))
      )

      dim(out) <- c(nrow(idx.eval), ncol(y))
      if (ncol(out) == 1L)
        return(as.vector(out[, 1L]))
      return(out)
    }

    neval <- nrow(idx.eval)
    ntrain <- nrow(idx.train)
    H <- matrix(NA_real_, nrow = neval, ncol = ntrain)
    for (j in seq_len(ntrain)) {
      yj <- numeric(ntrain)
      yj[j] <- 1.0
      H[, j] <- fit_one(yj)
    }
    return(H)
  }

  empty.state <- new.env(hash = FALSE, parent = emptyenv())
  empty.state$rows <- NULL
  fit_one <- function(ycol) {
    fit <- .npRmpi_with_local_regression(.np_regression_direct(
      bws = rbw,
      txdat = idx.train,
      tydat = ycol,
      exdat = idx.eval,
      gradients = FALSE,
      allow.empty.rows = isTRUE(allow.empty.rows) && identical(output, "apply")
    ))
    empty.state$rows <- .npreg_merge_empty_rows(empty.state$rows,
      attr(fit, ".np.empty.rows", exact = TRUE))
    fit$mean
  }

  if (identical(output, "matrix")) {
    neval <- nrow(idx.eval)
    ntrain <- nrow(idx.train)
    H <- matrix(NA_real_, nrow = neval, ncol = ntrain)
    for (j in seq_len(ntrain)) {
      yj <- numeric(ntrain)
      yj[j] <- 1.0
      H[, j] <- fit_one(yj)
    }
    return(H)
  }

  if (is.null(y))
    stop("argument 'y' is required when output='apply'")

  y <- .np_indexhat_numeric_y(y)
  if (nrow(y) != nrow(idx.train))
    stop("number of rows in 'y' must equal number of training rows")

  out <- matrix(0.0, nrow = nrow(idx.eval), ncol = ncol(y))
  for (j in seq_len(ncol(y)))
    out[, j] <- fit_one(y[, j])

  value <- if (ncol(out) == 1L) as.vector(out) else out
  if(!is.null(empty.state$rows)) attr(value, ".np.empty.rows") <- empty.state$rows
  value
}

.npscoef_make_regbw <- function(bws, zdat, bw = bws$bw) {
  .np_semihat_make_regbw_state(
    source = bws,
    xdat = zdat,
    ydat = rep.int(0.0, nrow(zdat)),
    bw = bw
  )
}

.npscoef_batch_zero_solve <- function(tyw, tww) {
  .Call(
    "C_np_npscoef_batch_zero_solve",
    tww,
    tyw,
    PACKAGE = "npRmpi"
  )
}

.npscoef_batch_project <- function(theta, Wz.eval) {
  .Call(
    "C_np_npscoef_batch_project",
    theta,
    Wz.eval,
    PACKAGE = "npRmpi"
  )
}

.npscoef_lp_state <- function(bws, tzdat, ezdat, leave.one.out = FALSE, where = "npscoef") {
  tzdat <- toFrame(tzdat)
  ezdat <- toFrame(ezdat)
  leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")
  spec <- .npscoef_canonical_spec(source = bws, zdat = tzdat, where = where)
  same.eval <- nrow(tzdat) == nrow(ezdat) &&
    ncol(tzdat) == ncol(ezdat) &&
    isTRUE(all.equal(tzdat, ezdat, check.attributes = FALSE))

  if (leave.one.out && !same.eval) {
    stop("leave.one.out=TRUE requires evaluation 'z' data to match training 'z' data")
  }

  state <- list(
    spec = spec,
    leave.one.out = leave.one.out
  )

  if (npIsCanonicalLp0Spec(spec, ncon = bws$ncon)) {
    # With omitted z the public model smooths on x and retains x metadata.
    dati <- bws[["zdati", exact = TRUE]]
    if (is.null(dati)) dati <- bws[["xdati", exact = TRUE]]
    state$z.train <- adjustLevels(tzdat, dati)
    state$z.eval <- if (leave.one.out) state$z.train else adjustLevels(ezdat, dati, allowNewCells = TRUE)
    return(state)
  }

  rbw <- .npscoef_make_regbw(bws = bws, zdat = tzdat)
  z.train <- adjustLevels(tzdat, rbw$xdati)
  z.eval <- if (leave.one.out) z.train else adjustLevels(ezdat, rbw$xdati, allowNewCells = TRUE)
  W.train <- W.lp(
    xdat = z.train,
    degree = spec$degree.engine,
    basis = spec$basis.engine,
    bernstein.basis = spec$bernstein.basis.engine
  )
  W.eval <- W.lp(
    xdat = z.train,
    exdat = if (leave.one.out) NULL else z.eval,
    degree = spec$degree.engine,
    basis = spec$basis.engine,
    bernstein.basis = spec$bernstein.basis.engine
  )
  neval <- nrow(z.eval)
  if (!is.matrix(W.eval))
    W.eval <- matrix(W.eval, nrow = neval)
  if (nrow(W.eval) != neval)
    W.eval <- matrix(W.eval, nrow = neval, byrow = FALSE)

  state$rbw <- rbw
  state$z.train <- z.train
  state$z.eval <- z.eval
  state$W.train <- W.train
  state$W.eval <- W.eval
  state
}

.npscoef_row_tensor_design <- function(X, Z) {
  X <- as.matrix(X)
  Z <- as.matrix(Z)
  if (nrow(X) != nrow(Z))
    stop("tensor design inputs must have the same number of rows", call. = FALSE)
  do.call(cbind, lapply(seq_len(ncol(X)), function(j) Z * X[, j]))
}

.npscoef_lp1_largeh_global_fit <- function(bws,
                                           tzdat,
                                           ezdat,
                                           W.train,
                                           tydat,
                                           u2 = NULL,
                                           leave.one.out = FALSE,
                                           where = "npscoef",
                                           solver,
                                           ksum_fun = .npscoef_npksum) {
  if (missing(solver) || !is.function(solver))
    stop("LP1 large-h global fit requires a solver function", call. = FALSE)
  if (!is.function(ksum_fun))
    stop("LP1 large-h global fit requires a ksum function", call. = FALSE)

  lp_state <- .npscoef_lp_state(
    bws = bws,
    tzdat = tzdat,
    ezdat = ezdat,
    leave.one.out = leave.one.out,
    where = where
  )
  spec <- lp_state$spec
  if (!identical(spec$regtype.engine, "lp") ||
      !identical(spec$basis.engine, "glp") ||
      isTRUE(spec$bernstein.basis.engine) ||
      any(as.integer(spec$degree.engine) != 1L)) {
    stop("LP1 large-h global fit called outside canonical degree-1 raw glp regime",
         call. = FALSE)
  }

  tensor.train <- .npscoef_row_tensor_design(W.train, lp_state$W.train)
  z.eval.one <- lp_state$z.eval[1L, , drop = FALSE]

  ytensor <- cbind(tydat, tensor.train)
  main.ks <- ksum_fun(
    txdat = lp_state$z.train,
    tydat = ytensor,
    weights = ytensor,
    exdat = z.eval.one,
    bws = lp_state$rbw,
    bandwidth.divide = TRUE
  )$ksum
  tyw <- as.double(main.ks[-1L, 1L, 1L])
  tww <- main.ks[-1L, -1L, 1L, drop = TRUE]

  solve.out <- solver(tyw, tww)
  theta <- as.double(solve.out$coef)
  theta.mat <- matrix(theta,
                      nrow = ncol(lp_state$W.eval),
                      ncol = ncol(W.train))
  coef <- t(lp_state$W.eval %*% theta.mat)

  out <- list(
    lp_state = lp_state,
    coef = coef,
    theta = theta,
    ridge = solve.out$ridge,
    invalid = solve.out[["invalid"]],
    tww = tww
  )

  if (!is.null(u2)) {
    out$s <- ksum_fun(
      txdat = lp_state$z.train,
      tydat = tensor.train,
      weights = tensor.train * as.double(u2),
      exdat = z.eval.one,
      bws = lp_state$rbw,
      bandwidth.divide = TRUE,
      kernel.pow = 2
    )$ksum[, , 1L, drop = TRUE]
  } else {
    out$s <- NULL
  }

  out
}

.npscoef_coefficient_projection_block <- function(state, first, last) {
  rows <- seq.int(first, last)
  # Unlike generic returned kernel weights, these share the normalized moment
  # units for fixed, generalized-NN and adaptive-NN bandwidths. This matters
  # whenever the accepted solve has a positive ridge.
  eval.rows <- if (state$global) 1L else rows
  # Borrow the actual moment producer's units, including compressed categorical
  # moments. Reconstructing via native kernel sums can normalize LR differently.
  kw <- if (isTRUE(state$profile.weights)) {
    profile.kw <- .np_regression_cat_profile_kernel_matrix(
      .np_cat_profile_code_matrix(state$z.eval[eval.rows, , drop = FALSE]),
      state$profile$train.profile.codes, state$profile$train.profile.dat,
      state$bws)
    t(profile.kw[, state$profile$train.id, drop = FALSE])
  } else .npscoef_npksum(bws = state$bws, txdat = state$z.train,
    exdat = state$z.eval[eval.rows, , drop = FALSE],
    bandwidth.divide = TRUE, return.kernel.weights = TRUE,
    .np.internal.bandwidth.divide.weights = TRUE)$kw
  H <- matrix(NA_real_, length(rows), nrow(state$design))
  q <- ncol(state$basis.eval)
  p <- ncol(state$design)
  for (ii in seq_along(rows)) {
    row <- rows[ii]
    if (row %in% state$invalid)
      next
    a <- state$tww[, , if (state$global) 1L else row]
    ridge <- state$ridge[row]
    projection <- numeric(p)
    projection[state$index * q + seq_len(q)] <- state$basis.eval[row, ]
    v <- as.vector(solve(t(a + diag(ridge, p)), projection))
    # Transpose the fitter's intercept RHS correction as well as its solve.
    if (ridge > 0)
      v[1L] <- v[1L] + npRidgeInterceptCorrection(ridge, v[1L], a[1L, 1L])
    H[ii, ] <- kw[, if (state$global) 1L else ii] *
      as.vector(state$design %*% v)
  }
  H
}

.npscoef_effective_weight_state <- function(bws, tzdat, ezdat, leave.one.out = FALSE) {
  state <- .npscoef_lp_state(
    bws = bws,
    tzdat = tzdat,
    ezdat = ezdat,
    leave.one.out = leave.one.out,
    where = "npscoefhat"
  )
  state$bws <- bws
  state$regtype <- if (npIsCanonicalLp0Spec(state$spec, ncon = bws$ncon))
    "lc"
  else
    state$spec$regtype.engine
  state
}

.npscoef_effective_weight_chunk_size <- function(ntrain, neval) {
  chunk.opt <- getOption("np.scoef.weight.chunk.size")
  if (!is.null(chunk.opt)) {
    chunk.opt <- as.integer(chunk.opt)[1L]
    if (is.na(chunk.opt) || chunk.opt < 1L)
      stop("option 'np.scoef.weight.chunk.size' must be a positive integer")
    return(min(as.integer(neval), chunk.opt))
  }

  target.bytes <- 32L * 1024L * 1024L
  chunk <- as.integer(floor(target.bytes / (8 * max(1L, as.integer(ntrain)))))
  if (!is.finite(chunk) || is.na(chunk) || chunk < 1L)
    chunk <- 1L
  min(as.integer(neval), max(1L, chunk))
}

.npscoef_effective_weight_chunk <- function(state, eval.indices, fitted.units = FALSE) {
  eval.indices <- as.integer(eval.indices)
  if (!length(eval.indices))
    return(matrix(0.0, nrow = nrow(state$z.train), ncol = 0L))
  if (anyNA(eval.indices) || any(!is.finite(eval.indices)) ||
      any(eval.indices < 1L) || any(eval.indices > nrow(state$z.eval))) {
    stop("invalid evaluation index for smooth-coefficient effective weights", call. = FALSE)
  }

  eval.rows <- state$z.eval[eval.indices, , drop = FALSE]
  bw.use <- if (identical(state$regtype, "lc")) state$bws else state$rbw
  kw <- .np_kernel_weights_direct(
    txdat = state$z.train,
    exdat = eval.rows,
    bws = bw.use,
    fitted.units = fitted.units,
    fold.rows = if (isTRUE(state$leave.one.out)) eval.indices else NULL,
    bandwidth.divide = TRUE,
    kernel.pow = 1.0
  )

  if (isTRUE(state$leave.one.out)) {
    for (jj in seq_along(eval.indices))
      kw[eval.indices[[jj]], jj] <- 0.0
  }

  if (identical(state$regtype, "lc"))
    return(kw)

  out <- matrix(0.0, nrow = nrow(kw), ncol = ncol(kw))
  for (jj in seq_along(eval.indices)) {
    ii <- eval.indices[[jj]]
    solve.out <- .npreghat_solve_eval(
      W = state$W.train,
      w.eval = state$W.eval[ii, ],
      k = kw[, jj],
      ridge.base = 0.0
    )
    if (is.null(solve.out)) {
      stop(sprintf("failed to solve smooth-coefficient effective-weight system at evaluation row %d", ii))
    }
    out[, jj] <- kw[, jj] * drop(state$W.train %*% solve.out$v)
  }

  out
}

.npscoef_hat_apply_chunk <- function(H.chunk, yy) {
  ans <- crossprod(H.chunk, yy)
  if (!is.matrix(ans))
    ans <- matrix(ans, ncol = ncol(yy))
  ans
}

npindexhat <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           exdat = txdat,
           y = NULL,
           output = c("matrix", "apply", "constraint"),
           s = 0L,
           fd.step = NULL,
           ...){

    .np_reject_unused_dots(list(...), "npindexhat")
    allow.empty.rows <- !missing(exdat)
    output <- match.arg(output)
    constraint.output <- identical(output, "constraint")
    operator.output <- if (constraint.output) "matrix" else output
    .np_semihat_require_class(bws, "sibandwidth", "npindexhat")
    if (!identical(output, "matrix"))
      y <- .np_hat_response(y, bws$ydati)
    if (is.null(y) && constraint.output)
      stop("argument 'y' is required when output='constraint'")
    if (!is.numeric(s) || length(s) != 1L || is.na(s) || !(s %in% c(0L, 1L)))
      stop("argument 's' must be 0 (fit) or 1 (index derivative)")
    s <- as.integer(s)
    if (!is.null(fd.step)) {
      fd.step <- as.double(fd.step)
      if (length(fd.step) != 1L || is.na(fd.step) || !is.finite(fd.step) || fd.step <= 0)
        stop("argument 'fd.step' must be a positive finite scalar")
    }

    txdat <- toFrame(txdat)
    exdat <- toFrame(exdat)

    npKernelBoundsCheckEval(exdat, bws$xdati$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")

    txdat <- adjustLevels(txdat, bws$xdati)
    exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)

    txm <- toMatrix(txdat)
    exm <- toMatrix(exdat)

    index.train <- as.vector(txm %*% bws$beta)
    index.eval <- as.vector(exm %*% bws$beta)

    idx.train <- data.frame(index = index.train)
    idx.eval <- data.frame(index = index.eval)
    spec <- .npindex_resolve_spec(bws, where = "npindexhat")

    if (npIsCanonicalLp0Spec(spec, ncon = 1L)) {
      H <- .np_indexhat_exact(
        bws = bws,
        idx.train = idx.train,
        idx.eval = idx.eval,
        y = y,
        output = operator.output,
        s = s, allow.empty.rows = allow.empty.rows && s == 0L
      )
      empty.rows <- attr(H, ".np.empty.rows", exact = TRUE)
      if (!is.null(empty.rows)) {
        attr(H, ".np.empty.rows") <- NULL
        den <- rep.int(1.0, length(empty.rows))
        den[empty.rows == 1L] <- NA_real_
        H <- .np_normalization_finish(H, den, "npindexhat")
      }
      if (constraint.output)
        return(.np_hat_constraint_from_matrix(H, y, "npindexhat"))
      return(H)
    }
    if (s == 1L) {
      H <- .np_indexhat_exact(
        bws = bws,
        idx.train = idx.train,
        idx.eval = idx.eval,
        y = y,
        output = operator.output,
        s = s
      )
      if (constraint.output)
        return(.np_hat_constraint_from_matrix(H, y, "npindexhat"))
      return(H)
    }
    if (!identical(bws$type, "fixed")) {
      H <- .np_indexhat_exact(
        bws = bws,
        idx.train = idx.train,
        idx.eval = idx.eval,
        y = y,
        output = operator.output,
        s = s
      )
      if (constraint.output)
        return(.np_hat_constraint_from_matrix(H, y, "npindexhat"))
      return(H)
    }

    if (s == 0L) {
      H <- .np_indexhat_core(
        bws = bws,
        idx.train = idx.train,
        idx.eval = idx.eval,
        y = y,
        output = operator.output,
        ridge = 0.0
      )
      if (constraint.output)
        return(.np_hat_constraint_from_matrix(H, y, "npindexhat"))
      return(H)
    }

    step <- if (is.null(fd.step)) {
      span <- diff(range(index.train))
      span.scale <- if (is.finite(span) && span > 0) span else 1.0
      max(1.0e-6, 1.0e-5 * span.scale)
    } else {
      fd.step <- as.double(fd.step)
      if (length(fd.step) != 1L || is.na(fd.step) || !is.finite(fd.step) || fd.step <= 0)
        stop("argument 'fd.step' must be a positive finite scalar")
      fd.step
    }
    if (is.na(step) || !is.finite(step) || step <= 0)
      stop("argument 'fd.step' must be a positive finite scalar")

    if (identical(operator.output, "matrix")) {
      H.plus <- .np_indexhat_core(
        bws = bws,
        idx.train = idx.train,
        idx.eval = data.frame(index = index.eval + step),
        output = "matrix",
        ridge = 0.0
      )
      H.minus <- .np_indexhat_core(
        bws = bws,
        idx.train = idx.train,
        idx.eval = data.frame(index = index.eval - step),
        output = "matrix",
        ridge = 0.0
      )
      H <- (H.plus - H.minus) / (2.0 * step)
      if (constraint.output)
        return(.np_hat_constraint_from_matrix(H, y, "npindexhat"))
      return(H)
    }

    if (is.null(y))
      stop("argument 'y' is required when output='apply'")

    out.plus <- .np_indexhat_core(
      bws = bws,
      idx.train = idx.train,
      idx.eval = data.frame(index = index.eval + step),
      y = y,
      output = "apply",
      ridge = 0.0
    )
    out.minus <- .np_indexhat_core(
      bws = bws,
      idx.train = idx.train,
      idx.eval = data.frame(index = index.eval - step),
      y = y,
      output = "apply",
      ridge = 0.0
    )
    (out.plus - out.minus) / (2.0 * step)
  }

.npRmpi_npplreghat_apply_fanout <- function(bws,
                                            txdat,
                                            tzdat,
                                            exdat,
                                            ezdat,
                                            y,
                                            x.train.num,
                                            x.eval.num,
                                            comm = 1L) {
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

  n <- nrow(txdat)
  m <- nrow(exdat)
  p <- ncol(txdat)
  yy <- as.matrix(y)
  work.size <- as.double(n) * as.double(m) * as.double(p + ncol(yy))
  min.work <- suppressWarnings(as.numeric(getOption("npRmpi.hat.operator.fanout.min.work", 2e7))[1L])
  if (!is.finite(min.work) || is.na(min.work) || min.work < 0)
    min.work <- 2e7
  if (work.size < min.work)
    return(NULL)

  tasks <- .npRmpi_hat_operator_row_tasks(neval = m, workers = workers)
  if (!length(tasks) || length(tasks) < 2L)
    return(NULL)

  pre <- .npRmpi_with_local_hat_helper({
    resx.train <- matrix(0.0, nrow = n, ncol = p)
    formation.error <- numeric(p)
    for (j in seq_len(p)) {
      xhat.train <- .np_plreghat_training_mean(bws$bw[[j + 1L]], tzdat, x.train.num[, j])
      resx.train[, j] <- x.train.num[, j] - as.vector(xhat.train)
      formation.error[j] <- .np_plreg_residual_formation_error(x.train.num[, j], xhat.train)
    }

    qrR <- qr(resx.train, tol = .Machine$double.eps)
    .np_plreg_check_residualized_rank(qrR, p, "npplreghat", formation.error)

    Hy.train <- .npreghat_complete(
      bws = bws$bw$yzbw,
      txdat = tzdat,
      y = yy,
      output = "apply"
    )
    if (!is.matrix(Hy.train))
      Hy.train <- matrix(Hy.train, ncol = ncol(yy))

    B <- qr.coef(qrR, yy - Hy.train)
    B
  })

  worker <- function(task) {
    old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
    old.ctx <- getOption("npRmpi.autodispatch.context", FALSE)
    options(npRmpi.autodispatch.disable = TRUE)
    options(npRmpi.autodispatch.context = TRUE)
    on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
    on.exit(options(npRmpi.autodispatch.context = old.ctx), add = TRUE)

    rows <- as.integer(task$rows)
    resx.eval <- matrix(0.0, nrow = length(rows), ncol = p)
    for (j in seq_len(p)) {
      xhat.eval <- .npreghat_complete(
        bws = bws$bw[[j + 1L]],
        txdat = tzdat,
        exdat = ezdat[rows, , drop = FALSE],
        y = x.train.num[, j],
        output = "apply"
      )
      resx.eval[, j] <- x.eval.num[rows, j] - as.vector(xhat.eval)
    }

    Hy.eval <- .npreghat_complete(
      bws = bws$bw$yzbw,
      txdat = tzdat,
      exdat = ezdat[rows, , drop = FALSE],
      y = yy,
      output = "apply"
    )
    if (!is.matrix(Hy.eval))
      Hy.eval <- matrix(Hy.eval, ncol = ncol(yy))

    out <- Hy.eval + resx.eval %*% pre
    if (!is.matrix(out))
      out <- matrix(out, nrow = length(rows), ncol = ncol(yy))
    out
  }

  .npRmpi_bootstrap_run_fanout(
    progress.unit = "row",
    tasks = tasks,
    worker = worker,
    ncol.out = ncol(yy),
    what = "npplreghat",
    progress.label = "npplreghat evaluation rows",
    profile.where = "npplreghat",
    comm = comm,
    prefer.local.single_worker = FALSE,
    master_local_chunk = TRUE,
    required.bindings = list(
      bws = bws,
      tzdat = tzdat,
      ezdat = ezdat,
      yy = yy,
      x.train.num = x.train.num,
      x.eval.num = x.eval.num,
      p = p,
      pre = pre
    )
  )
}

# A training regressor's fitted mean sets the scale of the partial-linear rank
# check. Applying reconstructed hat rows can lose exact polynomial reproduction.
.np_plreghat_training_mean <- function(bws, z, x) {
  if (.npreghat_fitted_capture_scope(bws) && !anyNA(z) && !anyNA(x)) {
    as.vector(.npRmpi_with_local_regression(
      .np_regression_direct(bws, z, x, local.mode = TRUE))$mean)
  } else {
    as.vector(.npreghat_complete(bws = bws, txdat = z, y = x, output = "apply"))
  }
}

npplreghat <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tzdat = stop("training data 'tzdat' missing"),
           exdat = txdat,
           ezdat = tzdat,
           y = NULL,
           output = c("apply", "matrix", "constraint"),
           ...){

    if (inherits(bws, "pljointbandwidth")) {
      .np_shape_guard(bws)
      if (missing(txdat)) txdat <- bws$training$x
      if (missing(tzdat)) tzdat <- bws$training$z
      return(.np_pljoint_public(.np_pljoint_hat(bws, txdat, tzdat, exdat, ezdat, y, match.arg(output), missing(ezdat), ...)))
    }
    .np_plreghat_core(bws, txdat, tzdat, exdat, ezdat, y, match.arg(output), ...,
                      component.order = NULL)
  }

.np_plreghat_core <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tzdat = stop("training data 'tzdat' missing"),
           exdat = txdat,
           ezdat = tzdat,
           y = NULL,
           output = c("apply", "matrix", "constraint"),
           ..., component = FALSE, component.order = NULL){

    .np_reject_unused_dots(list(...), "npplreghat")
    output <- match.arg(output)
    constraint.output <- identical(output, "constraint")
    matrix.output <- identical(output, "matrix") || constraint.output
    .np_semihat_require_class(bws, "plbandwidth", "npplreghat")
    if (!identical(output, "matrix"))
      y <- .np_hat_response(y, bws$ydati)
    txdat <- toFrame(txdat)
    tzdat <- toFrame(tzdat)
    exdat <- toFrame(exdat)
    ezdat <- toFrame(ezdat)

    if (nrow(txdat) != nrow(tzdat))
      stop("training data 'txdat' and 'tzdat' must have same number of rows")
    if (nrow(exdat) != nrow(ezdat))
      stop("evaluation data 'exdat' and 'ezdat' must have same number of rows")
    if (ncol(txdat) != ncol(exdat))
      stop("'txdat' and 'exdat' must have same number of columns")

    npKernelBoundsCheckEval(ezdat, bws$zdati$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")

    txdat <- adjustLevels(txdat, bws$xdati)
    exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
    tzdat <- adjustLevels(tzdat, bws$zdati)
    ezdat <- adjustLevels(ezdat, bws$zdati, allowNewCells = TRUE)

    if (is.null(y) && identical(output, "apply"))
      stop("argument 'y' is required when output='apply'")
    if (is.null(y) && constraint.output)
      stop("argument 'y' is required when output='constraint'")

    x.train.num <- matrix(0.0, nrow = nrow(txdat), ncol = ncol(txdat))
    x.eval.num <- matrix(0.0, nrow = nrow(exdat), ncol = ncol(txdat))

    for (j in seq_len(ncol(txdat))) {
      bw.xj <- bws$bw[[j + 1L]]
      if (is.factor(txdat[[j]])) {
        trj <- .np_regression_response_levels(txdat[, j, drop = FALSE], bw.xj$ydati)
        evj <- .np_regression_response_levels(exdat[, j, drop = FALSE], bw.xj$ydati, allowNewCells = TRUE)
        lev <- bws$bw[[j + 1L]]$ydati$all.dlev[[1L]]
        x.train.num[, j] <- lev[as.integer(trj[, 1L])]
        x.eval.num[, j] <- lev[as.integer(evj[, 1L])]
      } else {
        x.train.num[, j] <- as.double(txdat[[j]])
        x.eval.num[, j] <- as.double(exdat[[j]])
      }
    }

    n <- nrow(txdat)
    p <- ncol(txdat)
    m <- nrow(exdat)

    resx.train <- matrix(0.0, nrow = n, ncol = p)
    resx.eval <- matrix(0.0, nrow = m, ncol = p)
    formation.error <- numeric(p)

    if (matrix.output) {
      # Differentiate only evaluation smoothers. The training residualization
      # maps each weighted response to its own linear coefficients.
      eval.rows <- function(child) {
        if (!is.null(component.order))
          return(.np_shape_curve_rows(child, tzdat[[1L]], ezdat[[1L]], component.order))
        .npreghat_complete(bws = child, txdat = tzdat, exdat = ezdat, output = "matrix")
      }
      H.y.eval <- eval.rows(bws$bw$yzbw)

      for (j in seq_len(p)) {
        xhat.train <- .np_plreghat_training_mean(bws$bw[[j + 1L]], tzdat, x.train.num[, j])
        xhat.eval <- if (!is.null(component.order))
          drop(eval.rows(bws$bw[[j + 1L]]) %*% x.train.num[, j]) else as.vector(.npreghat_complete(
          bws = bws$bw[[j + 1L]],
          txdat = tzdat,
          exdat = ezdat, s = component.order,
          y = x.train.num[, j],
          output = "apply"
        ))

        resx.train[, j] <- x.train.num[, j] - xhat.train
        resx.eval[, j] <- if (component) -xhat.eval else x.eval.num[, j] - xhat.eval
        formation.error[j] <- .np_plreg_residual_formation_error(x.train.num[, j], xhat.train)
      }

      qrR <- qr(resx.train, tol = .Machine$double.eps)
      .np_plreg_check_residualized_rank(qrR, p, "npplreghat", formation.error)
      H.y.train <- .npreghat_complete(
        bws = bws$bw$yzbw,
        txdat = tzdat,
        output = "matrix"
      )
      H.y.train[] <- -H.y.train
      diag(H.y.train) <- diag(H.y.train) + 1.0
      A <- qr.coef(qrR, H.y.train)
      H <- H.y.eval + resx.eval %*% A
      if (constraint.output)
        return(.np_hat_constraint_from_matrix(H, y, "npplreghat"))
      return(H)
    }

    yy <- as.matrix(y)
    if (nrow(yy) != n)
      stop("number of rows in 'y' must equal number of training rows")

    fanout <- .npRmpi_npplreghat_apply_fanout(
      bws = bws,
      txdat = txdat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      y = yy,
      x.train.num = x.train.num,
      x.eval.num = x.eval.num
    )
    if (!is.null(fanout)) {
      if (ncol(fanout) == 1L)
        return(as.vector(fanout))
      response.names <- .npreghat_apply_colnames(yy)
      if (!identical(colnames(fanout), response.names))
        colnames(fanout) <- response.names
      return(fanout)
    }

    out <- .npRmpi_with_local_hat_helper({
      for (j in seq_len(p)) {
        xhat.train <- .np_plreghat_training_mean(bws$bw[[j + 1L]], tzdat, x.train.num[, j])
        xhat.eval <- .npreghat_complete(
          bws = bws$bw[[j + 1L]],
          txdat = tzdat,
          exdat = ezdat,
          y = x.train.num[, j],
          output = "apply"
        )
        resx.train[, j] <- x.train.num[, j] - as.vector(xhat.train)
        resx.eval[, j] <- x.eval.num[, j] - as.vector(xhat.eval)
        formation.error[j] <- .np_plreg_residual_formation_error(x.train.num[, j], xhat.train)
      }

      qrR <- qr(resx.train, tol = .Machine$double.eps)
      .np_plreg_check_residualized_rank(qrR, p, "npplreghat", formation.error)

      Hy.eval <- .npreghat_complete(
        bws = bws$bw$yzbw,
        txdat = tzdat,
        exdat = ezdat,
        y = yy,
        output = "apply"
      )
      if (!is.matrix(Hy.eval))
        Hy.eval <- matrix(Hy.eval, ncol = ncol(yy))

      Hy.train <- .npreghat_complete(
        bws = bws$bw$yzbw,
        txdat = tzdat,
        y = yy,
        output = "apply"
      )
      if (!is.matrix(Hy.train))
        Hy.train <- matrix(Hy.train, ncol = ncol(yy))

      B <- qr.coef(qrR, yy - Hy.train)

      Hy.eval + resx.eval %*% B
    })

    if (ncol(out) == 1L) as.vector(out) else out
  }

npscoefhat <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tzdat = NULL,
           exdat = txdat,
           ezdat = tzdat,
           y = NULL,
           output = c("matrix", "apply", "constraint"),
           ridge = 0.0,
           iterate = FALSE,
           leave.one.out = FALSE,
           ...){

    .np_reject_unused_dots(list(...), "npscoefhat")
    output <- match.arg(output)
    constraint.output <- identical(output, "constraint")
    .np_semihat_require_class(bws, "scbandwidth", "npscoefhat")
    if (!identical(output, "matrix"))
      y <- .np_hat_response(y, bws$ydati)
    iterate <- npValidateScalarLogical(iterate, "iterate")
    leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")
    ridge <- as.double(ridge)
    if (length(ridge) != 1L || is.na(ridge) || !is.finite(ridge) || ridge < 0)
      stop("argument 'ridge' must be a non-negative finite scalar")
    if (iterate)
      stop("iterate=TRUE is not supported in npscoefhat")

    miss.z <- missing(tzdat) || is.null(tzdat)

    txdat <- toFrame(txdat)
    if (miss.z)
      tzdat <- txdat
    else
      tzdat <- toFrame(tzdat)

    exdat <- toFrame(exdat)
    if (missing(ezdat) || is.null(ezdat))
      ezdat <- if (miss.z) exdat else tzdat
    else
      ezdat <- toFrame(ezdat)

    if (nrow(txdat) != nrow(tzdat))
      stop("'txdat' and 'tzdat' must have same number of training rows")
    if (nrow(exdat) != nrow(ezdat))
      stop("'exdat' and 'ezdat' must have same number of evaluation rows")
    if (ncol(txdat) != ncol(exdat))
      stop("'txdat' and 'exdat' must have same number of columns")

    npKernelBoundsCheckEval(ezdat, bws$zdati$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")

    txdat <- adjustLevels(txdat, bws$xdati)
    exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
    if (!miss.z) {
      tzdat <- adjustLevels(tzdat, bws$zdati)
      ezdat <- adjustLevels(ezdat, bws$zdati, allowNewCells = TRUE)
    }

    X.train <- toMatrix(txdat)
    X.eval <- toMatrix(exdat)

    W.train <- cbind(1.0, X.train)
    W.eval <- cbind(1.0, X.eval)

    n <- nrow(W.train)
    m <- nrow(W.eval)
    spec <- .npscoef_canonical_spec(source = bws, zdat = tzdat, where = "npscoefhat")

    if (is.null(y) && constraint.output)
      stop("argument 'y' is required when output='constraint'")

    cat.profile.eligible <-
      npIsCanonicalLp0Spec(spec, ncon = bws$ncon) &&
      !leave.one.out &&
      identical(bws$type, "fixed") &&
      npUseCategoricalCompress(ncon = bws$ncon,
                               ncat = bws$nuno + bws$nord) &&
      !miss.z &&
      isTRUE(bws$ncon == 0L) &&
      isTRUE((bws$nuno + bws$nord) > 0L)

    # Automatic regularization must use the fitted moment units. Preserve
    # the historical matrix units of an explicitly positive base ridge.
    fitted.units <- ridge == 0
    cat.profile.apply.eligible <- cat.profile.eligible && identical(output, "apply")
    profile.scale <- if (cat.profile.eligible)
      .np_regression_cat_profile_ridge_scale(tzdat, bws) else 1

    npscoefhat_cat_profile_apply <- function(yy) {
      train.codes <- .np_cat_profile_code_matrix(tzdat)
      eval.codes <- .np_cat_profile_code_matrix(ezdat)
      train.keys <- .np_cat_profile_keys(train.codes)
      profile.keys <- unique(train.keys)
      train.id <- match(train.keys, profile.keys)
      train.rep <- match(profile.keys, train.keys)
      train.profile.codes <- train.codes[train.rep, , drop = FALSE]
      train.profile.dat <- tzdat[train.rep, , drop = FALSE]
      G <- length(profile.keys)

      L.eval <- .np_regression_cat_profile_kernel_matrix(
        eval.codes = eval.codes,
        train.codes = train.profile.codes,
        xdat = train.profile.dat,
        bws = bws
      )

      p <- ncol(W.train)
      q <- ncol(yy)
      sww.profile <- matrix(0.0, nrow = G, ncol = p * p)
      wy.profile <- matrix(0.0, nrow = G, ncol = p * q)
      for (j in seq_len(p)) {
        for (k in seq_len(p)) {
          sww.profile[, (j - 1L) * p + k] <-
            .np_cat_profile_rowsum(W.train[, j] * W.train[, k],
                                   train.id, G)[, 1L]
        }
        for (k in seq_len(q)) {
          wy.profile[, (j - 1L) * q + k] <-
            .np_cat_profile_rowsum(W.train[, j] * yy[, k],
                                   train.id, G)[, 1L]
        }
      }

      sww.eval <- L.eval %*% sww.profile
      wy.eval <- L.eval %*% wy.profile
      out <- matrix(0.0, nrow = m, ncol = q)
      ridge.grid <- npRidgeSequenceFromBase(
        n.train = n,
        ridge.base = max(0.0, as.double(ridge)),
        cap = 1.0
      )
      # Profile moments retain unnormalised Li--Racine unordered weights while
      # the ordinary hat owner uses their normalised counterpart.  Convert the
      # additive ridge, not the fitted result, so both solve the same system.
      ridge.scale <- if (fitted.units) 1 else profile.scale
      for (ii in seq_len(m)) {
        XtWX <- matrix(sww.eval[ii, ], nrow = p, ncol = p, byrow = TRUE)
        rhs <- matrix(wy.eval[ii, ], nrow = p, ncol = q, byrow = TRUE)
        diag.loc <- cbind(seq_len(p), seq_len(p))
        XtWX.diag <- XtWX[diag.loc]
        solved <- FALSE
        for (ridge.try in ridge.grid) {
          A <- XtWX
          if (ridge.try > 0)
            A[diag.loc] <- XtWX.diag + ridge.try * ridge.scale
          v <- tryCatch(
            solve(t(A), matrix(W.eval[ii, ], ncol = 1L)),
            error = function(e) NULL
          )
          if (!is.null(v) && all(is.finite(v))) {
            if (ridge.try > 0)
              v[1L] <- v[1L] + npRidgeInterceptCorrection(
                ridge.try * ridge.scale, v[1L], XtWX.diag[1L])
            out[ii, ] <- drop(t(v) %*% rhs)
            solved <- TRUE
            break
          }
        }
        if (!solved)
          stop(sprintf("failed to solve local hat system at evaluation row %d", ii))
      }
      out
    }

    if (identical(output, "apply")) {
      if (is.null(y))
        stop("argument 'y' is required when output='apply'")
      yy <- as.matrix(y)
      if (nrow(yy) != n)
        stop("number of rows in 'y' must equal number of training rows")
      if (cat.profile.apply.eligible) {
        out <- npscoefhat_cat_profile_apply(yy)
        if (ncol(out) == 1L) return(as.vector(out))
        return(out)
      }
      out <- matrix(0.0, nrow = m, ncol = ncol(yy))

      if (npIsCanonicalLp0Spec(spec, ncon = bws$ncon)) {
        state <- .npscoef_effective_weight_state(
          bws = bws,
          tzdat = tzdat,
          ezdat = ezdat,
          leave.one.out = leave.one.out
        )
        chunk.size <- .npscoef_effective_weight_chunk_size(ntrain = n, neval = m)

        for (start in seq.int(1L, m, by = chunk.size)) {
          stopi <- min(m, start + chunk.size - 1L)
          idx <- seq.int(start, stopi)
          kw.chunk <- .npscoef_effective_weight_chunk(state, idx, fitted.units)
          if (fitted.units && profile.scale != 1)
            kw.chunk <- kw.chunk * profile.scale

          if (ncol(yy) > 1L) {
            for (jj in seq_along(idx)) {
              ii <- idx[[jj]]
              solve.out <- .npreghat_solve_eval(
                W = W.train,
                w.eval = W.eval[ii, ],
                k = kw.chunk[, jj],
                ridge.base = ridge,
                intercept.correction = TRUE
              )
              if (is.null(solve.out))
                stop(sprintf("failed to solve local hat system at evaluation row %d", ii))
              kw.chunk[, jj] <- kw.chunk[, jj] * drop(W.train %*% solve.out$v)
            }
            out[idx, ] <- .npscoef_hat_apply_chunk(H.chunk = kw.chunk, yy = yy)
          } else {
            for (jj in seq_along(idx)) {
              ii <- idx[[jj]]
              solve.out <- .npreghat_solve_eval(
                W = W.train,
                w.eval = W.eval[ii, ],
                k = kw.chunk[, jj],
                ridge.base = ridge,
                intercept.correction = TRUE
              )
              if (is.null(solve.out))
                stop(sprintf("failed to solve local hat system at evaluation row %d", ii))
              h.row <- kw.chunk[, jj] * drop(W.train %*% solve.out$v)
              out[ii, ] <- drop(crossprod(h.row, yy))
            }
          }
        }
      } else {
        lp_state <- .npscoef_lp_state(
          bws = bws,
          tzdat = tzdat,
          ezdat = ezdat,
          leave.one.out = leave.one.out,
          where = "npscoefhat"
        )
        tensor.train <- .npscoef_row_tensor_design(W.train, lp_state$W.train)
        tensor.eval <- .npscoef_row_tensor_design(W.eval, lp_state$W.eval)
        chunk.size <- .npscoef_effective_weight_chunk_size(ntrain = n, neval = m)

        for (start in seq.int(1L, m, by = chunk.size)) {
          stopi <- min(m, start + chunk.size - 1L)
          idx <- seq.int(start, stopi)
          kw.chunk <- .np_kernel_weights_direct(
            txdat = lp_state$z.train,
            exdat = lp_state$z.eval[idx, , drop = FALSE],
            bws = lp_state$rbw,
            fitted.units = fitted.units,
            fold.rows = if (leave.one.out) idx else NULL,
            bandwidth.divide = TRUE,
            kernel.pow = 1.0
          )

          if (leave.one.out) {
            for (jj in seq_along(idx))
              kw.chunk[idx[[jj]], jj] <- 0.0
          }

          if (ncol(yy) > 1L) {
            for (jj in seq_along(idx)) {
              ii <- idx[[jj]]
              solve.out <- .npreghat_solve_eval(
                W = tensor.train,
                w.eval = tensor.eval[ii, ],
                k = kw.chunk[, jj],
                ridge.base = ridge,
                intercept.correction = TRUE
              )
              if (is.null(solve.out))
                stop(sprintf("failed to solve smooth-coefficient local hat system at evaluation row %d", ii))
              kw.chunk[, jj] <- kw.chunk[, jj] * drop(tensor.train %*% solve.out$v)
            }
            out[idx, ] <- .npscoef_hat_apply_chunk(H.chunk = kw.chunk, yy = yy)
          } else {
            for (jj in seq_along(idx)) {
              ii <- idx[[jj]]
              solve.out <- .npreghat_solve_eval(
                W = tensor.train,
                w.eval = tensor.eval[ii, ],
                k = kw.chunk[, jj],
                ridge.base = ridge,
                intercept.correction = TRUE
              )
              if (is.null(solve.out))
                stop(sprintf("failed to solve smooth-coefficient local hat system at evaluation row %d", ii))
              h.row <- kw.chunk[, jj] * drop(tensor.train %*% solve.out$v)
              out[ii, ] <- drop(crossprod(h.row, yy))
            }
          }
        }
      }

      if (ncol(out) == 1L) return(as.vector(out))
      return(out)
    }

    H <- matrix(0.0, nrow = m, ncol = n)

    if (npIsCanonicalLp0Spec(spec, ncon = bws$ncon)) {
      state <- .npscoef_effective_weight_state(
        bws = bws,
        tzdat = tzdat,
        ezdat = ezdat,
        leave.one.out = leave.one.out
      )
      chunk.size <- .npscoef_effective_weight_chunk_size(ntrain = n, neval = m)

      for (start in seq.int(1L, m, by = chunk.size)) {
        stopi <- min(m, start + chunk.size - 1L)
        idx <- seq.int(start, stopi)
        kw.chunk <- .npscoef_effective_weight_chunk(state, idx, fitted.units)
        if (fitted.units && profile.scale != 1)
          kw.chunk <- kw.chunk * profile.scale

        for (jj in seq_along(idx)) {
          ii <- idx[[jj]]
          solve.out <- .npreghat_solve_eval(
            W = W.train,
            w.eval = W.eval[ii, ],
            k = kw.chunk[, jj],
            ridge.base = ridge,
            intercept.correction = TRUE
          )
          if (is.null(solve.out))
            stop(sprintf("failed to solve local hat system at evaluation row %d", ii))
          H[ii, ] <- kw.chunk[, jj] * drop(W.train %*% solve.out$v)
        }
      }
    } else {
      lp_state <- .npscoef_lp_state(
        bws = bws,
        tzdat = tzdat,
        ezdat = ezdat,
        leave.one.out = leave.one.out,
        where = "npscoefhat"
      )
      tensor.train <- .npscoef_row_tensor_design(W.train, lp_state$W.train)
      tensor.eval <- .npscoef_row_tensor_design(W.eval, lp_state$W.eval)
      chunk.size <- .npscoef_effective_weight_chunk_size(ntrain = n, neval = m)

      for (start in seq.int(1L, m, by = chunk.size)) {
        stopi <- min(m, start + chunk.size - 1L)
        idx <- seq.int(start, stopi)
        kw.chunk <- .np_kernel_weights_direct(
          txdat = lp_state$z.train,
          exdat = lp_state$z.eval[idx, , drop = FALSE],
          bws = lp_state$rbw,
          fitted.units = fitted.units,
          fold.rows = if (leave.one.out) idx else NULL,
          bandwidth.divide = TRUE,
          kernel.pow = 1.0
        )

        if (leave.one.out) {
          for (jj in seq_along(idx))
            kw.chunk[idx[[jj]], jj] <- 0.0
        }

        for (jj in seq_along(idx)) {
          ii <- idx[[jj]]
          solve.out <- .npreghat_solve_eval(
            W = tensor.train,
            w.eval = tensor.eval[ii, ],
            k = kw.chunk[, jj],
            ridge.base = ridge,
            intercept.correction = TRUE
          )
          if (is.null(solve.out))
            stop(sprintf("failed to solve smooth-coefficient local hat system at evaluation row %d", ii))
          H[ii, ] <- kw.chunk[, jj] * drop(tensor.train %*% solve.out$v)
        }
      }
    }

    if (constraint.output)
      return(.np_hat_constraint_from_matrix(H, y, "npscoefhat"))

    H
  }
