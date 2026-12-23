.np_regression_precision_scope <- function(bws) {
  identical(bws[["type",exact=TRUE]],"fixed") &&
    identical(bws[["ckertype",exact=TRUE]],"gaussian") &&
    identical(as.integer(bws[["ckerorder",exact=TRUE]]),2L) &&
    bws[["ncon",exact=TRUE]]>0L && bws[["nuno",exact=TRUE]]==0L && bws[["nord",exact=TRUE]]==0L
}

# Capture scope is distinct from the kernel-weight precision capability.
.npreghat_fitted_capture_scope <- function(bws) {
  .np_regression_precision_scope(bws) ||
    (identical(bws[["type",exact=TRUE]],"generalized_nn") &&
     bws[["ckertype",exact=TRUE]] %in% c("gaussian","epanechnikov","beta") &&
     identical(as.integer(bws[["ckerorder",exact=TRUE]]),2L) &&
     bws[["ncon",exact=TRUE]]>0L && bws[["nuno",exact=TRUE]]==0L &&
     bws[["nord",exact=TRUE]]==0L)
}

npreghat <-
  function(bws, ...){
  if (!missing(bws)) .np_shape_guard(bws)
    args <- .np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment(),
      data.roles = c("txdat", "y"), call = sys.call(), caller = parent.frame(),
      omit.subset = TRUE)

    if (!missing(bws)){
      # A fitted model owns a registered method; its call is not a bandwidth
      # constructor call. Keep ordinary S3 precedence for inherited classes.
      if (inherits(bws, "npregression"))
        UseMethod("npreghat", bws)
      if (is.recursive(bws)){
        if (length(args) && inherits(bws, "rbandwidth"))
          .np_check_saved_bandwidth_formula(bws, args, "npreghat")
        if (!is.null(bws$formula) && is.null(args$txdat))
          UseMethod("npreghat", bws$formula)
        else if (is.null(bws$call) && !is.null(bws[[".np.native.training", exact = TRUE]]) && is.null(args$txdat))
          return(npreghat.call(bws, ...))
        else if (!is.null(bws$call) && is.null(args$txdat))
          UseMethod("npreghat", bws$call)
        else if (!is.call(bws))
          UseMethod("npreghat", bws)
        else
          UseMethod("npreghat", NULL)
      } else {
        UseMethod("npreghat", NULL)
      }
    } else {
      UseMethod("npreghat", NULL)
    }
  }

# Reuse retained categorical coding only when the bandwidth owns that scale.
# Numeric operators accept numeric RHS storage, never implicit response codes.
.np_hat_response <- function(y, ydati) {
  if (is.null(y)) return(y)
  if (is.factor(y) && any(ydati[["iord", exact = TRUE]] |
                          ydati[["iuno", exact = TRUE]]))
    return(.np_plreg_numeric_response(y, ydati))
  numeric.storage <- is.numeric(y) && (is.integer(y) || is.double(y))
  if (is.data.frame(y))
    numeric.storage <- all(vapply(y, function(column)
      is.numeric(column) && (is.integer(column) || is.double(column)), logical(1L)))
  if (!numeric.storage)
    stop("hat response 'y' must have numeric (integer or double) storage; supply a numeric vector, matrix or data frame",
         call. = FALSE)
  y
}

.np_hat_constraint_from_matrix <- function(H, y, where) {
  if (is.null(y))
    stop(sprintf("argument 'y' is required when output='constraint' in %s", where),
         call. = FALSE)

  if (is.factor(y) || is.vector(y)) {
    y <- matrix(as.double(y), ncol = 1L)
  } else {
    y <- as.matrix(y)
  }

  if (ncol(y) != 1L)
    stop(sprintf("output='constraint' currently requires vector or one-column 'y' in %s", where),
         call. = FALSE)

  if (nrow(y) != ncol(H))
    stop(sprintf("length of 'y' must match the number of training columns in %s", where),
         call. = FALSE)

  t(H) * as.vector(y)
}

.npreghat_resolve_s <- function(s, deriv, ncon, con.names) {
  if (is.null(s)) {
    if (is.null(deriv)) {
      s <- integer(ncon)
    } else {
      s <- deriv
    }
  }

  if (!is.numeric(s) || anyNA(s) || any(!is.finite(s)) ||
      any(s < 0 | s > .Machine$integer.max) || any(s != floor(s)))
    stop("argument 's' must be a non-negative integer vector")

  if (!is.null(names(s))) {
    if (anyNA(names(s)) || any(!nzchar(names(s))) || anyDuplicated(names(s)) ||
        any(!names(s) %in% con.names))
      stop("names of 's' must uniquely identify continuous predictors")
    sout <- integer(ncon)
    names(sout) <- con.names
    sout[names(s)] <- s
    s <- sout
  } else if (ncon == 0L && !any(s > 0L)) {
    s <- integer(0)
  } else if (length(s) == 1L && ncon > 0L) {
    s <- c(s, rep.int(0L, ncon - 1L))
  }

  if (length(s) != ncon)
    stop("argument 's' must have length equal to the number of continuous predictors")

  as.integer(s)
}

.npreghat_operator_spec <- function(bws,
                                    degree = NULL,
                                    basis = NULL,
                                    bernstein.basis = NULL,
                                    s = NULL,
                                    deriv = NULL,
                                    con.names = NULL) {
  base.spec <- npValidatedConditionalRegSpec(
    bws,
    where = "npreghat",
    ncon.field = "ncon"
  )
  regtype <- base.spec$regtype
  ncon <- bws$ncon
  if (is.null(con.names) || length(con.names) != ncon) {
    con.names <- if (!is.null(bws$xnames)) {
      bws$xnames[which(bws$icon)]
    } else {
      paste0("continuous[", seq_len(ncon), "]")
    }
  }

  degree <- if (identical(regtype, "lp")) {
    npValidateGlpDegree(regtype = "lp",
                        degree = if (is.null(degree)) base.spec$degree else degree,
                        ncon = ncon)
  } else {
    base.spec$degree.engine
  }

  basis <- npValidateLpBasis(
    regtype = "lp",
    basis = if (is.null(basis)) base.spec$basis else basis
  )

  bernstein.basis <- npValidateGlpBernstein(
    regtype = "lp",
    bernstein.basis = if (is.null(bernstein.basis)) {
      base.spec$bernstein.basis
    } else {
      bernstein.basis
    }
  )

  s <- .npreghat_resolve_s(s = s, deriv = deriv, ncon = ncon, con.names = con.names)
  reg.spec <- npCanonicalConditionalRegSpec(
    regtype = regtype,
    basis = basis,
    degree = degree,
    bernstein.basis = bernstein.basis,
    ncon = ncon,
    where = "npreghat"
  )
  constant.basis <- npIsCanonicalLp0Spec(reg.spec, ncon = ncon)

  first.derivative.request <- (sum(s) == 1L) && all(s %in% c(0L, 1L))
  simple.operator.request <- (sum(s) == 0L) || first.derivative.request

  lp.degree0.lc.derivative.route <- identical(reg.spec$regtype.engine, "lp") &&
    first.derivative.request &&
    npGlpDegree0FirstDerivativeLcOk(
      regtype.engine = reg.spec$regtype.engine,
      degree.engine = reg.spec$degree.engine,
      gradient.order = rep.int(1L, ncon),
      ncon = ncon
    )

  if (identical(reg.spec$regtype.engine, "lp") &&
      any(s > reg.spec$degree.engine) &&
      !lp.degree0.lc.derivative.route) {
    stop("requested derivative order in 's' exceeds local polynomial degree")
  }

  direct.apply.compatible <- !identical(reg.spec$regtype.engine, "lp") ||
    (!any(s > 0L) && all(reg.spec$degree.engine <= 1L)) ||
    lp.degree0.lc.derivative.route ||
    (any(s > 0L) && all(reg.spec$degree.engine == 1L))

  lc.derivative.exact.route <- constant.basis &&
    first.derivative.request

  list(
    regtype = regtype,
    ncon = ncon,
    degree = degree,
    basis = basis,
    bernstein.basis = bernstein.basis,
    s = s,
    reg.spec = reg.spec,
    constant.basis = constant.basis,
    first.derivative.request = first.derivative.request,
    simple.operator.request = simple.operator.request,
    lp.degree0.lc.derivative.route = lp.degree0.lc.derivative.route,
    direct.apply.compatible = direct.apply.compatible,
    lc.derivative.exact.route = lc.derivative.exact.route
  )
}

.npreghat_native_apply_candidate <- function(bws, output, y, regtype.engine, degree,
                                             basis, bernstein.basis, s,
                                             leave.one.out) {
  base.candidate <- identical(output, "apply") &&
    !is.null(y) &&
    is.matrix(y) &&
    ncol(y) > 1L &&
    !isTRUE(leave.one.out) &&
    length(s) > 0L &&
    isTRUE(any(bws[["icon", exact = TRUE]]))

  if (!base.candidate)
    return(FALSE)

  identical(bws[["ckertype", exact = TRUE]], "beta") &&
    (
      sum(s) == 0L ||
        (any(as.integer(degree) > 0L) &&
         sum(s) == 1L && all(s %in% c(0L, 1L)))
    )
}

.npreghat_native_lp_mean_capability <- function(bws, regtype.engine, degree,
                                                basis, bernstein.basis,
                                                s, leave.one.out) {
  !isTRUE(leave.one.out) &&
    identical(regtype.engine, "lp") &&
    !identical(bws[["ckertype", exact = TRUE]], "beta") &&
    !npRegressionHasExtendedNn(bws) &&
    as.character(bws[["type", exact = TRUE]]) %in% c("fixed", "generalized_nn") &&
    isTRUE(any(bws[["icon", exact = TRUE]])) &&
    length(degree) == as.integer(bws[["ncon", exact = TRUE]]) &&
    any(as.integer(degree) > 0L) &&
    basis %in% c("glp", "additive", "tensor") &&
    is.logical(bernstein.basis) && length(bernstein.basis) == 1L &&
    !is.na(bernstein.basis) &&
    length(s) == as.integer(bws[["ncon", exact = TRUE]]) &&
    !any(as.integer(s) > 0L)
}

.npreghat_native_loo_capability <- function(bws, regtype.engine, degree, basis,
                                            bernstein.basis, s,
                                            leave.one.out) {
  isTRUE(leave.one.out) &&
    regtype.engine %in% c("lc", "lp") &&
    !identical(bws[["ckertype", exact = TRUE]], "beta") &&
    !npRegressionHasExtendedNn(bws) &&
    as.character(bws[["type", exact = TRUE]]) %in%
      c("fixed", "generalized_nn", "adaptive_nn") &&
    isTRUE(any(bws[["icon", exact = TRUE]])) &&
    length(degree) == as.integer(bws[["ncon", exact = TRUE]]) &&
    basis %in% c("glp", "additive", "tensor") &&
    is.logical(bernstein.basis) && length(bernstein.basis) == 1L &&
    !is.na(bernstein.basis) &&
    length(s) == as.integer(bws[["ncon", exact = TRUE]]) &&
    !any(as.integer(s) > 0L)
}

.npreghat_native_matrix_candidate <- function(bws, output, regtype.engine, degree,
                                              basis, bernstein.basis, s,
                                              leave.one.out) {
  output %in% c("matrix", "constraint") &&
    .npreghat_native_lp_mean_capability(
      bws = bws,
      regtype.engine = regtype.engine,
      degree = degree,
      basis = basis,
      bernstein.basis = bernstein.basis,
      s = s,
      leave.one.out = leave.one.out
    )
}

.npreghat_native_lp_mean_apply_candidate <- function(
    bws, output, y, regtype.engine, degree, basis, bernstein.basis, s,
    leave.one.out) {
  identical(output, "apply") &&
    is.matrix(y) &&
    ncol(y) >= 1L &&
    .npreghat_native_lp_mean_capability(
      bws = bws,
      regtype.engine = regtype.engine,
      degree = degree,
      basis = basis,
      bernstein.basis = bernstein.basis,
      s = s,
      leave.one.out = leave.one.out
    )
}

# Internal consumers require a complete finite operator, even at external rows.
.npreghat_complete <- function(...) {
  npreghat(..., .np.require.finite = TRUE)
}

.npreghat_finish_empty_rows <- function(value, empty.rows = NULL, defer = FALSE) {
  if (is.null(empty.rows))
    return(value)
  if (defer) {
    attr(value, ".np.empty.rows") <- empty.rows
    return(value)
  }
  # Worker initialization options are not a rank certificate. These local
  # communicator queries occur only when publishing an undefined-row result.
  comm <- if (mpi.comm.size(1L) > 0L) 1L else 0L
  if (mpi.comm.rank(comm) != 0L)
    return(value)
  rows <- which(empty.rows == 1L)
  .np_warning(sprintf(
    "npreghat: all computed kernel weights are zero at %d external evaluation row(s) (%s%s); returning NA for those rows",
    length(rows), paste(utils::head(rows, 8L), collapse = ", "),
    if (length(rows) > 8L) ", ..." else ""), call. = FALSE)
  value
}

.npreghat_native_ridge_used <- function(H, neval, where, empty.rows = NULL) {
  ridge.used <- attr(H, "ridge.used", exact = TRUE)
  valid.shape <- is.double(ridge.used) && length(ridge.used) == neval
  valid <- if (valid.shape) is.finite(ridge.used) & ridge.used >= 0 else FALSE
  if (valid.shape && !is.null(empty.rows))
    valid[empty.rows == 1L] <- is.na(ridge.used[empty.rows == 1L])
  if (!valid.shape || !all(valid)) {
    stop(sprintf("invalid canonical ridge transcript in %s", where),
         call. = FALSE)
  }
  ridge.used
}

.npreghat_apply_colnames <- function(y) {
  colnames(y)
}

.npreghat_native_apply_strategy <- function(ntrain, neval, nrhs) {
  h.mb <- as.numeric(ntrain) * as.numeric(neval) * 8.0 / 1024^2
  threshold.mb <- getOption("np.npreghat.apply.memory.threshold.mb", 64.0)
  threshold.mb <- suppressWarnings(as.numeric(threshold.mb)[1L])
  if (!is.finite(threshold.mb))
    return("matrix")
  if (is.na(threshold.mb))
    threshold.mb <- 64.0
  if (h.mb < threshold.mb)
    return("matrix")
  "direct"
}

.npreghat_solve_eval <- function(W, w.eval, k, ridge.base,
                                  intercept.correction = FALSE,
                                  canonical.lp = FALSE,
                                  allow.empty.rows = FALSE) {
  XtWX <- crossprod(W, W * k)
  p <- nrow(XtWX)
  if (canonical.lp && ridge.base == 0 && p > 1L) {
    if (any(!is.finite(XtWX)) || any(!is.finite(w.eval)) || any(!is.finite(k)))
      stop("LP solve failed in R hat-matrix path: non-finite system")
    support <- min(p, sum(k != 0.0))
    if (allow.empty.rows && support == 0L)
      return(list(v = rep.int(NA_real_, p), ridge = NA_real_, empty = TRUE))
    return(.Call("C_np_lp_adjoint_prepared_ridge", XtWX, as.double(w.eval),
                 as.integer(nrow(W)), as.integer(support), PACKAGE = "npRmpi"))
  }
  diag.loc <- cbind(seq_len(p), seq_len(p))
  XtWX.diag <- XtWX[diag.loc]
  ridge.grid <- npRidgeSequenceFromBase(
    n.train = nrow(W),
    ridge.base = max(0.0, as.double(ridge.base)),
    cap = 1.0
  )
  ridge <- ridge.grid[1L]
  solved <- FALSE

  if (p == 1L) {
    for (ridge.try in ridge.grid) {
      denominator <- XtWX.diag[1L] + ridge.try
      v <- w.eval[1L] / denominator
      if (is.finite(denominator) && is.finite(v)) {
        if (intercept.correction && ridge.try > 0)
          v <- v + npRidgeInterceptCorrection(ridge.try, v, XtWX.diag[1L])
        return(list(v = v, ridge = ridge.try))
      }
    }
    return(NULL)
  }

  for (ridge.try in ridge.grid) {
    ridge <- ridge.try
    A <- XtWX
    if (ridge > 0)
      A[diag.loc] <- XtWX.diag + ridge

    v <- tryCatch(
      drop(solve(t(A), matrix(w.eval, ncol = 1L))),
      error = function(e) NULL
    )

    if (!is.null(v) && all(is.finite(v))) {
      solved <- TRUE
      break
    }
  }

  if (!solved)
    return(NULL)

  if (intercept.correction && ridge > 0)
    v[1L] <- v[1L] + npRidgeInterceptCorrection(ridge, v[1L], XtWX.diag[1L])
  list(v = v, ridge = ridge)
}

# Replay the fitted owner's accepted rows, without residual/SE preparation.
# Apply consumes tiles; only matrix/constraint requests retain the full hat.
.npreghat_fitted_capture <- function(bws, txdat, exdat, s, y=NULL,
                                     apply=FALSE, allow.empty.rows=FALSE) {
  training <- is.null(exdat)
  evaluation <- if(training) txdat else exdat
  n <- nrow(txdat); m <- nrow(evaluation)
  direction <- which(s>0L)
  order <- rep.int(1L,bws$ncon)
  if(length(direction)) order[direction] <- s[direction]
  captured <- .np_plot_lsq_gradient_projection(bws,txdat,numeric(n),evaluation,
    gradient.order=order,capture.gradient=TRUE,allow.empty.rows=allow.empty.rows,
    capture.mean.only=!length(direction),training=training)
  projection <- captured$fit.projection
  width <- ncol(projection[[1L]])
  constant <- isTRUE(projection[[3L]])
  empty <- captured$empty.rows
  valid <- if(is.null(empty)) seq_len(m) else which(empty==0L)
  # The public hat has no plot allocation ceiling. Geometry and tile sizes are
  # checked by their owners; R handles output allocation and length overflow.
  budget <- .Machine$double.xmax
  if (!constant) {
    geometry <- .np_plot_lsq_gate_geometry(bws,txdat,evaluation,max.bytes=budget)
    if(identical(bws[['type',exact=TRUE]],'fixed'))
      attr(geometry,'.np.fit.gate') <- captured$gate
  }
  rows <- max(1L,min(m,floor((4*1024^2)/(16*as.double(n)))))
  if(apply && is.null(y)) stop("argument 'y' is required when output='apply'")
  out <- matrix(NA_real_,m,if(apply)ncol(y) else n)
  projected.y <- if(constant && apply) crossprod(projection[[1L]],y) else NULL
  if(length(valid)) for(start in seq.int(1L,length(valid),by=rows)) {
    index <- valid[start:min(length(valid),start+rows-1L)]
    P <- if(length(direction))
      .np_plot_projection_slice(captured$gradient.projection,index,
        (direction-1L)*width+seq_len(width)) else
      .np_plot_projection_slice(projection[[2L]],index)
    if(constant && apply) {
      out[index,] <- P %*% projected.y
      next
    }
    if(!constant) attr(P,'.np.fit.accepted') <- TRUE
    weights <- if(constant) NULL else if(identical(bws[["ckertype",exact=TRUE]],"beta"))
      .np_plot_lsq_beta_moment_weights(bws,txdat,numeric(n),projection[[1L]],
        ex=if(training)NULL else evaluation,index=index,max.bytes=budget) else
      .np_plot_lsq_gate_weights(bws,geometry,index,training=training,max.bytes=budget)
    block <- .Call('C_np_plot_projection_apply',projection[[1L]],P,weights,PACKAGE='npRmpi')
    out[index,] <- if(apply)block%*%y else block
  }
  attr(out,'ridge.used') <- captured$ridge
  if(!is.null(empty) && any(empty!=0L)) attr(out,'.np.empty.rows') <- empty
  out
}

.npreghat_exact_matrix_from_core <- function(bws, txdat, exdat = NULL, s = NULL, allow.empty.rows = FALSE,
                                             capture.ridge = FALSE) {
  miss.ex <- is.null(exdat)
  neval <- if (miss.ex) nrow(txdat) else nrow(exdat)
  ntrain <- nrow(txdat)
  H <- matrix(NA_real_, nrow = neval, ncol = ntrain)
  if (is.null(s))
    s <- integer(bws$ncon)

  want.grad <- length(s) > 0L && any(s > 0L)
  target.col <- NULL
  if (want.grad) {
    if (!(sum(s) == 1L && all(s %in% c(0L, 1L))))
      stop("exact direct hat matrix supports only mean and first derivatives")
    target.cont <- which(s == 1L)
    target.col <- which(bws$icon)[target.cont]
  }

  empty.rows <- NULL
  fit_one <- function(ycol) {
    direct.args <- list(
      bws = bws,
      txdat = txdat,
      tydat = ycol,
      exdat = exdat,
      gradients = want.grad,
      gradient.order = 1L,
      allow.empty.rows = allow.empty.rows
    )
    fit <- .npRmpi_with_local_regression(do.call(.np_regression_direct, direct.args))
    flags <- attr(fit, ".np.empty.rows", exact = TRUE)
    if (!is.null(flags))
      empty.rows <<- if (is.null(empty.rows)) flags else pmax(empty.rows, flags)
    if (is.null(target.col)) {
      fit$mean
    } else {
      fit$grad[, target.col]
    }
  }

  columns <- seq_len(ntrain)
  if (capture.ridge) {
    # Ridge depends on the design. Retain it from the first indicator fit
    # while preserving the fitted response coefficients for every donor.
    y1 <- numeric(ntrain)
    y1[1L] <- 1
    captured <- .npRmpi_with_local_regression(.np_plot_lsq_gradient_projection(
      bws, txdat, y1, if (miss.ex) txdat else exdat, gradient.order = 1L,
      capture.gradient = TRUE, allow.empty.rows = allow.empty.rows, training = miss.ex))
    H[, 1L] <- captured$gradient[, target.col]
    attr(H, "ridge.used") <- captured$ridge
    if (any(captured$empty.rows != 0L)) empty.rows <- captured$empty.rows
    columns <- columns[-1L]
  }
  for (j in columns) {
    yj <- numeric(ntrain)
    yj[j] <- 1.0
    H[, j] <- fit_one(yj)
  }

  if (!is.null(empty.rows)) attr(H, ".np.empty.rows") <- empty.rows
  H
}

.np_lc_hat_normalize <- function(kw, denominator) {
  .Call(
    "C_np_lc_hat_normalize",
    kw,
    denominator,
    PACKAGE = "npRmpi"
  )
}

.npreghat_exact_lc_matrix_from_kernel_weights <- function(bws, txdat, exdat = NULL,
                                                               allow.empty.rows = FALSE) {
  beta.kernel <- identical(bws[["ckertype", exact = TRUE]], "beta")
  kw <- .np_kernel_weights_direct(
    bws = bws,
    txdat = txdat,
    exdat = exdat,
    leave.one.out = FALSE,
    bandwidth.divide = !beta.kernel,
    kernel.pow = 1.0
  )

  denom <- colSums(kw)
  empty.rows <- NULL
  if (allow.empty.rows) {
    zero <- which(is.finite(denom) & denom == 0.0)
    if (length(zero)) {
      empty.rows <- integer(length(denom))
      empty.rows[zero] <- vapply(zero, function(j)
        as.integer(all(is.finite(kw[, j])) && all(kw[, j] == 0.0)), integer(1L))
      if (!any(empty.rows)) empty.rows <- NULL
    }
  }
  denom[!is.finite(denom) | denom == 0.0] <- NA_real_
  out <- .np_lc_hat_normalize(kw, denom)
  if (!is.null(empty.rows)) attr(out, ".np.empty.rows") <- empty.rows
  out
}

.npreghat_exact_lc_derivative_matrix_from_npksum_chunked <- function(bws,
                                                                     txdat,
                                                                     exdat = NULL,
                                                                     s) {
  no.ex <- is.null(exdat)
  txdat <- toFrame(txdat)
  if (!no.ex) {
    exdat <- toFrame(exdat)
    if (!(txdat %~% exdat))
      stop("'txdat' and 'exdat' are not similar data frames!")
  }

  target.cont <- which(s == 1L)
  if (length(target.cont) != 1L)
    stop("lc derivative hat matrix requires exactly one continuous first derivative")

  eval.data <- if (no.ex) txdat else exdat
  ntrain <- nrow(txdat)
  neval <- nrow(eval.data)
  beta.kernel <- identical(bws[["ckertype", exact = TRUE]], "beta")
  if (beta.kernel && bws$ckerorder == 2L && ncol(txdat) == 1L &&
      bws$type %in% c("generalized_nn", "adaptive_nn"))
    attr(bws, "np.lc.nn.derivative") <- TRUE

  if (identical(bws$type, "adaptive_nn")) {
    args <- list(
      bws = bws,
      txdat = txdat,
      exdat = if (no.ex) txdat else eval.data,
      bandwidth.divide = !beta.kernel,
      .np.internal.bandwidth.divide.weights = !beta.kernel,
      return.kernel.weights = TRUE,
      return.derivative.kernel.weights = TRUE,
      permutation.operator = "derivative"
    )
    out <- if (beta.kernel) {
      suppressWarnings(.npksum_closed_values(args))
    } else {
      .npksum_closed_values(args)
    }

    kw <- out$kw
    pkw <- out$p.kw
    if (is.null(kw) || is.null(pkw))
      stop("adaptive lc derivative hat matrix requires kernel weights and derivative kernel weights")

    if (!is.matrix(kw))
      kw <- matrix(kw, nrow = ntrain, ncol = neval)

    if (length(dim(pkw)) == 3L) {
      pkw <- pkw[, , target.cont, drop = TRUE]
    } else {
      pkw <- as.matrix(pkw)
    }

    # The derivative slice is training rows by evaluation points, even for one query.
    if (!is.matrix(pkw))
      pkw <- matrix(pkw, nrow = ntrain, ncol = neval)

    sk <- as.vector(out$ksum)
    dsk <- out$p.ksum
    if (length(dim(dsk)) == 3L) {
      dsk <- dsk[, 1L, target.cont, drop = TRUE]
    } else if (is.matrix(dsk)) {
      dsk <- dsk[, target.cont, drop = TRUE]
    } else if (neval == 1L && length(dsk) == bws$ncon) {
      dsk <- dsk[[target.cont]]
    }
    dsk <- as.vector(dsk)

    H <- t(
      sweep(pkw, 2L, sk, "/") -
      sweep(kw, 2L, dsk / (sk^2), "*")
    )
    if (beta.kernel) {
      undefined.rows <- !is.finite(sk) | !is.finite(dsk) |
        apply(!is.finite(pkw), 2L, any)
      if (any(undefined.rows)) {
        H[undefined.rows, ] <- NA_real_
        warning(sprintf(
          "beta derivative hat matrix contains %d undefined endpoint row(s)",
          sum(undefined.rows)
        ), call. = FALSE)
      }
    }
    return(H)
  }

  if (identical(bws$type, "fixed")) {
    eval.chunk.size <- min(256L, neval)
    H <- matrix(0.0, nrow = neval, ncol = ntrain)
    undefined.rows <- rep.int(FALSE, neval)
    use.tree <- identical(
      npDoTreeOrCategoricalCompress(
        ncon = bws$ncon,
        ncat = bws$nuno + bws$nord,
        bws = bws
      ),
      DO_TREE_YES
    )
    epan.tree <- use.tree && identical(
      bws[["ckertype", exact = TRUE]],
      "epanechnikov"
    )
    uniform.kernel <- identical(
      bws[["ckertype", exact = TRUE]],
      "uniform"
    )
    uniform.warning <- unname(.np_io_prefix_text(
      "ignoring kernel order specified with uniform kernel type"
    ))
    call_npksum <- function(args) {
      if (uniform.kernel && use.tree) {
        old.tree.option <- options(np.tree = FALSE)
        on.exit(options(old.tree.option), add = TRUE)
      }
      if (!uniform.kernel)
        return(.npksum_closed_values(args))
      withCallingHandlers(
        .npksum_closed_values(args),
        warning = function(w) {
          if (identical(conditionMessage(w), uniform.warning))
            invokeRestart("muffleWarning")
        }
      )
    }

    h <- as.double(.np_physical_bandwidth(bws)[bws$icon])
    dband <- 1.0
    p.dband <- 1.0
    for (j in seq_along(h)) {
      dband <- dband * h[[j]]
      p.dband <- p.dband * if (j == target.cont) h[[j]]^2 else h[[j]]
    }
    if (beta.kernel) {
      dband <- 1.0
      p.dband <- 1.0
    }

    for (start in seq.int(1L, neval, by = eval.chunk.size)) {
      rows <- seq.int(start, min(neval, start + eval.chunk.size - 1L))
      eval.chunk <- eval.data[rows, , drop = FALSE]

      if (epan.tree) {
        normal.args <- list(
          bws = bws,
          txdat = txdat,
          exdat = eval.chunk,
          bandwidth.divide = TRUE,
          return.kernel.weights = TRUE,
          operator = rep.int("normal", ncol(txdat))
        )
        derivative.operator <- rep.int("normal", ncol(txdat))
        derivative.operator[which(bws$icon)[target.cont]] <- "derivative"
        derivative.args <- list(
          bws = bws,
          txdat = txdat,
          exdat = eval.chunk,
          bandwidth.divide = TRUE,
          return.kernel.weights = TRUE,
          operator = derivative.operator
        )
        normal.out <- call_npksum(normal.args)
        derivative.out <- call_npksum(derivative.args)
        kw <- normal.out$kw / dband
        pkw <- derivative.out$kw / p.dband
        sk <- as.vector(normal.out$ksum)
        dsk <- as.vector(derivative.out$ksum)
      } else {
        args <- list(
          bws = bws,
          txdat = txdat,
          exdat = eval.chunk,
          bandwidth.divide = !beta.kernel,
          return.kernel.weights = TRUE,
          return.derivative.kernel.weights = TRUE,
          permutation.operator = "derivative"
        )
        out <- if (beta.kernel) {
          suppressWarnings(.npksum_closed_values(args))
        } else {
          call_npksum(args)
        }
        kw <- out$kw
        pkw <- out$p.kw
        if (!is.matrix(kw))
          kw <- matrix(kw, nrow = ntrain, ncol = length(rows))
        if (length(dim(pkw)) == 3L) {
          pkw <- pkw[, , target.cont, drop = TRUE]
        } else {
          pkw <- as.matrix(pkw)
        }
        if (!is.matrix(pkw))
          pkw <- matrix(pkw, nrow = ntrain, ncol = length(rows))
        kw <- kw / dband
        pkw <- pkw / p.dband
        if (beta.kernel || use.tree) {
          sk <- as.vector(out$ksum)
          dsk <- out$p.ksum
          if (length(dim(dsk)) == 3L) {
            dsk <- dsk[, 1L, target.cont, drop = TRUE]
          } else if (is.matrix(dsk)) {
            dsk <- dsk[, target.cont, drop = TRUE]
          } else if (length(rows) == 1L && length(dsk) == bws$ncon) {
            dsk <- dsk[[target.cont]]
          }
          dsk <- as.vector(dsk)
        } else {
          sk <- colSums(kw)
          dsk <- colSums(pkw)
        }
      }

      H[rows, ] <- t(
        sweep(pkw, 2L, sk, "/") -
          sweep(kw, 2L, dsk / (sk^2), "*")
      )
      if (beta.kernel) {
        undefined.rows[rows] <- !is.finite(sk) | !is.finite(dsk) |
          apply(!is.finite(pkw), 2L, any)
      }
    }

    if (beta.kernel && any(undefined.rows)) {
      H[undefined.rows, ] <- NA_real_
      warning(sprintf(
        "beta derivative hat matrix contains %d undefined endpoint row(s)",
        sum(undefined.rows)
      ), call. = FALSE)
    }
    return(H)
  }

  if (identical(bws$type, "generalized_nn") &&
      !identical(bws[["ckertype", exact = TRUE]], "uniform")) {
    eval.chunk.size <- min(256L, neval)
    H <- matrix(0.0, nrow = neval, ncol = ntrain)
    undefined.rows <- rep.int(FALSE, neval)
    use.tree <- identical(
      npDoTreeOrCategoricalCompress(
        ncon = bws$ncon,
        ncat = bws$nuno + bws$nord,
        bws = bws
      ),
      DO_TREE_YES
    )
    epan.tree <- use.tree && identical(
      bws[["ckertype", exact = TRUE]],
      "epanechnikov"
    )
    uniform.kernel <- identical(
      bws[["ckertype", exact = TRUE]],
      "uniform"
    )
    uniform.warning <- unname(.np_io_prefix_text(
      "ignoring kernel order specified with uniform kernel type"
    ))
    call_npksum <- function(args) {
      if (uniform.kernel && use.tree) {
        old.tree.option <- options(np.tree = FALSE)
        on.exit(options(old.tree.option), add = TRUE)
      }
      if (!uniform.kernel)
        return(.npksum_closed_values(args))
      withCallingHandlers(
        .npksum_closed_values(args),
        warning = function(w) {
          if (identical(conditionMessage(w), uniform.warning))
            invokeRestart("muffleWarning")
        }
      )
    }

    for (start in seq.int(1L, neval, by = eval.chunk.size)) {
      rows <- seq.int(start, min(neval, start + eval.chunk.size - 1L))
      eval.chunk <- eval.data[rows, , drop = FALSE]

      if (epan.tree) {
        normal.args <- list(
          bws = bws,
          txdat = txdat,
          exdat = eval.chunk,
          bandwidth.divide = TRUE,
          return.kernel.weights = TRUE,
          .np.internal.bandwidth.divide.weights = TRUE,
          operator = rep.int("normal", ncol(txdat))
        )
        derivative.operator <- rep.int("normal", ncol(txdat))
        derivative.operator[which(bws$icon)[target.cont]] <- "derivative"
        derivative.args <- list(
          bws = bws,
          txdat = txdat,
          exdat = eval.chunk,
          bandwidth.divide = TRUE,
          return.kernel.weights = TRUE,
          .np.internal.bandwidth.divide.weights = TRUE,
          operator = derivative.operator
        )
        normal.out <- call_npksum(normal.args)
        derivative.out <- call_npksum(derivative.args)
        kw <- normal.out$kw
        pkw <- derivative.out$kw
        sk <- as.vector(normal.out$ksum)
        dsk <- as.vector(derivative.out$ksum)
      } else {
        args <- list(
          bws = bws,
          txdat = txdat,
          exdat = eval.chunk,
          bandwidth.divide = !beta.kernel,
          return.kernel.weights = TRUE,
          return.derivative.kernel.weights = TRUE,
          .np.internal.bandwidth.divide.weights = !beta.kernel,
          .np.internal.eval.train.index =
            if (beta.kernel && no.ex) as.integer(rows) else NULL,
          permutation.operator = "derivative"
        )
        out <- if (beta.kernel) {
          suppressWarnings(.npksum_closed_values(args))
        } else {
          call_npksum(args)
        }
        kw <- out$kw
        pkw <- out$p.kw
        if (!is.matrix(kw))
          kw <- matrix(kw, nrow = ntrain, ncol = length(rows))
        if (length(dim(pkw)) == 3L) {
          pkw <- pkw[, , target.cont, drop = TRUE]
        } else {
          pkw <- as.matrix(pkw)
        }
        if (!is.matrix(pkw))
          pkw <- matrix(pkw, nrow = ntrain, ncol = length(rows))
        if (beta.kernel || use.tree) {
          sk <- as.vector(out$ksum)
          dsk <- out$p.ksum
          if (length(dim(dsk)) == 3L) {
            dsk <- dsk[, 1L, target.cont, drop = TRUE]
          } else if (is.matrix(dsk)) {
            dsk <- dsk[, target.cont, drop = TRUE]
          } else if (length(rows) == 1L && length(dsk) == bws$ncon) {
            dsk <- dsk[[target.cont]]
          }
          dsk <- as.vector(dsk)
        } else {
          sk <- colSums(kw)
          dsk <- colSums(pkw)
        }
      }

      H[rows, ] <- t(
        sweep(pkw, 2L, sk, "/") -
          sweep(kw, 2L, dsk / (sk^2), "*")
      )
      if (beta.kernel) {
        undefined.rows[rows] <- !is.finite(sk) | !is.finite(dsk) |
          apply(!is.finite(pkw), 2L, any)
      }
    }

    if (beta.kernel && any(undefined.rows)) {
      H[undefined.rows, ] <- NA_real_
      warning(sprintf(
        "beta derivative hat matrix contains %d undefined endpoint row(s)",
        sum(undefined.rows)
      ), call. = FALSE)
    }
    return(H)
  }

  block.size <- min(512L, ntrain)
  ones <- rep.int(1.0, ntrain)
  H <- matrix(0.0, nrow = neval, ncol = ntrain)
  undefined.rows <- rep.int(FALSE, neval)

  for (start in seq.int(1L, ntrain, by = block.size)) {
    stop.col <- min(ntrain, start + block.size - 1L)
    cols <- seq.int(start, stop.col)
    ib <- length(cols)
    W <- matrix(0.0, nrow = ntrain, ncol = ib + 1L)
    W[cbind(cols, seq_len(ib))] <- 1.0
    W[, ib + 1L] <- 1.0

    # The derivative call already returns both ksum and p.ksum.
    args <- list(
      bws = bws,
      txdat = txdat,
      exdat = if (no.ex) txdat else eval.data,
      tydat = ones,
      weights = W,
      bandwidth.divide = !beta.kernel,
      permutation.operator = "derivative"
    )
    out <- if (beta.kernel) {
      suppressWarnings(.npksum_closed_values(args))
    } else {
      .npksum_closed_values(args)
    }

    ks <- out$ksum
    ps <- out$p.ksum

    expected.block.dim <- c(ib + 1L, neval)
    format_block_dim <- function(x) {
      d <- dim(x)
      if (is.null(d))
        return(sprintf("vector[%d]", length(x)))
      paste(d, collapse = "x")
    }
    block_matrix <- function(x, label) {
      if (is.null(x))
        stop(sprintf("lc derivative %s block is NULL", label), call. = FALSE)
      d <- dim(x)
      if (is.null(d)) {
        if (length(x) != prod(expected.block.dim))
          stop(sprintf(
            "lc derivative %s block has length %d; expected %dx%d",
            label,
            length(x),
            expected.block.dim[1L],
            expected.block.dim[2L]
          ), call. = FALSE)
        x <- matrix(x, nrow = expected.block.dim[1L], ncol = expected.block.dim[2L])
      } else if (length(d) == 2L) {
        x <- as.matrix(x)
      } else {
        stop(sprintf(
          "lc derivative %s block has dimensions %s; expected %dx%d",
          label,
          format_block_dim(x),
          expected.block.dim[1L],
          expected.block.dim[2L]
        ), call. = FALSE)
      }
      if (!identical(as.integer(dim(x)), as.integer(expected.block.dim)))
        stop(sprintf(
          "lc derivative %s block has dimensions %s; expected %dx%d",
          label,
          format_block_dim(x),
          expected.block.dim[1L],
          expected.block.dim[2L]
        ), call. = FALSE)
      x
    }
    derivative_block_matrix <- function(x) {
      if (is.null(x))
        stop("lc derivative p.ksum block is NULL", call. = FALSE)
      d <- dim(x)
      if (is.null(d))
        return(block_matrix(x, "p.ksum"))
      if (length(d) == 3L) {
        if (d[3L] < target.cont)
          stop(sprintf(
            "lc derivative p.ksum tensor has third dimension %d but target continuous coordinate is %d",
            d[3L],
            target.cont
          ), call. = FALSE)
        x <- matrix(
          x[, , target.cont, drop = FALSE],
          nrow = d[1L],
          ncol = d[2L]
        )
      }
      block_matrix(x, "p.ksum")
    }

    ks <- block_matrix(ks, "ksum")
    ps <- derivative_block_matrix(ps)

    sk <- ks[nrow(ks), ]
    dsk <- ps[nrow(ps), ]

    if (beta.kernel)
      undefined.rows <- undefined.rows | !is.finite(sk) | !is.finite(dsk) |
        apply(!is.finite(ps), 2L, any)

    H[, cols] <- t(
      (ps[seq_len(ib), , drop = FALSE] / rep(sk, each = ib)) -
      (ks[seq_len(ib), , drop = FALSE] * rep(dsk / (sk^2), each = ib))
    )
  }

  if (beta.kernel && any(undefined.rows)) {
    H[undefined.rows, ] <- NA_real_
    warning(sprintf(
      "beta derivative hat matrix contains %d undefined endpoint row(s)",
      sum(undefined.rows)
    ), call. = FALSE)
  }

  H
}

.npreghat_lp_explicit_first_derivative_operator_available <- function(degree, s) {
  degree <- as.integer(degree)
  s <- if (is.null(s)) integer(length(degree)) else as.integer(s)

  length(s) == length(degree) &&
    length(degree) > 0L &&
    any(s > 0L) &&
    sum(s) == 1L &&
    all(s %in% c(0L, 1L)) &&
    all(s <= degree) &&
    any(rep.int(1L, length(degree)) > degree)
}

.npreghat_lp_generalized_nn_core_fallback_needed <- function(degree, s) {
  degree <- as.integer(degree)
  if (!any(degree > 1L))
    return(FALSE)
  !.npreghat_lp_explicit_first_derivative_operator_available(degree = degree, s = s)
}

.npreghat_exact_lp_matrix_from_kernel_weights <- function(bws,
                                                          txdat,
                                                          exdat = NULL,
                                                          s = NULL,
                                                          basis = "glp",
                                                          degree = integer(0),
                                                          bernstein.basis = FALSE,
                                                          return.norm = FALSE,
                                                          allow.empty.rows = FALSE,
                                                          report.ridge = FALSE) {
  miss.ex <- is.null(exdat)
  eval.data <- if (miss.ex) txdat else exdat
  ntrain <- nrow(txdat)
  neval <- nrow(eval.data)
  degree <- as.integer(degree)
  s <- if (is.null(s)) integer(length(degree)) else as.integer(s)
  want.grad <- length(s) > 0L && any(s > 0L)
  if (identical(bws$type, "generalized_nn") &&
      .npreghat_lp_generalized_nn_core_fallback_needed(degree = degree, s = s)) {
    return(.npreghat_exact_matrix_from_core(
      bws = bws,
      txdat = txdat,
      exdat = if (miss.ex) NULL else exdat,
      s = s,
      allow.empty.rows = allow.empty.rows
    ))
  }

  kw <- .np_kernel_weights_direct(
    bws = bws,
    txdat = txdat,
    exdat = if (miss.ex) NULL else eval.data,
    leave.one.out = FALSE,
    bandwidth.divide = TRUE,
    kernel.pow = 1.0,
    int.do.tree = .npreg_fit_tree_code(bws, ncon = bws$ncon, ncat = bws$nuno + bws$nord)
  )

  W.train <- W.lp(
    xdat = txdat[, bws$icon, drop = FALSE],
    degree = degree,
    basis = basis,
    bernstein.basis = bernstein.basis
  )
  W.eval <- W.lp(
    xdat = txdat[, bws$icon, drop = FALSE],
    exdat = if (miss.ex) NULL else eval.data[, bws$icon, drop = FALSE],
    degree = degree,
    gradient.vec = if (want.grad) s else NULL,
    basis = basis,
    bernstein.basis = bernstein.basis
  )

  precision.eligible <- .np_regression_precision_scope(bws) ||
    (identical(bws[["type"]], "adaptive_nn") && identical(degree, 2L) &&
     identical(bws[["ckertype"]], "gaussian") && identical(bws[["ckerbound"]], "fixed") &&
     identical(as.integer(bws[["ckerorder"]]), 2L) && bws$ncon == 1L &&
     bws$nuno == 0L && bws$nord == 0L)
  epa.ann <- identical(bws[["type"]], "adaptive_nn") &&
    identical(bws[["ckertype"]], "epanechnikov") && bws[["ckerorder"]] == 2L &&
    identical(bws[["ckerbound"]], "none") && bws$ncon == 1L &&
    bws$nuno == 0L && bws$nord == 0L && identical(basis, "glp") &&
    isTRUE(bernstein.basis) && degree %in% 2:3 && (!want.grad || s == 1L)
  if (epa.ann) attr(kw, ".np.precision.zero.only") <- TRUE
  precision.eligible <- precision.eligible || epa.ann
  if(precision.eligible) attr(kw,".np.precision.eligible") <- TRUE
  if (identical(bws[["type"]],"fixed") && identical(bws[["ckertype"]],"gaussian") &&
      identical(as.integer(bws[["ckerorder"]]),2L) &&
      identical(bws[["ckerbound"]],"none") && bws[["ncon"]]>0L)
    attr(kw,".np.lp.action.policy") <- if (bws[["nuno"]]+bws[["nord"]]>0L) 2L else 1L
  if (report.ridge) attr(kw, ".np.report.ridge") <- TRUE
  matprod.mode <- getOption("matprod")
  H.fast <- if (ncol(W.train) == 1L ||
                identical(matprod.mode, "default") ||
                identical(matprod.mode, "blas")) {
    if (allow.empty.rows)
      .Call("C_np_reghat_lp_matrix_external", as.matrix(kw),
            as.matrix(W.train), as.matrix(W.eval), return.norm, PACKAGE = "npRmpi")
    else if (return.norm)
      .Call("C_np_reghat_lp_matrix_norm", as.matrix(kw),
            as.matrix(W.train), as.matrix(W.eval), PACKAGE = "npRmpi")
    else
      .Call("C_np_reghat_lp_matrix_fast", as.matrix(kw),
            as.matrix(W.train), as.matrix(W.eval), PACKAGE = "npRmpi")
  } else {
    NULL
  }
  if (!is.null(H.fast))
    return(H.fast)

  H <- matrix(NA_real_, nrow = neval, ncol = ntrain)
  norms <- if (return.norm) matrix(NA_real_, neval, 3L) else NULL
  ridge <- if (report.ridge) rep.int(NA_real_, neval)
  empty.rows <- NULL
  admission <- attr(kw, ".np.lp.action.policy", exact=TRUE)
  if (!is.null(admission)) represented <- as.matrix(W.train)
  for (j in seq_len(neval)) {
    w <- kw[, j]
    A.base <- crossprod(W.train, W.train * w)
    rhs <- W.eval[j, ]
    if (any(!is.finite(A.base)) || any(!is.finite(rhs)) || any(!is.finite(w)))
      stop("LP solve failed in R hat-matrix path: non-finite system")
    if (allow.empty.rows && all(is.finite(w)) && all(w == 0.0)) {
      if (is.null(empty.rows)) empty.rows <- integer(neval)
      empty.rows[j] <- 1L
      next
    }
    if (!is.null(admission) && !all(w==w[1L])) {
      attr(A.base, ".np.lp.action.design") <- list(represented,w,admission)
    } else if(precision.eligible && !all(w==w[1L])) {
      attr(A.base,".np.precision.eligible") <- TRUE
      if (epa.ann) attr(A.base,".np.precision.zero.only") <- TRUE
    }
    support.rank <- as.integer(min(ncol(W.train), sum(w != 0.0)))
    if (report.ridge) {
      solved <- .Call("C_np_lp_adjoint_prepared_ridge", A.base, as.double(rhs),
                      as.integer(ntrain), support.rank, PACKAGE = "npRmpi")
      ridge[j] <- solved$ridge
      solved <- solved$v
    } else {
      solved <- .Call("C_np_lp_adjoint_prepared", A.base, as.double(rhs),
                      as.integer(ntrain), support.rank, PACKAGE = "npRmpi")
    }
    accepted <- attr(solved,".np.lp.action.row",exact=TRUE)
    if (!is.null(accepted)) {
      H[j,] <- accepted
      if (return.norm) norms[j,] <- .Call("C_np_reghat_row_norm",accepted,PACKAGE="npRmpi")
      next
    }
    policy <- attr(solved,".np.fit.precision",exact=TRUE)
    if(!is.null(policy)) {
      direction <- matrix(solved,nrow=1L)
      attr(direction,".np.fit.precision") <- policy
      row <- drop(.Call("C_np_plot_projection_apply",as.matrix(W.train),direction,
        matrix(w,ncol=1L),PACKAGE="npRmpi"))
      H[j,] <- row
      if(return.norm) norms[j,] <- .Call("C_np_reghat_row_norm",row,PACKAGE="npRmpi")
      next
    }
    if (return.norm) {
      row <- w * drop(W.train %*% solved)
      H[j, ] <- row
      norms[j, ] <- .Call("C_np_reghat_row_norm", row, PACKAGE = "npRmpi")
    } else {
      H[j, ] <- w * drop(W.train %*% solved)
    }
  }

  if (report.ridge) attr(H, "ridge.used") <- ridge
  if (!is.null(empty.rows)) attr(H, ".np.empty.rows") <- empty.rows
  if (return.norm) list(hat = H, norm = norms) else H
}

.npreghat_exact_lp_apply_from_regression_core <- function(bws,
                                                          txdat,
                                                          y,
                                                          exdat = NULL,
                                                          basis = "glp",
                                                          degree = integer(0),
                                                          bernstein.basis = FALSE,
                                                          s = NULL,
                                                          return.hat = FALSE,
                                                          leave.one.out = FALSE,
                                                          sigtest = NULL,
                                                          allow.empty.rows = FALSE,
                                                          fold.rows = NULL, joint.prediction = FALSE,
                                                          query.rows = NULL) {
  if (!isTRUE(getOption("npRmpi.local.regression.mode", FALSE))) {
    return(.npRmpi_with_local_regression(
      .npreghat_exact_lp_apply_from_regression_core(
        bws = bws,
        txdat = txdat,
        y = y,
        exdat = exdat,
        basis = basis,
        degree = degree,
        bernstein.basis = bernstein.basis,
        s = s,
        return.hat = return.hat,
        leave.one.out = leave.one.out,
        sigtest = sigtest,
        allow.empty.rows = allow.empty.rows, fold.rows = fold.rows,
        joint.prediction = joint.prediction, query.rows = query.rows
      )
    ))
  }

  no.ex <- is.null(exdat)

  txdat <- toFrame(txdat)
  if (!no.ex) {
    exdat <- toFrame(exdat)
    if (!(txdat %~% exdat))
      stop("'txdat' and 'exdat' are not similar data frames!")
  }

  if (length(bws$bw) != length(txdat))
    stop("length of bandwidth vector does not match number of columns of 'txdat'")

  if ((any(bws$icon) &&
       !all(vapply(txdat[, bws$icon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
      (any(bws$iord) &&
       !all(vapply(txdat[, bws$iord, drop = FALSE], inherits, logical(1), "ordered"))) ||
      (any(bws$iuno) &&
       !all(vapply(txdat[, bws$iuno, drop = FALSE], inherits, logical(1), "factor")))) {
    stop("supplied bandwidths do not match 'txdat' in type")
  }

  txdat <- adjustLevels(txdat, bws$xdati)
  if (!no.ex) {
    exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
    npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")
  }

  txmat <- toMatrix(txdat)
  tuno <- txmat[, bws$iuno, drop = FALSE]
  tcon <- txmat[, bws$icon, drop = FALSE]
  tord <- txmat[, bws$iord, drop = FALSE]
  reg.c <- npRegtypeToC(regtype = "lp",
                        degree = degree,
                        ncon = bws$ncon,
                        context = ".npreghat_exact_lp_apply_from_regression_core")

  beta.kernel <- identical(bws[["ckertype", exact = TRUE]], "beta")
  joint.beta.lp <- beta.kernel && (joint.prediction || !is.null(fold.rows)) && any(degree > 0L)
  npCheckRegressionDesignCondition(reg.code = reg.c$code,
                                   xcon = if (joint.beta.lp) .np_pljoint_beta_design(tcon, bws) else tcon,
                                   basis = basis,
                                   degree = degree,
                                   bernstein.basis = bernstein.basis,
                                   where = ".npreghat_exact_lp_apply_from_regression_core",
                                   on.invalid = if (!is.null(fold.rows)) .np_pljoint_invalid,
                                   advice = if (joint.beta.lp)
                                     "Check for redundant or nearly collinear continuous predictors.")

  if (!no.ex) {
    exmat <- toMatrix(exdat)
    euno <- exmat[, bws$iuno, drop = FALSE]
    econ <- exmat[, bws$icon, drop = FALSE]
    eord <- exmat[, bws$iord, drop = FALSE]
  } else {
    euno <- tuno
    econ <- tcon
    eord <- tord
  }

  tuno <- if (bws$nuno > 0L) as.matrix(tuno) else matrix(double(), nrow = nrow(txdat), ncol = 0L)
  tcon <- if (bws$ncon > 0L) as.matrix(tcon) else matrix(double(), nrow = nrow(txdat), ncol = 0L)
  tord <- if (bws$nord > 0L) as.matrix(tord) else matrix(double(), nrow = nrow(txdat), ncol = 0L)
  euno <- if (bws$nuno > 0L) as.matrix(euno) else matrix(double(), nrow = if (no.ex) nrow(txdat) else nrow(exdat), ncol = 0L)
  econ <- if (bws$ncon > 0L) as.matrix(econ) else matrix(double(), nrow = if (no.ex) nrow(txdat) else nrow(exdat), ncol = 0L)
  eord <- if (bws$nord > 0L) as.matrix(eord) else matrix(double(), nrow = if (no.ex) nrow(txdat) else nrow(exdat), ncol = 0L)

  bwtype.c <- switch(bws$type,
    fixed = BW_FIXED,
    generalized_nn = BW_GEN_NN,
    adaptive_nn = BW_ADAP_NN
  )
  kernel.x.c <- if (beta.kernel) {
    npContinuousKernelCode(bws)
  } else {
    switch(bws[["ckertype", exact = TRUE]],
      gaussian = CKER_GAUSS + bws[["ckerorder", exact = TRUE]] / 2 - 1,
      epanechnikov = CKER_EPAN + bws[["ckerorder", exact = TRUE]] / 2 - 1,
      uniform = CKER_UNI
    )
  }
  kernel.xu.c <- switch(bws$ukertype,
    aitchisonaitken = UKER_AIT,
    liracine = UKER_LR
  )
  kernel.xo.c <- switch(bws$okertype,
    wangvanryzin = OKER_WANG,
    liracine = OKER_LR,
    racineliyan = OKER_RLY
  )

  physical.bw <- .np_physical_bandwidth(bws)
  bw.vec <- as.double(c(physical.bw[bws$icon], physical.bw[bws$iuno],
                        physical.bw[bws$iord]))
  tree.flag <- !beta.kernel && identical(
      .npreg_fit_tree_code(
        bws,
        ncon = bws[["ncon", exact = TRUE]],
        ncat = bws[["nuno", exact = TRUE]] + bws[["nord", exact = TRUE]]
      ),
      DO_TREE_YES
    )
  categorical.compress <- if (
    beta.kernel &&
      (bws[["nuno", exact = TRUE]] > 0L ||
         bws[["nord", exact = TRUE]] > 0L)
  ) {
    npStrictLogicalOption("np.categorical.compress", TRUE)
  } else {
    FALSE
  }
  descriptor.family <- if (beta.kernel) {
    CKER_FAMILY_BETA
  } else {
    CKER_FAMILY_LEGACY
  }
  descriptor.order <- as.integer(bws[["ckerorder", exact = TRUE]])
  cker.bounds <- npKernelBoundsMarshal(
    bws[["ckerlb", exact = TRUE]][bws[["icon", exact = TRUE]]],
    bws[["ckerub", exact = TRUE]][bws[["icon", exact = TRUE]]]
  )
  cker.lb <- cker.bounds$lb
  cker.ub <- cker.bounds$ub
  grad.vec <- if (length(s) && any(s > 0L)) as.integer(s) else integer(0L)
  on.exit(
    tryCatch(.Call("C_np_reset_native_estimator_state", PACKAGE = "npRmpi"),
             error = function(e) NULL),
    add = TRUE
  )

  if (!is.null(sigtest)) {
    if (!is.list(sigtest) ||
        !identical(sort(names(sigtest)),
                   sort(c("mode", "coordinate", "response.ready", "pivotal",
                          "null.mean", "residual.pool"))))
      stop("invalid private npsigtest tile payload", call. = FALSE)
    return(.np_with_nn_radius_context(.Call(
      "C_np_regression_lp_sigtest_conditional_ctx",
      tuno,
      tord,
      tcon,
      euno,
      eord,
      econ,
      y,
      bw.vec,
      as.integer(bwtype.c),
      as.integer(kernel.x.c),
      as.integer(kernel.xu.c),
      as.integer(kernel.xo.c),
      FALSE,
      as.integer(degree),
      grad.vec,
      as.integer(isTRUE(bernstein.basis)),
      as.integer(npLpBasisCode(basis)),
      as.integer(descriptor.family),
      as.integer(descriptor.order),
      as.double(cker.lb),
      as.double(cker.ub),
      as.integer(categorical.compress),
      FALSE,
      TRUE,
      FALSE,
      as.integer(sigtest$mode),
      as.integer(sigtest$coordinate),
      as.integer(isTRUE(sigtest$response.ready)),
      as.integer(isTRUE(sigtest$pivotal)),
      as.double(sigtest$null.mean),
      as.double(sigtest$residual.pool),
      .np_native_categorical_support(bws),
      PACKAGE = "npRmpi"
    ), continuous.names = bws[["xnames", exact = TRUE]][bws[["icon", exact = TRUE]]],
       bws = bws, ntrain = nrow(txdat)))
  }

  .np_with_nn_radius_context(.Call(
    "C_np_regression_lp_apply_conditional_ctx",
    tuno,
    tord,
    tcon,
    euno,
    eord,
    econ,
    y,
    bw.vec,
    as.integer(bwtype.c),
    as.integer(kernel.x.c),
    as.integer(kernel.xu.c),
    as.integer(kernel.xo.c),
    as.logical(tree.flag),
    as.integer(degree),
    grad.vec,
    as.integer(isTRUE(bernstein.basis)),
    as.integer(npLpBasisCode(basis)),
    as.integer(descriptor.family),
    as.integer(descriptor.order),
    as.double(cker.lb),
    as.double(cker.ub),
    as.integer(categorical.compress),
    as.logical(return.hat),
    as.logical(no.ex),
    if (joint.prediction) structure(list(), query.rows = query.rows) else if (is.null(fold.rows)) as.logical(leave.one.out) else list(fold.rows),
    as.logical(allow.empty.rows),
    .np_native_categorical_support(bws),
    PACKAGE = "npRmpi"
  ), continuous.names = bws[["xnames", exact = TRUE]][bws[["icon", exact = TRUE]]],
     bws = bws, ntrain = nrow(txdat), leave.one.out = leave.one.out)
}

.npreghat_exact_lp_matrix_from_regression_core <- function(bws,
                                                           txdat,
                                                           exdat = NULL,
                                                           basis = "glp",
                                                           degree = integer(0),
                                                           bernstein.basis = FALSE,
                                                           s = NULL,
                                                           leave.one.out = FALSE,
                                                           allow.empty.rows = FALSE) {
  .npreghat_exact_lp_apply_from_regression_core(
    bws = bws,
    txdat = txdat,
    y = matrix(double(), nrow = nrow(txdat), ncol = 0L),
    exdat = exdat,
    basis = basis,
    degree = degree,
    bernstein.basis = bernstein.basis,
    s = s,
    return.hat = TRUE,
    leave.one.out = leave.one.out,
    allow.empty.rows = allow.empty.rows
  )
}

.np_kernel_weights_direct <- function(bws,
                                      txdat,
                                      exdat = NULL,
                                      leave.one.out = FALSE,
                                      bandwidth.divide = TRUE,
                                      kernel.pow = 1.0,
                                      operator = NULL,
                                      int.do.tree = NULL,
                                      fold.rows = NULL,
                                      fitted.units = FALSE) {
  miss.ex <- is.null(exdat)
  txdat <- toFrame(txdat)
  if (!miss.ex) {
    exdat <- toFrame(exdat)
    if (!(txdat %~% exdat))
      stop("'txdat' and 'exdat' are not similar data frames!")
  }

  npRegressionK1GeometryValidate(
    bws = bws,
    txdat = txdat,
    exdat = if (miss.ex) NULL else exdat
  )

  if (!isa(bws, "kbandwidth"))
    bws <- kbandwidth(bws)

  if (length(bws$bw) != length(txdat))
    stop("length of bandwidth vector does not match number of columns of 'txdat'")

  leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")
  bandwidth.divide <- npValidateScalarLogical(bandwidth.divide, "bandwidth.divide")
  if (!miss.ex && leave.one.out)
    stop("you may not specify 'leave.one.out = TRUE' and provide evaluation data")
  if (is.null(int.do.tree))
    int.do.tree <- npDoTreeOrCategoricalCompress(ncon = bws$ncon, ncat = bws$nuno + bws$nord, bws = bws)

  if (is.null(operator)) {
    operator <- rep.int("normal", length(txdat))
  } else {
    if (length(operator) == 1L)
      operator <- rep.int(operator, length(txdat))
    if (length(operator) != length(txdat))
      stop("operator not specified for all variables")
  }

  uo.operators <- c("normal", "convolution", "integral")
  if (!all(operator %in% names(ALL_OPERATORS)))
    stop("invalid operator specification")
  if (!all(operator[bws$iuno | bws$iord] %in% uo.operators))
    stop("unordered and ordered variables may only use normal, convolution, or integral operators")
  operator.num <- ALL_OPERATORS[operator]

  txdat <- adjustLevels(txdat, bws$xdati, allowNewCells = TRUE)
  if (!miss.ex) {
    exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
    npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")
  }

  txm <- toMatrix(txdat)
  tuno <- txm[, bws$iuno, drop = FALSE]
  tcon <- txm[, bws$icon, drop = FALSE]
  tord <- txm[, bws$iord, drop = FALSE]

  if (!miss.ex) {
    exm <- toMatrix(exdat)
    euno <- exm[, bws$iuno, drop = FALSE]
    econ <- exm[, bws$icon, drop = FALSE]
    eord <- exm[, bws$iord, drop = FALSE]
  } else {
    euno <- data.frame()
    eord <- data.frame()
    econ <- data.frame()
  }

  tnrow <- nrow(txdat)
  enrow <- if (miss.ex) tnrow else nrow(exdat)
  nkw <- tnrow * enrow
  fold.geometry <- (leave.one.out || !is.null(fold.rows)) &&
    bws$type %in% c("generalized_nn", "adaptive_nn") && bws$ncon > 0L
  if (fold.geometry) {
    if (is.null(fold.rows)) fold.rows <- seq_len(tnrow)
    if (!is.integer(fold.rows) || length(fold.rows) != enrow ||
        anyNA(fold.rows) || any(fold.rows < 1L | fold.rows > tnrow))
      stop("invalid internal raw delete-one occurrence map")
  }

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
    miss.ex = miss.ex,
    leave.one.out = leave.one.out && !fold.geometry,
    bandwidth.divide = bandwidth.divide,
    mcv.numRow = attr(bws$xmcv, "num.row"),
    wncol = 0L,
    yncol = 0L,
    int_do_tree = int.do.tree,
    return.kernel.weights = TRUE,
    permutation.operator = PERMUTATION_OPERATORS[["none"]],
    compute.score = FALSE,
    compute.ocg = FALSE,
    suppress.parallel = 1L
  )
  myopti <- c(myopti, npContinuousKernelDescriptorOptions(bws))
  myopti <- c(myopti, list(divide.returned.kernel.weights =
                           fitted.units || identical(bws$type, "adaptive_nn")))
  myopti <- c(myopti, list(
    categorical.compress = identical(bws$ckertype, "beta") &&
      bws$nuno + bws$nord > 0L &&
      npStrictLogicalOption("np.categorical.compress", TRUE),
    tree.outer.blas = FALSE
  ))

  cker.bounds.c <- npKernelBoundsMarshal(bws$ckerlb[bws$icon], bws$ckerub[bws$icon])

  asDouble <- function(data) {
    if (is.null(data)) as.double(0.0) else as.double(data)
  }

  myopti <- as.integer(myopti)
  if (fold.geometry)
    attr(myopti, "np.fold.train.index") <- fold.rows - 1L

  myout <- .Call(
    "C_np_kernelsum",
    asDouble(tuno), asDouble(tord), asDouble(tcon),
    as.double(0.0), as.double(0.0),
    asDouble(euno), asDouble(eord), asDouble(econ),
    as.double(c(bws$bw[bws$icon], bws$bw[bws$iuno], bws$bw[bws$iord])),
    as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")),
    as.integer(c(operator.num[bws$icon], operator.num[bws$iuno], operator.num[bws$iord])),
    myopti, as.double(kernel.pow),
    as.integer(enrow),
    as.integer(0L),
    as.integer(nkw),
    as.double(cker.bounds.c$lb),
    as.double(cker.bounds.c$ub),
    PACKAGE = "npRmpi"
  )

  kw <- matrix(as.double(myout[["kernel.weights"]]), nrow = tnrow, ncol = enrow)
  if (leave.one.out && miss.ex && nrow(kw) == ncol(kw))
    diag(kw) <- 0.0
  kw
}

.np_regression_lc_mean_from_kernel_weights <- function(bws,
                                                       txdat,
                                                       tydat,
                                                       exdat = NULL,
                                                       return.status = FALSE) {
  kw <- .np_kernel_weights_direct(
    bws = bws,
    txdat = txdat,
    exdat = exdat,
    leave.one.out = FALSE,
    bandwidth.divide = identical(bws$type, "adaptive_nn") &&
      !identical(bws$ckertype, "beta"),
    kernel.pow = 1.0
  )
  kw.sum <- colSums(kw)
  invalid <- which(kw.sum == 0.0)
  kw.sum[invalid] <- NA_real_
  value <- drop(crossprod(kw, as.double(tydat)) / kw.sum)
  if (return.status)
    return(list(value = value, invalid = invalid))
  if (length(invalid))
    .np_undefined_fit_rows(invalid, "npreg()", reason = "kernel weight sum is zero")
  value
}

.np_regression_lc_gradient_from_kernel_weights <- function(bws,
                                                           txdat,
                                                           tydat,
                                                           exdat = NULL,
                                                           return.status = FALSE) {
  no.ex <- is.null(exdat)
  txdat <- toFrame(txdat)
  if (!no.ex) {
    exdat <- toFrame(exdat)
    if (!(txdat %~% exdat))
      stop("'txdat' and 'exdat' are not similar data frames!")
  }

  if (!(is.vector(tydat) || is.factor(tydat)))
    stop("'tydat' must be a vector or a factor")
  if (nrow(txdat) != length(tydat))
    stop("number of explanatory data 'txdat' and dependent data 'tydat' do not match")

  if (is.factor(tydat)) {
    tydat <- .np_regression_response_levels(data.frame(tydat), bws$ydati)[, 1L]
    tydat <- (bws$ydati$all.dlev[[1L]])[as.integer(tydat)]
  } else {
    tydat <- as.double(tydat)
  }

  eval.data <- if (no.ex) txdat else exdat
  kw.obj <- npksum.default(
    bws = bws,
    txdat = txdat,
    exdat = eval.data,
    tydat = rep.int(1.0, nrow(txdat)),
    weights = cbind(tydat, 1.0),
    bandwidth.divide = TRUE,
    permutation.operator = "derivative"
  )

  ks <- kw.obj$ksum
  ps <- kw.obj$p.ksum

  if (is.null(dim(ks)))
    ks <- matrix(ks, nrow = 2L)
  else
    ks <- as.matrix(ks)

  if (length(dim(ps)) != 3L)
    dim(ps) <- c(2L, nrow(eval.data), bws$ncon)

  denom <- ks[2L, ]
  invalid <- which(denom == 0.0)
  denom[invalid] <- NA_real_
  numer <- ks[1L, ]

  grad <- matrix(0.0, nrow = nrow(eval.data), ncol = bws$ncon)
  for (j in seq_len(bws$ncon)) {
    grad[, j] <- (ps[1L, , j] / denom) - (numer * ps[2L, , j] / (denom^2))
  }

  if (return.status)
    return(list(value = grad, invalid = invalid))
  if (length(invalid))
    .np_undefined_fit_rows(invalid, "npreg()", reason = "kernel weight sum is zero")
  grad
}

# Replay environments and MPI leases are transport metadata, not fitted geometry.
.np_regression_inference_bws_identity <- function(bws) {
  bws <- .npRmpi_autodispatch_untag(bws)
  bws[["call"]] <- NULL
  bws
}

.np_regression_inference_request <- function(request, bws, spec, degree,
                                              se, no.ex, projection = FALSE,
                                              coordinate = NULL) {
  if (!se || no.ex || isTRUE(projection) || !is.null(coordinate) ||
      !(.np_plot_regression_capture_supported(bws) ||
        .np_regression_precision_scope(bws)))
    stop("compact regression inference requires an external fixed second-order Gaussian SE fit; bounded kernels require continuous predictors only",
         call. = FALSE)
  attr(request, ".np.inference.width") <- as.integer(
    if (npIsCanonicalLp0Spec(spec, bws$ncon)) 1L else
      npLpBasisNcol(spec$basis.engine, degree))
  request
}

.np_regression_direct <- function(bws,
                                  txdat,
                                  tydat,
                                  exdat = NULL,
                                  se = FALSE,
                                  gradients = FALSE,
                                  gradient.order = 1L,
                                  local.mode = FALSE, allow.empty.rows = FALSE,
                                  gradient.coordinate = NULL,
                                  fit.projection = FALSE, fit.inference = FALSE,
                                  bootstrap.responses = NULL) {
  no.ex <- is.null(exdat)
  inference.identity <- if (isTRUE(fit.inference))
    list(bws=bws, xdat=toFrame(txdat),
      ydat=.np_hat_response(tydat,bws[["ydati",exact=TRUE]]), exdat=toFrame(exdat),
      gradients=gradients, gradient.order=gradient.order) else NULL
  se <- npValidateScalarLogical(se, "se")
  gradients <- npValidateScalarLogical(gradients, "gradients")
  local.mode <- .npRmpi_regression_native_local_mode(local.mode)

  txdat <- toFrame(txdat)
  if (!no.ex) {
    exdat <- toFrame(exdat)
    if (!(txdat %~% exdat))
      stop("'txdat' and 'exdat' are not similar data frames!")
  }

  if (length(bws$bw) != length(txdat))
    stop("length of bandwidth vector does not match number of columns of 'txdat'")

  if (!is.null(gradient.coordinate)) {
    if (!is.numeric(gradient.coordinate) || length(gradient.coordinate) != 1L ||
        !is.finite(gradient.coordinate) ||
        gradient.coordinate != floor(gradient.coordinate) ||
        !(gradient.coordinate %in% which(bws[["iuno", exact = TRUE]] |
                                         bws[["iord", exact = TRUE]])) ||
        !se || !gradients)
      stop("private regression gradient coordinate requires one categorical column and gradients=TRUE, se=TRUE",
           call. = FALSE)
    gradient.coordinate <- as.integer(gradient.coordinate)
  }

  beta.kernel <- identical(bws[["ckertype", exact = TRUE]], "beta")
  npValidateBetaKernelSpecification(
    ckertype = bws[["ckertype", exact = TRUE]],
    ckerorder = bws[["ckerorder", exact = TRUE]],
    bwtype = bws[["type", exact = TRUE]],
    ckerbound = bws[["ckerbound", exact = TRUE]],
    ckerlb = bws[["ckerlb", exact = TRUE]],
    ckerub = bws[["ckerub", exact = TRUE]],
    dati = bws[["xdati", exact = TRUE]],
    bw = bws[["bw", exact = TRUE]],
    bandwidth.compute = FALSE,
    where = ".np_regression_direct",
    regtype = bws[["regtype", exact = TRUE]],
    allow.categorical = TRUE,
    allow.general.lp = TRUE
  )
  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_regression_direct",
    ncon.field = "ncon"
  )
  regtype.engine <- reg.spec$regtype.engine
  if (isTRUE(gradients) && identical(regtype.engine, "lc")) {
    npValidateLcGradientOrder(
      regtype = regtype.engine,
      gradient.order = gradient.order,
      ncon = bws$ncon,
      where = ".np_regression_direct"
    )
  }
  glp.gradient.order <- if (identical(regtype.engine, "lp")) {
    npValidateGlpGradientOrder(regtype = regtype.engine,
                               gradient.order = gradient.order,
                               ncon = bws$ncon)
  } else {
    NULL
  }
  lp.degree0.lc.gradient <- isTRUE(gradients) &&
    npGlpDegree0FirstDerivativeLcOk(
      regtype.engine = reg.spec$regtype.engine,
      degree.engine = reg.spec$degree.engine,
      gradient.order = glp.gradient.order,
      ncon = bws$ncon
    )
  glp.gradient.available <- NULL
  glp.gradient.partial <- FALSE
  if (isTRUE(gradients) &&
      identical(reg.spec$regtype.engine, "lp") &&
      (bws$ncon > 0L)) {
    glp.gradient.available <- npGlpGradientAvailability(
      regtype.engine = reg.spec$regtype.engine,
      degree.engine = reg.spec$degree.engine,
      gradient.order = glp.gradient.order,
      ncon = bws$ncon
    )
    if (!any(glp.gradient.available) && (bws$nuno + bws$nord == 0L)) {
      npStopGlpGradientNoneAvailable(
        where = ".np_regression_direct",
        action = "compute",
        degree.engine = reg.spec$degree.engine,
        gradient.order = glp.gradient.order,
        available = glp.gradient.available,
        con.names = bws$xnames[bws$icon]
      )
    }
    glp.gradient.partial <- !lp.degree0.lc.gradient &&
      any(!glp.gradient.available)
  }
  if (isTRUE(gradients) &&
      identical(reg.spec$regtype.engine, "lp") &&
      (bws$ncon > 0L) &&
      !lp.degree0.lc.gradient &&
      all(reg.spec$degree.engine == 0L) &&
      (bws$nuno + bws$nord == 0L)) {
    stop("regtype='lp' with degree=0 does not support derivatives; use gradients=FALSE for fitted/predicted values")
  }
  if (isTRUE(gradients) &&
      identical(reg.spec$regtype.engine, "lp") &&
      !glp.gradient.partial) {
    npValidateGlpGradientDegree(
      regtype.engine = reg.spec$regtype.engine,
      degree.engine = reg.spec$degree.engine,
      gradient.order = glp.gradient.order,
      ncon = bws$ncon,
      where = ".np_regression_direct"
    )
  }

  reg.c <- npRegtypeToC(regtype = if (lp.degree0.lc.gradient) "lc" else reg.spec$regtype.engine,
                        degree = if (lp.degree0.lc.gradient) rep.int(0L, bws$ncon) else reg.spec$degree.engine,
                        ncon = bws$ncon,
                        context = ".np_regression_direct")
  degree.c <- if (bws$ncon > 0L) {
    as.integer(if (is.null(reg.c$degree)) rep.int(0L, bws$ncon) else reg.c$degree)
  } else {
    integer(1L)
  }

  if ((any(bws$icon) &&
       !all(vapply(txdat[, bws$icon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
      (any(bws$iord) &&
       !all(vapply(txdat[, bws$iord, drop = FALSE], inherits, logical(1), "ordered"))) ||
      (any(bws$iuno) &&
       !all(vapply(txdat[, bws$iuno, drop = FALSE], inherits, logical(1), "factor")))) {
    stop("supplied bandwidths do not match 'txdat' in type")
  }

  if (!(is.vector(tydat) || is.factor(tydat)))
    stop("'tydat' must be a vector or a factor")
  if (nrow(txdat) != length(tydat))
    stop("number of explanatory data 'txdat' and dependent data 'tydat' do not match")

  if (is.factor(tydat)) {
    tydat <- .np_regression_response_levels(data.frame(tydat), bws$ydati)[, 1L]
    tydat <- (bws$ydati$all.dlev[[1L]])[as.integer(tydat)]
  } else {
    tydat <- as.double(tydat)
  }

  mean.override <- !isTRUE(gradients) &&
    identical(regtype.engine, "lc") &&
    identical(bws$type, "adaptive_nn")
  grad.override <- is.null(gradient.coordinate) && isTRUE(gradients) &&
    identical(regtype.engine, "lc") &&
    identical(bws$type, "adaptive_nn") &&
    !beta.kernel &&
    (bws$ncon > 0L)
  txdat.frame <- txdat
  exdat.frame <- if (no.ex) NULL else exdat
  do.compiled.gradients <- isTRUE(gradients)

  txdat <- adjustLevels(txdat, bws$xdati)
  if (!no.ex) {
    exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
    npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")
  }

  txmat <- toMatrix(txdat)
  tuno <- txmat[, bws$iuno, drop = FALSE]
  tcon <- txmat[, bws$icon, drop = FALSE]
  tord <- txmat[, bws$iord, drop = FALSE]

  npCheckRegressionDesignCondition(reg.code = reg.c$code,
                                   xcon = tcon,
                                   basis = reg.spec$basis.engine,
                                   degree = reg.spec$degree.engine,
                                   bernstein.basis = reg.spec$bernstein.basis.engine,
                                   where = ".np_regression_direct")

  if (!no.ex) {
    exmat <- toMatrix(exdat)
    euno <- exmat[, bws$iuno, drop = FALSE]
    econ <- exmat[, bws$icon, drop = FALSE]
    eord <- exmat[, bws$iord, drop = FALSE]
  } else {
    euno <- data.frame()
    econ <- data.frame()
    eord <- data.frame()
  }

  tnrow <- nrow(txdat)
  enrow <- if (no.ex) tnrow else nrow(exdat)
  ncol.x <- ncol(txdat)

  # Match public npreg: fit the retained bandwidth, not a legacy reconstruction.
  physical.bw <- .np_physical_bandwidth(bws)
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
      "racineliyan" = OKER_RLY
    ),
    ey_is_ty = TRUE,
    do_grad = gradients,
    regtype = reg.c$code,
    no.ex = no.ex,
    mcv.numRow = attr(bws$xmcv, "num.row"),
    int_do_tree = if (beta.kernel) DO_TREE_NO else
      .npreg_fit_tree_code(bws, ncon = bws$ncon, ncat = bws$nuno + bws$nord),
    categorical.compress = if (
      beta.kernel &&
        (bws[["nuno", exact = TRUE]] > 0L ||
           bws[["nord", exact = TRUE]] > 0L)
    ) {
      npStrictLogicalOption("np.categorical.compress", TRUE)
    } else {
      FALSE
    }
  )
  myopti$do_grad <- do.compiled.gradients
  myopti <- c(myopti, npContinuousKernelDescriptorOptions(bws))

  cker.bounds.c <- npKernelBoundsMarshal(bws$ckerlb[bws$icon], bws$ckerub[bws$icon])

  asDouble <- function(data) {
    if (is.null(data)) as.double(0.0) else as.double(data)
  }

  glp.gradient.order.c <- if (bws$ncon > 0L) {
    as.integer(if (is.null(glp.gradient.order)) rep.int(1L, bws$ncon) else glp.gradient.order)
  } else {
    integer(1L)
  }

  # Native local mode temporarily selects MPI_COMM_SELF. Keep its downstream
  # R corrections in the same canonical local scope, so kernel-sum helpers
  # neither require a new pool nor dispatch into the saved communicator.
  evaluate <- function() {
  output.request <- c(
    .np_regression_output_request(se = se, gradients = do.compiled.gradients),
    as.integer(isTRUE(allow.empty.rows) && !no.ex && regtype.engine %in% c("ll", "lp")))
  if (isTRUE(fit.projection)) {
    if (se || gradients || !regtype.engine %in% c("ll", "lp"))
      stop("fit projection requires a mean-only local-polynomial fit", call. = FALSE)
    output.request <- c(output.request,
      as.integer(npLpBasisNcol(reg.spec$basis.engine, degree.c)))
  }
  if (isTRUE(fit.inference))
    output.request <- .np_regression_inference_request(
      output.request, bws, reg.spec, degree.c, se, no.ex,
      fit.projection, gradient.coordinate)
  if (!is.null(gradient.coordinate))
    attr(output.request, ".np.gradient.coordinate") <- as.integer(match(
      gradient.coordinate, c(which(bws[["icon", exact = TRUE]]),
        which(bws[["iuno", exact = TRUE]]), which(bws[["iord", exact = TRUE]]))))

  if (!is.null(bootstrap.responses))
    attr(output.request, ".np.sigtest.responses") <- bootstrap.responses

  groups <- if (!no.ex && enrow > 1L && !fit.projection && !fit.inference &&
                is.null(bootstrap.responses))
    .np_regression_global_groups(bws, tcon, econ, physical.bw)
  fit.rows <- function(econ, ey, myopti, enrow) .Call(
    "C_np_regression",
    asDouble(tuno), asDouble(tord), asDouble(tcon), as.double(tydat),
    asDouble(euno), asDouble(eord), asDouble(econ), as.double(double()),
    asDouble(c(physical.bw[bws$icon], physical.bw[bws$iuno], physical.bw[bws$iord])),
    asDouble(bws$xmcv), asDouble(attr(bws$xmcv, "pad.num")),
    asDouble(bws$nconfac), asDouble(bws$ncatfac), asDouble(bws$sdev),
    as.integer(myopti),
    as.integer(degree.c),
    as.integer(glp.gradient.order.c),
    as.integer(isTRUE(reg.spec$bernstein.basis.engine)),
    as.integer(npLpBasisCode(reg.spec$basis.engine)),
    as.integer(enrow),
    as.integer(ncol.x),
    output.request,
    as.double(cker.bounds.c$lb),
    as.double(cker.bounds.c$ub),
    PACKAGE = "npRmpi"
  )
  myout <- .np_with_nn_radius_context(
    .np_regression_fit_groups(groups, fit.rows, econ, numeric(), myopti, enrow), continuous.names = bws[["xnames", exact = TRUE]][bws[["icon", exact = TRUE]]],
     bws = bws, ntrain = tnrow)

  mean.out <- as.double(myout$mean)
  if (mean.override) {
    mean.out <- .np_regression_lc_mean_from_kernel_weights(
      bws = bws,
      txdat = txdat.frame,
      tydat = tydat,
      exdat = exdat.frame
    )
  }

  .npreg_report_variance_unavailable(myout)
  out <- list(mean = mean.out)
  if (!is.null(bootstrap.responses))
    out$bootstrap <- attr(myout, ".np.sigtest.batch", exact = TRUE)
  if (isTRUE(fit.projection) || isTRUE(fit.inference))
    out$fit.projection <- attr(myout, ".np.fit.projection", exact = TRUE)
  if (isTRUE(fit.inference)) {
    out$fit.inference <- attr(myout, ".np.fit.inference", exact=TRUE)
    out$fit.request <- inference.identity
  }

  if (se)
    out$merr <- as.double(myout$merr)

  if (gradients) {
    grad <- matrix(data = myout$g, nrow = enrow, ncol = ncol.x, byrow = FALSE)
    rorder <- numeric(ncol.x)
    ord.idx <- seq_len(ncol.x)
    rorder[c(ord.idx[bws$icon], ord.idx[bws$iuno], ord.idx[bws$iord])] <- ord.idx
    grad <- as.matrix(grad[, rorder, drop = FALSE])

    if (grad.override) {
      grad[, bws$icon] <- .np_regression_lc_gradient_from_kernel_weights(
        bws = bws,
        txdat = txdat.frame,
        tydat = tydat,
        exdat = exdat.frame
      )
    }

    out$grad <- grad
    if (se) {
      gerr <- matrix(data = myout$gerr, nrow = enrow, ncol = ncol.x,
                     byrow = FALSE)
      out$gerr <- as.matrix(gerr[, rorder, drop = FALSE])
    }

    if (glp.gradient.partial) {
      unavailable <- which(bws$icon)[!glp.gradient.available]
      out$grad[, unavailable] <- NA_real_
      if (se)
        out$gerr[, unavailable] <- NA_real_
    }
  }

  flags <- attr(myout, ".np.empty.rows", exact = TRUE)
  if(!is.null(flags)) attr(out, ".np.empty.rows") <- flags
  certificate <- attr(myout, ".np.gradient.structural.zero", exact = TRUE)
  if (gradients && se && !is.null(certificate))
    attr(out, ".np.gradient.structural.zero") <-
      matrix(certificate, enrow, ncol.x)[, rorder, drop = FALSE]
  out
  }
  if (isTRUE(local.mode)) .npRmpi_with_local_regression(evaluate()) else evaluate()
}

.npreghat_formula_eval_data <- function(bws, newdata, tt = terms(bws)) {
  npValidateNewdataFormula(newdata, tt, include.response = FALSE)
  et <- delete.response(tt)
  emf <- do.call(.np_formula_model_frame, list(formula = et, data = newdata),
                 envir = environment(tt))
  emf[, .np_formula_term_names(attr(attr(emf, "terms"), "term.labels")), drop = FALSE]
}

npreghat.formula <-
  function(bws, data = NULL, newdata = NULL, ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])


    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    tt <- terms(bws)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(bws$call), nomatch = 0)
    tmf <- bws$call[c(1, m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    if (!is.null(data))
      tmf[["data"]] <- data
    mf.args <- as.list(tmf)[-1L]
    mf <- .np_bws_formula_model_frame(bws, mf.args,
      data.override = !missing(data) && !is.null(data), overrides = dots)
    if ("y" %in% names(dots)) {
      mf <- .np_formula_replace_response(mf, bws, dots[["y"]], dots,
                                         data.override = !is.null(data),
                                         matrix.response = TRUE)
      dots$y <- NULL
      dots$na.action <- NULL
      bws <- .np_bws_retain_fit_frame(bws, mf)
    }
    tt <- attr(mf, "terms")

    y <- model.response(mf)
    txdat <- mf[, .np_formula_term_names(attr(attr(mf, "terms"), "term.labels")), drop = FALSE]

    has.eval <- is.null(dots[["exdat", exact = TRUE]]) && !is.null(newdata)
    if (has.eval) {
      exdat <- .npreghat_formula_eval_data(bws, newdata, tt)
    }

    hat.args <- list(bws = bws, txdat = txdat)
    if (!is.null(y))
      hat.args$y <- y
    if (has.eval)
      hat.args$exdat <- exdat

    ev <- do.call(npreghat, c(hat.args, .np_formula_options(dots, "npreghat.formula")))
    attr(ev, "call") <- match.call(expand.dots = FALSE)
    ev
  }

npreghat.call <-
  function(bws, ...) {
    .np_reject_fit_subset(substitute(list(...))[-1L])

  .np_reject_native_data(substitute(list(...))[-1L])

    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    args <- .np_retained_training_args(
      bws, c(txdat = "xdat", y = "ydat"), dots, npreghat.rbandwidth,
      training = "txdat")
    ev <- do.call(npreghat, args)
    attr(ev, "call") <- match.call(expand.dots = FALSE)
    ev
  }

npreghat.npregression <-
  function(bws, txdat, y, ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])

  .np_reject_native_data(substitute(list(...))[-1L])

    model <- bws
    rbw <- model$bws

    if (missing(txdat))
      txdat <- .np_eval_bws_call_arg(rbw, "xdat")

    if (missing(y)) {
      y <- .np_eval_bws_call_arg(rbw, "ydat")
    }

    npreghat(bws = rbw, txdat = txdat, y = y, ...)
  }

npreghat.rbandwidth <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           exdat,
           y = NULL,
           output = c("matrix", "apply", "constraint"),
           basis = NULL,
           bernstein.basis = NULL,
           degree = NULL,
           deriv = NULL,
           leave.one.out = FALSE,
           ridge = 0.0,
           s = NULL,
           ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])

  .np_reject_native_data(substitute(list(...))[-1L])


    no.ex <- missing(exdat)
    private.dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    require.finite <- isTRUE(private.dots[[".np.require.finite", exact = TRUE]])
    defer.empty <- isTRUE(private.dots[[".np.defer.empty.rows", exact = TRUE]])
    reg.spec.raw <- npValidatedConditionalRegSpec(
      bws,
      where = "npreghat",
      ncon.field = "ncon"
    )
    world.size <- .npRmpi_safe_int(mpi.comm.size(0))
    world.size <- if (is.na(world.size)) 1L else as.integer(world.size)
    use.spawn.local.exec <- .npRmpi_autodispatch_active() &&
      !.npRmpi_autodispatch_in_context() &&
      !.npRmpi_autodispatch_called_from_bcast() &&
      (world.size <= 1L) &&
      identical(bws$type, "generalized_nn") &&
      identical(reg.spec.raw$regtype.engine, "lp") &&
      identical(reg.spec.raw$basis.engine, "glp") &&
      !isTRUE(reg.spec.raw$bernstein.basis.engine) &&
      (bws$ncon > 0L) &&
      all(reg.spec.raw$degree.engine == 1L)
    if (use.spawn.local.exec) {
      old.ctx <- getOption("npRmpi.autodispatch.context", FALSE)
      old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
      options(npRmpi.autodispatch.context = TRUE)
      options(npRmpi.autodispatch.disable = TRUE)
      on.exit(options(npRmpi.autodispatch.context = old.ctx), add = TRUE)
      on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
      if (no.ex) {
        return(get("npreghat.rbandwidth", envir = asNamespace("npRmpi"), inherits = FALSE)(
          bws = .npRmpi_autodispatch_untag(bws),
          txdat = txdat,
          y = y,
          output = output,
          s = s,
          deriv = deriv,
          degree = degree,
          basis = basis,
          bernstein.basis = bernstein.basis,
          ridge = ridge,
          leave.one.out = leave.one.out,
          .np.require.finite = require.finite,
          .np.defer.empty.rows = defer.empty
        ))
      }
      return(get("npreghat.rbandwidth", envir = asNamespace("npRmpi"), inherits = FALSE)(
        bws = .npRmpi_autodispatch_untag(bws),
        txdat = txdat,
        exdat = exdat,
        y = y,
        output = output,
        s = s,
        deriv = deriv,
        degree = degree,
        basis = basis,
        bernstein.basis = bernstein.basis,
        ridge = ridge,
        leave.one.out = leave.one.out,
        .np.require.finite = require.finite,
        .np.defer.empty.rows = defer.empty
      ))
    }
    if (.npRmpi_has_active_slave_pool(comm = 1L) &&
        !.npRmpi_autodispatch_in_context() &&
        !.npRmpi_autodispatch_called_from_bcast()) {
      .npRmpi_admit_automatic_task(comm = 1L)
      invisible(.npreghat_operator_spec(
        bws = bws,
        degree = degree,
        basis = basis,
        bernstein.basis = bernstein.basis,
        s = s,
        deriv = deriv
      ))
      expr <- substitute(base::local({
        old.ctx <- getOption("npRmpi.autodispatch.context", FALSE)
        old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
        options(npRmpi.autodispatch.context = TRUE)
        options(npRmpi.autodispatch.disable = TRUE)
        on.exit(options(npRmpi.autodispatch.context = old.ctx), add = TRUE)
        on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
        result <- tryCatch({
          value <- if (NOEX) {
            get("npreghat.rbandwidth", envir = asNamespace("npRmpi"), inherits = FALSE)(
              bws = BWS,
              txdat = TXDAT,
              y = YDAT,
              output = OUTPUT,
              s = SVAL,
              deriv = DERIV,
              degree = DEGREE,
              basis = BASIS,
              bernstein.basis = BERN,
              ridge = RIDGE,
              leave.one.out = LOO,
              .np.require.finite = REQUIRE_FINITE,
              .np.defer.empty.rows = TRUE
            )
          } else {
            get("npreghat.rbandwidth", envir = asNamespace("npRmpi"), inherits = FALSE)(
              bws = BWS,
              txdat = TXDAT,
              exdat = EXDAT,
              y = YDAT,
              output = OUTPUT,
              s = SVAL,
              deriv = DERIV,
              degree = DEGREE,
              basis = BASIS,
              bernstein.basis = BERN,
              ridge = RIDGE,
              leave.one.out = LOO,
              .np.require.finite = REQUIRE_FINITE,
              .np.defer.empty.rows = TRUE
            )
          }
          list(
            marker = "npRmpi.npreghat.rank.local.result.v1",
            ok = TRUE,
            value = value,
            condition = NULL
          )
        }, error = function(e) {
          list(
            marker = "npRmpi.npreghat.rank.local.result.v1",
            ok = FALSE,
            value = NULL,
            condition = e
          )
        })
        result
      }), list(
        NOEX = no.ex,
        BWS = bws,
        TXDAT = txdat,
        EXDAT = if (no.ex) NULL else exdat,
        YDAT = y,
        OUTPUT = output,
        SVAL = s,
        DERIV = deriv,
        DEGREE = degree,
        BASIS = basis,
        BERN = bernstein.basis,
        RIDGE = ridge,
        LOO = leave.one.out,
        REQUIRE_FINITE = require.finite
      ))
      rank.result <- .npRmpi_bcast_cmd_expr(expr, comm = 1L, caller.execute = TRUE)
      if (!is.list(rank.result) ||
          !identical(rank.result[["marker", exact = TRUE]],
                     "npRmpi.npreghat.rank.local.result.v1") ||
          !is.logical(rank.result[["ok", exact = TRUE]]) ||
          length(rank.result[["ok", exact = TRUE]]) != 1L) {
        stop("npreghat active-pool result envelope is malformed", call. = FALSE)
      }
      if (!isTRUE(rank.result[["ok", exact = TRUE]])) {
        condition <- rank.result[["condition", exact = TRUE]]
        if (inherits(condition, "condition"))
          stop(condition)
        stop("npreghat active-pool evaluation failed without a condition", call. = FALSE)
      }
      value <- rank.result[["value", exact = TRUE]]
      empty.rows <- attr(value, ".np.empty.rows", exact = TRUE)
      if (!is.null(empty.rows))
        attr(value, ".np.empty.rows") <- NULL
      return(.npreghat_finish_empty_rows(value, empty.rows, defer = defer.empty))
    }

    output <- match.arg(output)
    if (!is.numeric(ridge) || length(ridge) != 1L ||
        !is.finite(ridge) || ridge < 0)
      stop("'ridge' must be one finite nonnegative number", call. = FALSE)
    constraint.output <- identical(output, "constraint")
    matrix.output <- identical(output, "matrix") || constraint.output
    dots <- private.dots
    npRejectLegacyLpArgs(names(dots), where = "npreghat")

    allow.empty.rows <- !missing(exdat) &&
      !isTRUE(dots[[".np.require.finite", exact = TRUE]])
    finish.empty.rows <- function(value, rows) {
      .npreghat_finish_empty_rows(value, rows,
        defer = isTRUE(dots[[".np.defer.empty.rows", exact = TRUE]]))
    }

    txdat <- toFrame(txdat)
    leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")

    if (!no.ex) {
      exdat <- toFrame(exdat)
      if (!(txdat %~% exdat))
        stop("'txdat' and 'exdat' are not similar data frames!")
    }
    if (!no.ex && leave.one.out)
      stop("you may not specify 'leave.one.out = TRUE' and provide evaluation data")

    if (length(bws$bw) != ncol(txdat))
      stop("length of bandwidth vector does not match number of columns of 'txdat'")

    npValidateRegressionNnLowerBound(bws, where = "npreghat")

    if ((any(bws$icon) &&
         !all(vapply(txdat[, bws$icon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
        (any(bws$iord) &&
         !all(vapply(txdat[, bws$iord, drop = FALSE], inherits, logical(1), "ordered"))) ||
        (any(bws$iuno) &&
         !all(vapply(txdat[, bws$iuno, drop = FALSE], inherits, logical(1), "factor"))))
      stop("supplied bandwidths do not match 'txdat' in type")

    if (!is.null(y)) {
      y <- .np_hat_response(y, bws$ydati)
      if (is.factor(y) || is.vector(y)) {
        if (length(y) != nrow(txdat))
          stop("length of 'y' must match the number of training rows in 'txdat'")
        y <- matrix(as.double(y), ncol = 1L)
      } else {
        y <- as.matrix(y)
        if (nrow(y) != nrow(txdat))
          stop("number of rows in 'y' must match the number of training rows in 'txdat'")
      }
    }

    keep.rows <- rep_len(TRUE, nrow(txdat))
    rows.omit <- .np_current_rows_omit(txdat)
    if (!is.null(y))
      rows.omit <- union(rows.omit, attr(na.omit(as.data.frame(y)), "na.action"))

    if (length(rows.omit) > 0L)
      keep.rows[as.integer(rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Training data has no rows without NAs")

    txdat <- .np_data_rows(txdat, keep.rows)
    if (!is.null(y))
      y <- y[keep.rows, , drop = FALSE]

    if (!no.ex) {
      keep.eval <- rep_len(TRUE, nrow(exdat))
      rows.omit.eval <- .np_current_rows_omit(exdat)
      if (length(rows.omit.eval) > 0L)
        keep.eval[as.integer(rows.omit.eval)] <- FALSE
      if (!any(keep.eval))
        stop("Evaluation data has no rows without NAs")
      exdat <- .np_data_rows(exdat, keep.eval)
    }

    operator.spec <- .npreghat_operator_spec(
      bws = bws,
      degree = degree,
      basis = basis,
      bernstein.basis = bernstein.basis,
      s = s,
      deriv = deriv,
      con.names = names(txdat)[which(bws$icon)]
    )
    regtype <- operator.spec$regtype
    ncon <- operator.spec$ncon
    degree <- operator.spec$degree
    basis <- operator.spec$basis
    bernstein.basis <- operator.spec$bernstein.basis
    s <- operator.spec$s
    reg.spec <- operator.spec$reg.spec
    # Bind the resolved state at the computation owner, not in the pure
    # specification helper whose local bandwidth copy is not returned.
    if (!identical(reg.spec.raw, reg.spec))
      bws[names(reg.spec)] <- reg.spec
    constant.basis <- operator.spec$constant.basis
    first.derivative.request <- operator.spec$first.derivative.request
    simple.operator.request <- operator.spec$simple.operator.request
    lp.degree0.lc.derivative.route <- operator.spec$lp.degree0.lc.derivative.route
    direct.apply.compatible <- operator.spec$direct.apply.compatible
    lc.derivative.exact.route <- operator.spec$lc.derivative.exact.route
    beta.kernel <- identical(bws[["ckertype", exact = TRUE]], "beta")
    beta.lp.first.empty <- beta.kernel && first.derivative.request &&
      identical(reg.spec$regtype.engine, "lp") && !constant.basis

    direct.apply <- identical(output, "apply") &&
      !is.null(y) &&
      !isTRUE(leave.one.out) &&
      (ncol(y) == 1L) &&
      simple.operator.request &&
      direct.apply.compatible &&
      !lc.derivative.exact.route

    exact.lc.kernel.route <- !isTRUE(leave.one.out) &&
      !any(s > 0L) &&
      constant.basis &&
      (bws[["ncon", exact = TRUE]] > 0L)

    exact.lp.kernel.route <- !isTRUE(leave.one.out) &&
      simple.operator.request &&
      identical(reg.spec$regtype.engine, "lp") &&
      !constant.basis &&
      !lp.degree0.lc.derivative.route &&
      (bws$ncon > 0L)

    exact.beta.native.route <- beta.kernel &&
      !isTRUE(leave.one.out) &&
      simple.operator.request &&
      !lc.derivative.exact.route &&
      (bws$ncon > 0L)

    native.loo.route <- .npreghat_native_loo_capability(
      bws = bws,
      regtype.engine = reg.spec$regtype.engine,
      degree = reg.spec$degree.engine,
      basis = reg.spec$basis.engine,
      bernstein.basis = reg.spec$bernstein.basis.engine,
      s = s,
      leave.one.out = leave.one.out
    )

    # The two fully pooled binary factors contribute a constant weight.
    # Both support modes retain the ridge from the fitted slope owner.
    pooled.slope <- first.derivative.request && bws$nuno == 2L && bws$nord == 0L &&
      bws$ncon == 1L && identical(output,"matrix") && identical(bws$type,"generalized_nn") &&
      identical(bws$ckertype,"gaussian") && bws$ckerorder == 2L && bws$ckerbound %in% c("fixed", "none") &&
      identical(reg.spec$degree.engine,2L) && identical(reg.spec$basis.engine,"glp") &&
      identical(bws$ukertype,"aitchisonaitken") && !npRegressionHasExtendedNn(bws) &&
      identical(unname(lengths(bws$xdati$all.dlev[bws$iuno])),c(2L,2L)) &&
      .np_physical_bandwidth(bws)[bws$icon] <= nrow(txdat)-1L &&
      all(.np_physical_bandwidth(bws)[bws$iuno] == 0.5)
    fitted.capture.route <- (.npreghat_fitted_capture_scope(bws) ||
      (pooled.slope && identical(bws$ckerbound, "fixed"))) &&
      !isTRUE(leave.one.out) && ridge==0 &&
      identical(reg.spec$regtype.engine,"lp") && !constant.basis &&
      sum(s>0L)<=1L && !direct.apply

    exact.core.route <- fitted.capture.route || native.loo.route ||
      (!isTRUE(leave.one.out) &&
       simple.operator.request &&
       (
         exact.lc.kernel.route ||
         exact.lp.kernel.route ||
         lp.degree0.lc.derivative.route ||
         lc.derivative.exact.route ||
         exact.beta.native.route
       ))

    native.lp.mean.matrix.route <- .npreghat_native_matrix_candidate(
      bws = bws,
      output = output,
      regtype.engine = reg.spec$regtype.engine,
      degree = reg.spec$degree.engine,
      basis = reg.spec$basis.engine,
      bernstein.basis = reg.spec$bernstein.basis.engine,
      s = s,
      leave.one.out = leave.one.out
    )

    native.lp.mean.apply.route <-
      .npreghat_native_lp_mean_apply_candidate(
        bws = bws,
        output = output,
        y = y,
        regtype.engine = reg.spec$regtype.engine,
        degree = reg.spec$degree.engine,
        basis = reg.spec$basis.engine,
        bernstein.basis = reg.spec$bernstein.basis.engine,
        s = s,
        leave.one.out = leave.one.out
    )

    # These canonical owners implement automatic numerical ridging, not a
    # caller-specified ridge. Never silently discard that explicit request or
    # reroute it to a different computational owner.
    if (ridge != 0 && (native.loo.route || native.lp.mean.apply.route ||
        direct.apply || exact.core.route ||
        .npreghat_native_apply_candidate(
          bws, output, y, reg.spec$regtype.engine, reg.spec$degree.engine,
          reg.spec$basis.engine, reg.spec$bernstein.basis.engine, s,
          leave.one.out)))
      stop("npreghat: nonzero 'ridge' is not supported for this operator; use ridge = 0 for the existing automatic numerical ridging policy",
           call. = FALSE)

    groups <- if (!leave.one.out && simple.operator.request && ridge == 0)
      .np_regression_global_groups(bws, txdat[[1L]],
        if (no.ex) txdat[[1L]] else exdat[[1L]])
    if (!is.null(groups) && !any(groups > 0L)) groups <- NULL
    if (!is.null(groups) && identical(output, "apply")) {
      if (is.null(y)) stop("argument 'y' is required when output='apply'")
      out <- .np_regression_hat_groups(bws, txdat, if (no.ex) NULL else exdat,
        groups, s, constant.basis, y, allow.empty.rows)
      empty <- attr(out, ".np.empty.rows", exact = TRUE)
      attr(out, ".np.empty.rows") <- attr(out, "ridge.used") <- NULL
      if (ncol(out) == 1L) out <- as.vector(out)
      else colnames(out) <- .npreghat_apply_colnames(y)
      return(finish.empty.rows(out, empty))
    }
    if(fitted.capture.route && identical(output,"apply")) {
      out <- .npRmpi_with_local_regression(.npreghat_fitted_capture(bws,txdat,
        if(no.ex)NULL else exdat,s,y=y,apply=TRUE,allow.empty.rows=allow.empty.rows))
      empty.rows <- attr(out,".np.empty.rows",exact=TRUE)
      attr(out,".np.empty.rows") <- NULL
      attr(out,"ridge.used") <- NULL
      colnames(out) <- .npreghat_apply_colnames(y)
      if(ncol(out)==1L) out <- as.vector(out)
      return(finish.empty.rows(out,empty.rows))
    }

    if (native.loo.route && identical(output, "apply")) {
      out <- .npRmpi_with_local_regression(.npreghat_exact_lp_apply_from_regression_core(
        bws = bws,
        txdat = txdat,
        y = y,
        exdat = NULL,
        basis = reg.spec$basis.engine,
        degree = reg.spec$degree.engine,
        bernstein.basis = reg.spec$bernstein.basis.engine,
        s = s,
        leave.one.out = TRUE
      ))
      response.names <- .npreghat_apply_colnames(y)
      if (!identical(colnames(out), response.names))
        colnames(out) <- response.names
      ridge.used <- .npreghat_native_ridge_used(
        out, nrow(txdat), "npreghat leave-one-out apply owner"
      )
      if (ncol(out) == 1L) {
        out <- as.vector(out)
        attr(out, "ridge.used") <- ridge.used
      }
      return(out)
    }

    if (native.lp.mean.apply.route || .npreghat_native_apply_candidate(
      bws = bws,
      output = output,
      y = y,
      regtype.engine = reg.spec$regtype.engine,
      degree = reg.spec$degree.engine,
      basis = reg.spec$basis.engine,
      bernstein.basis = reg.spec$bernstein.basis.engine,
      s = s,
      leave.one.out = leave.one.out
    )) {
      apply.strategy <- if (native.lp.mean.apply.route) {
        "direct"
      } else {
        .npreghat_native_apply_strategy(
          ntrain = nrow(txdat),
          neval = if (no.ex) nrow(txdat) else nrow(exdat),
          nrhs = ncol(y)
        )
      }
      if (identical(apply.strategy, "direct")) {
        out <- .npRmpi_with_local_regression(.npreghat_exact_lp_apply_from_regression_core(
          bws = bws,
          txdat = txdat,
          y = y,
          exdat = if (no.ex) NULL else exdat,
          basis = reg.spec$basis.engine,
          degree = reg.spec$degree.engine,
          bernstein.basis = reg.spec$bernstein.basis.engine,
          s = s,
          allow.empty.rows = allow.empty.rows &&
            (native.lp.mean.apply.route || beta.lp.first.empty)
        ))
        empty.rows <- attr(out, ".np.empty.rows", exact = TRUE)
        if (!is.null(empty.rows))
          attr(out, ".np.empty.rows") <- NULL
        if (ncol(out) == 1L)
          return(finish.empty.rows(as.vector(out), empty.rows))
        response.names <- .npreghat_apply_colnames(y)
        if (!identical(colnames(out), response.names))
          colnames(out) <- response.names
        return(finish.empty.rows(out, empty.rows))
      }
    }

    if (direct.apply) {
      direct.args <- list(
        bws = bws,
        txdat = txdat,
        tydat = as.vector(y[, 1L]),
        exdat = if (no.ex) NULL else exdat,
        gradients = any(s > 0L),
        gradient.order = 1L,
        allow.empty.rows = allow.empty.rows && (!beta.kernel || beta.lp.first.empty) &&
          identical(reg.spec$regtype.engine, "lp")
      )
      direct.out <- .npRmpi_with_local_regression(do.call(.np_regression_direct, direct.args))

      if (!any(s > 0L))
        return(finish.empty.rows(as.vector(direct.out$mean),
          attr(direct.out, ".np.empty.rows", exact = TRUE)))

      target.cont <- which(s == 1L)
      target.col <- which(bws$icon)[target.cont]
      return(finish.empty.rows(as.vector(direct.out$grad[, target.col]),
        attr(direct.out, ".np.empty.rows", exact = TRUE)))
    }

    if (exact.core.route) {
      report.epa.ridge <- identical(output, "matrix") && exact.lp.kernel.route &&
        identical(bws[["ckertype"]], "epanechnikov") && bws[["ckerorder"]] == 2L &&
        identical(bws[["type"]], "adaptive_nn") && identical(bws[["ckerbound"]], "none") &&
        bws$ncon == 1L && bws$nuno == 0L && bws$nord == 0L &&
        identical(reg.spec$basis.engine, "glp") && isTRUE(reg.spec$bernstein.basis.engine) &&
        reg.spec$degree.engine %in% 2:3
      # All grouping, solver and ridge choices have already been made.
      # A leave-one-out row always keeps its training identity.
      eval.points <- if (no.ex) NULL else exdat
      query.map <- NULL
      if (!leave.one.out && is.null(groups) && !beta.kernel &&
          .np_profile_query_type(bws[["type", exact = TRUE]], no.ex) &&
          (!no.ex || (nrow(txdat) >= 32L && !npUseContinuousTree(ncon, bws)))) {
        request <- if (no.ex) txdat else exdat
        query.map <- .np_profile_query(nrow(request), ncon, request,
          eligible = nrow(request) >= 16L && as.double(nrow(txdat))*nrow(request) <= 4194304)
        if (!is.null(query.map)) eval.points <- .np_data_rows(request, query.map$first)
      }
      H <- if (!is.null(groups)) {
        .np_regression_hat_groups(bws, txdat, eval.points, groups, s,
                                  constant.basis, allow.empty.rows = allow.empty.rows)
      } else if(fitted.capture.route) {
        .npRmpi_with_local_regression(.npreghat_fitted_capture(bws,txdat,
          eval.points,s,allow.empty.rows=allow.empty.rows))
      } else if (pooled.slope && identical(bws$ckerbound, "none") && exact.lp.kernel.route) {
        .npRmpi_with_local_regression(.npreghat_exact_matrix_from_core(
          bws, txdat, eval.points, s,
          allow.empty.rows = allow.empty.rows, capture.ridge = TRUE))
      } else if (exact.beta.native.route || native.lp.mean.matrix.route ||
                   native.loo.route ||
                   (lc.derivative.exact.route && !beta.kernel)) {
        .npRmpi_with_local_regression(.npreghat_exact_lp_matrix_from_regression_core(
          bws = bws,
          txdat = txdat,
          exdat = eval.points,
          s = s,
          basis = reg.spec$basis.engine,
          degree = reg.spec$degree.engine,
          bernstein.basis = reg.spec$bernstein.basis.engine,
          leave.one.out = native.loo.route,
          allow.empty.rows = allow.empty.rows &&
            (native.lp.mean.matrix.route || beta.lp.first.empty ||
             (lc.derivative.exact.route && !beta.kernel))
        ))
      } else if (lc.derivative.exact.route) {
        .npRmpi_with_local_regression(.npreghat_exact_lc_derivative_matrix_from_npksum_chunked(
          bws = bws,
          txdat = txdat,
          exdat = eval.points,
          s = s
        ))
      } else if (exact.lc.kernel.route) {
        .npRmpi_with_local_regression(.npreghat_exact_lc_matrix_from_kernel_weights(
          bws = bws,
          txdat = txdat,
          exdat = eval.points
        ))
      } else if (exact.lp.kernel.route) {
        .npRmpi_with_local_regression(.npreghat_exact_lp_matrix_from_kernel_weights(
          bws = bws,
          txdat = txdat,
          exdat = eval.points,
          s = s,
          basis = reg.spec$basis.engine,
          degree = reg.spec$degree.engine,
          bernstein.basis = reg.spec$bernstein.basis.engine,
          allow.empty.rows = allow.empty.rows,
          report.ridge = report.epa.ridge
        ))
      } else {
        .npreghat_exact_matrix_from_core(
          bws = bws,
          txdat = txdat,
          exdat = eval.points,
          s = s,
          allow.empty.rows = allow.empty.rows &&
            identical(reg.spec$regtype.engine, "lp")
        )
      }

      if (!is.null(query.map)) {
        H <- .np_profile_hat(H, query.map)
      }
      empty.rows <- attr(H, ".np.empty.rows", exact = TRUE)
      if (!is.null(empty.rows))
        attr(H, ".np.empty.rows") <- NULL
      if (identical(output, "apply")) {
        if (is.null(y))
          stop("argument 'y' is required when output='apply'")
        out <- H %*% y
        if (ncol(out) == 1L)
          out <- as.vector(out)
        return(finish.empty.rows(out, empty.rows))
      }

      if (constraint.output)
        return(finish.empty.rows(
          .np_hat_constraint_from_matrix(H, y, "npreghat"), empty.rows))

      # Empty LC rows have zero ridge. Only polynomial solves report NA there.
      grouped.lp <- !is.null(groups) && identical(reg.spec$regtype.engine, "lp")
      ridge.used <- if (grouped.lp || report.epa.ridge || (pooled.slope && exact.lp.kernel.route) ||
                        fitted.capture.route || exact.beta.native.route || native.lp.mean.matrix.route || native.loo.route) {
        .npreghat_native_ridge_used(
          H, nrow(H), "npreghat(..., output = 'matrix')", empty.rows
        )
      } else {
        rep.int(0.0, nrow(H))
      }
      if (!is.null(empty.rows) && identical(reg.spec$regtype.engine, "lp"))
        ridge.used[empty.rows == 1L] <- NA_real_

      class(H) <- c("npreghat", "matrix")
      attr(H, "bws") <- bws
      attr(H, "txdat") <- txdat
      attr(H, "exdat") <- if (no.ex) txdat else exdat
      attr(H, "trainiseval") <- no.ex
      attr(H, "regtype") <- regtype
      attr(H, "degree") <- degree
      attr(H, "basis") <- basis
      attr(H, "bernstein.basis") <- bernstein.basis
      attr(H, "s") <- s
      attr(H, "leave.one.out") <- leave.one.out
      attr(H, "ridge.used") <- ridge.used
      attr(H, "ridge") <- ridge
      attr(H, "rows.omit") <- rows.omit
      attr(H, "call") <- match.call(expand.dots = FALSE)

      if (!is.null(y)) {
        Hy <- H %*% y
        if (ncol(Hy) == 1L)
          Hy <- as.vector(Hy)
        attr(H, "Hy") <- Hy
      }

      return(finish.empty.rows(H, empty.rows))
    }

    if (any(s > degree))
      stop("requested derivative order in 's' exceeds local polynomial degree")

    kw.args <- list(
      txdat = txdat,
      bws = bws,
      return.kernel.weights = TRUE,
      bandwidth.divide = TRUE,
      .np.internal.bandwidth.divide.weights = identical(bws$type, "adaptive_nn"),
      .np.internal.fold.geometry = TRUE,
      leave.one.out = leave.one.out
    )
    if (!no.ex)
      kw.args$exdat <- exdat

    use.local.kw <- identical(bws$type, "generalized_nn") &&
      identical(reg.spec$regtype.engine, "lp") &&
      .npRmpi_rank_local_regression_context(comm = 1L)

    kw <- if (use.local.kw) {
      direct.kw.args <- kw.args[intersect(
        names(kw.args),
        c("bws", "txdat", "exdat", "leave.one.out", "bandwidth.divide")
      )]
      do.call(.np_kernel_weights_direct, direct.kw.args)
    } else {
      kw.obj <- do.call(npksum.default, kw.args)
      kw.obj$kw
    }

    if (is.null(kw))
      stop("kernel-weight extraction failed")

    if (!is.matrix(kw))
      kw <- matrix(kw, nrow = nrow(txdat))
    if (leave.one.out && no.ex && nrow(kw) == ncol(kw))
      diag(kw) <- 0.0

    ntrain <- nrow(txdat)
    neval <- ncol(kw)

    W <- W.lp(
      xdat = txdat,
      degree = degree,
      basis = basis,
      bernstein.basis = bernstein.basis
    )

    eval.data <- if (no.ex) txdat else exdat
    W.eval <- W.lp(
      xdat = txdat,
      exdat = if (no.ex) NULL else eval.data,
      degree = degree,
      gradient.vec = if (any(s > 0L)) s else NULL,
      basis = basis,
      bernstein.basis = bernstein.basis
    )

    if (!is.matrix(W.eval))
      W.eval <- matrix(W.eval, nrow = neval)

    if (nrow(W.eval) != neval)
      W.eval <- matrix(W.eval, nrow = neval, byrow = FALSE)

    ridge.used <- rep.int(0.0, neval)
    empty.rows <- NULL

    if (matrix.output) {
      H <- matrix(NA_real_, nrow = neval, ncol = ntrain)
    } else {
      if (is.null(y))
        stop("argument 'y' is required when output='apply'")
      out <- matrix(0.0, nrow = neval, ncol = ncol(y))
    }

    for (i in seq_len(neval)) {
      solve.out <- .npreghat_solve_eval(
        W = W,
        w.eval = W.eval[i, ],
        k = kw[, i],
        ridge.base = ridge,
        canonical.lp = TRUE,
        allow.empty.rows = allow.empty.rows
      )

      if (is.null(solve.out))
        stop(sprintf("failed to solve local hat system at evaluation row %d", i))

      ridge.used[i] <- solve.out$ridge
      if (isTRUE(solve.out[["empty", exact = TRUE]])) {
        if (is.null(empty.rows)) empty.rows <- integer(neval)
        empty.rows[i] <- 1L
      }
      h.row <- kw[, i] * drop(W %*% solve.out$v)

      if (matrix.output) {
        H[i, ] <- h.row
      } else {
        out[i, ] <- drop(crossprod(h.row, y))
      }
    }

    if (identical(output, "apply")) {
      if (ncol(out) == 1L)
        return(finish.empty.rows(as.vector(out), empty.rows))
      response.names <- .npreghat_apply_colnames(y)
      if (!identical(colnames(out), response.names))
        colnames(out) <- response.names
      return(finish.empty.rows(out, empty.rows))
    }

    if (constraint.output)
      return(finish.empty.rows(
        .np_hat_constraint_from_matrix(H, y, "npreghat"), empty.rows))

    class(H) <- c("npreghat", "matrix")
    attr(H, "bws") <- bws
    attr(H, "txdat") <- txdat
    attr(H, "exdat") <- if (no.ex) txdat else exdat
    attr(H, "trainiseval") <- no.ex
    attr(H, "regtype") <- regtype
    attr(H, "degree") <- degree
    attr(H, "basis") <- basis
    attr(H, "bernstein.basis") <- bernstein.basis
    attr(H, "s") <- s
    attr(H, "leave.one.out") <- leave.one.out
    attr(H, "ridge.used") <- ridge.used
    attr(H, "ridge") <- ridge
    attr(H, "rows.omit") <- rows.omit
    attr(H, "call") <- match.call(expand.dots = FALSE)

    if (!is.null(y)) {
      Hy <- H %*% y
      if (ncol(Hy) == 1L)
        Hy <- as.vector(Hy)
      attr(H, "Hy") <- Hy
    }

    finish.empty.rows(H, empty.rows)
  }

npreghat.default <-
  function(bws, ...){
    stop("unsupported 'bws' type; provide an 'rbandwidth' or 'npregression' object")
  }

npreghat.NULL <- npreghat.default

predict.npreghat <-
  function(object,
           newdata = NULL,
           y = NULL,
           output = c("matrix", "apply", "constraint"),
           s = attr(object, "s"),
           leave.one.out = attr(object, "leave.one.out"),
           deriv = NULL,
           ...){
    output <- match.arg(output)
    bws <- attr(object, "bws")
    txdat <- attr(object, "txdat")
    dots <- list(...)

    if (is.null(bws) || is.null(txdat))
      stop("object does not carry 'bws' and training data attributes")

    object.s <- attr(object, "s")
    if (!is.null(dots[["exdat", exact = TRUE]]))
      newdata <- NULL
    object.loo <- attr(object, "leave.one.out")
    if (is.null(object.loo))
      object.loo <- FALSE

    no.recompute <- is.null(newdata) &&
      length(dots) == 0L &&
      (missing(deriv) || is.null(deriv)) &&
      (missing(s) || identical(s, object.s)) &&
      (missing(leave.one.out) || identical(leave.one.out, object.loo))

    if (no.recompute) {
      if (identical(output, "matrix"))
        return(object)

      y <- .np_hat_response(y, bws$ydati)
      if (identical(output, "apply")) {
        if (is.null(y))
          stop("argument 'y' is required when output='apply'")
        out <- object %*% y
        if (ncol(out) == 1L)
          return(as.vector(out))
        return(out)
      }

      return(.np_hat_constraint_from_matrix(object, y, "npreghat"))
    }

    leave.one.out <- if (is.null(leave.one.out)) FALSE else leave.one.out
    if (missing(s) && !is.null(deriv))
      s <- NULL
    call.args <- list(
      bws = bws,
      txdat = txdat,
      y = y,
      output = output,
      s = s,
      deriv = deriv,
      degree = attr(object, "degree"),
      basis = attr(object, "basis"),
      bernstein.basis = attr(object, "bernstein.basis"),
      ridge = if (is.null(attr(object, "ridge", exact = TRUE))) 0 else attr(object, "ridge", exact = TRUE),
      leave.one.out = leave.one.out
    )
    if (!is.null(newdata))
      newdata <- if (is.null(bws$formula)) {
        .np_native_newdata_parts(
          newdata, list(exdat = bws$xnames), "predict.npreghat")$exdat
      } else .npreghat_formula_eval_data(bws, newdata)
    if (!is.null(newdata))
      call.args$exdat <- newdata
    else if (!isTRUE(leave.one.out) &&
             !isTRUE(attr(object, "trainiseval", exact = TRUE)))
      call.args$exdat <- attr(object, "exdat")
    do.call(npreghat, .np_args_with_defaults(call.args, dots))
  }

print.npreghat <- function(x, ...) {
  s <- attr(x, "s")
  cat("\nNonparametric hat operator:", nrow(x), "evaluation x", ncol(x), "training\n")
  cat("regtype:", attr(x, "regtype"),
      "| basis:", attr(x, "basis"),
      "| s:", if (length(s)) paste(s, collapse = ",") else "none", "\n")
  invisible(x)
}
