.npreg_owned_dispatch_call <- function(context) {
  call <- context$expanded
  if (identical(context$public, FALSE)) {
    if (!identical(call[[1L]], quote(npreg.rbandwidth)))
      stop("invalid private regression fit dispatch owner", call. = FALSE)
    # The auxiliary entry already selected this package leaf. Its public
    # wrapper is absent from the dynamic stack; retain the declared owner.
    attr(call, ".npRmpi.bound.call.owner") <- TRUE
  }
  call
}

# Required inference/refit consumers must not publish partial external fits.
.npreg_report_variance_unavailable <- function(native.output) {
  if (isTRUE(attr(native.output, ".np.variance.unavailable", exact = TRUE))) {
    comm <- if (mpi.comm.size(1L) > 0L) 1L else 0L
    if (mpi.comm.rank(comm) == 0L)
      .npRmpi_defer_named_warning(.np_warning(paste0(
        "Some standard errors are unavailable because the fitted smoother ",
        "leaves no residual information for observations used by those estimates. ",
        "Point estimates are unchanged.")))
  }
  invisible(NULL)
}

.npreg_complete <- function(...) {
  args <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
  args[[".np.require.complete"]] <- TRUE
  do.call(npreg, args)
}

.npreg_merge_empty_rows <- function(current, incoming) {
  if(is.null(incoming)) return(current)
  if(is.null(current)) return(incoming)
  if(length(current) != length(incoming))
    stop("internal external-row metadata length mismatch", call. = FALSE)
  out <- as.integer(current == 1L | incoming == 1L)
  names(out) <- if(!is.null(names(current))) names(current) else names(incoming)
  out
}

.npreg_finish_empty_rows <- function(value, flags = NULL,
                                     omitted = integer(0), defer = FALSE,
                                     owner = "npreg", row.labels = NULL) {
  if(is.null(flags)) flags <- attr(value, ".np.empty.rows", exact = TRUE)
  if(is.null(flags)) return(value)
  attr(value, ".np.empty.rows") <- NULL
  # Preserve caller row labels through the existing distributed return.
  if(length(row.labels) == length(flags)) names(flags) <- row.labels
  labels <- if(!is.null(names(flags))) names(flags)[flags == 1L] else NULL
  if(length(omitted)) {
    complete <- setdiff(seq_len(length(flags) + length(omitted)), omitted)
    expanded <- integer(length(flags) + length(omitted))
    expanded[complete] <- flags
    if(!is.null(names(flags))) {
      names(expanded) <- as.character(seq_along(expanded))
      names(expanded)[complete] <- names(flags)
    }
    flags <- expanded
  }
  if(defer) {
    attr(value, ".np.empty.rows") <- flags
    return(value)
  }
  comm <- if(mpi.comm.size(1L) > 0L) 1L else 0L
  if(mpi.comm.rank(comm) != 0L) return(value)
  rows <- which(flags == 1L)
  if(is.null(labels)) labels <- rows
  .np_warning(sprintf(
    "%s: all computed kernel weights are zero for a fit or contrast at %d external evaluation row(s) (%s%s); returning NA for undefined output components",
    owner, length(rows), paste(utils::head(labels, 8L), collapse = ", "),
    if(length(rows) > 8L) ", ..." else ""), call. = FALSE)
  value
}

# Each callback belongs to one public plot invocation. Grid/row identifiers
# distinguish separate evaluation grids; required failures never call finish.
.npreg_plot_empty_publisher <- function(owner = "plot()") {
  state <- new.env(hash = FALSE, parent = emptyenv())
  state$rows <- character()
  state$grid <- 0L
  list(record = function(flags, labels = NULL) {
    state$grid <- state$grid + 1L
    if(is.null(flags)) return(invisible(NULL))
    missing <- which(flags == 1L)
    state$rows <- c(state$rows, paste0(state$grid, "/", missing))
    invisible(NULL)
  }, finish = function() {
    if(length(state$rows))
      .npreg_finish_empty_rows(list(), rep.int(1L, length(state$rows)),
        owner = paste0(owner, " [grid/row]"), row.labels = state$rows)
    invisible(NULL)
  })
}

.npreg_publish_plot_rows <- function(value, flags = NULL, report = NULL,
                                      omitted = integer(0), row.labels = NULL,
                                      owner = "plot()") {
  if(is.null(flags)) flags <- attr(value, ".np.empty.rows", exact = TRUE)
  if(is.null(report))
    return(.npreg_finish_empty_rows(value, flags, omitted = omitted,
      row.labels = row.labels, owner = owner))
  if(!is.null(flags)) {
    value <- .npreg_finish_empty_rows(value, flags, omitted = omitted,
      row.labels = row.labels, defer = TRUE)
    flags <- attr(value, ".np.empty.rows", exact = TRUE)
    attr(value, ".np.empty.rows") <- NULL
  }
  report(flags, names(flags))
  value
}

.npreg_finish_plot_call <- function(expr, publisher) {
  result <- withVisible(force(expr))
  publisher$finish()
  if(result$visible) result$value else invisible(result$value)
}

npreg <-
  function(bws, ...){
  .np_profile_enabled()
  if (!missing(bws)) .np_shape_guard(bws)
    mc <- match.call(expand.dots = FALSE)
    .np_validate_public_dots(mc[["..."]], "npreg")
    if (!missing(bws) && "na.action" %in% names(mc[["..."]]))
      .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npreg")
    args <- .np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment(),
      data.roles = c("txdat", "tydat"),
      call = sys.call(), caller = parent.frame())
    npRejectLegacyBooleanErrors(args, "npreg")

    # Raw formulas must reach npregbw.formula before a fitting frame is made:
    # the constructor records the time alignment for lagged ts variables.
    if (!missing(bws)){
      if (is.recursive(bws)){
        if (length(args) && inherits(bws, "rbandwidth"))
          .np_check_saved_bandwidth_formula(bws, args, "npreg")
        if (!is.null(bws$formula) && is.null(args$txdat))
          UseMethod("npreg",bws$formula)
        else if (is.null(bws$call) && !is.null(bws[[".np.native.training", exact = TRUE]]) && is.null(args$txdat))
          return(npreg.call(bws, ...))
        else if (!is.null(bws$call) && is.null(args$txdat))
          UseMethod("npreg",bws$call)
        else if (!is.call(bws))
          UseMethod("npreg",bws)
        else
          UseMethod("npreg",NULL)
      } else {
        UseMethod("npreg", NULL)
      }
    } else {
      UseMethod("npreg", NULL)
    }
  }

.np_regression_output_request <- function(se, gradients, gradient.errors = NULL) {
  se <- npValidateScalarLogical(se, "se")
  gradients <- npValidateScalarLogical(gradients, "gradients")
  if (is.null(gradient.errors))
    gradient.errors <- se && gradients
  else
    gradient.errors <- npValidateScalarLogical(gradient.errors, ".np.gradient.errors")
  if (gradient.errors && !(se && gradients))
    stop("gradient errors require both se=TRUE and gradients=TRUE", call. = FALSE)
  # Masks 0--3 retain their existing meaning. Bit 4 omits only derivative
  # errors for an internal consumer that still needs mean SE and derivatives.
  as.integer(se) + 2L * as.integer(gradients) +
    if (se && gradients && !gradient.errors) 4L else 0L
}

.npreg_fit_tree_code <- function(bws, ncon, ncat) {
  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = "npreg tree routing",
    ncon.field = "ncon"
  )
  code <- npDoTreeOrCategoricalCompress(ncon = ncon, ncat = ncat, bws = bws)

  if (!identical(code, DO_TREE_YES))
    return(code)

  if (!identical(reg.spec$regtype.engine, "lc")) {
    if (bws[["type", exact = TRUE]] %in% c("generalized_nn", "adaptive_nn") &&
        identical(npTreeMode(), "on") &&
        npTreeAutoKernelEligible(bws = bws) &&
        identical(as.integer(bws[["ckerorder", exact = TRUE]]), 2L) &&
        identical(bws[["ckerbound", exact = TRUE]], "none"))
      return(code)
    return(DO_TREE_NO)
  }

  code
}

.npreg_glp_categorical_gradients_from_npreghat <- function(bws,
                                                            txdat,
                                                            tydat,
                                                            exdat,
                                                            grad,
                                                            where) {
  cat.idx <- which(bws$iuno | bws$iord)
  if (!length(cat.idx))
    return(grad)

  evaldat <- if (is.null(exdat)) txdat else exdat
  eval.hat <- function(z) {
    as.vector(.npreghat_complete(
      bws = bws,
      txdat = txdat,
      exdat = z,
      y = tydat,
      output = "apply"
    ))
  }

  for (jj in cat.idx) {
    frames <- npCategoricalFirstDifferenceFrames(
      exdat = evaldat,
      index = jj,
      where = where
    )
    grad[, jj] <- eval.hat(frames$upper) - eval.hat(frames$lower)
  }

  grad
}

.npreg_glp_partial_gradients_from_npreghat <- function(bws,
                                                       txdat,
                                                       tydat,
                                                       exdat,
                                                       gradient.order,
                                                       available,
                                                       nrow.eval,
                                                       ncol.x) {
  grad <- matrix(NA_real_, nrow = nrow.eval, ncol = ncol.x)
  cont.idx <- which(bws$icon)

  for (jj in which(available)) {
    svec <- integer(bws$ncon)
    svec[jj] <- as.integer(gradient.order[jj])
    hat.args <- list(
      bws = bws,
      txdat = txdat,
      y = tydat,
      output = "apply",
      s = svec
    )
    if (!is.null(exdat))
      hat.args$exdat <- exdat

    grad[, cont.idx[jj]] <- as.vector(do.call(.npreghat_complete, hat.args))
  }

  .npreg_glp_categorical_gradients_from_npreghat(
    bws = bws,
    txdat = txdat,
    tydat = tydat,
    exdat = exdat,
    grad = grad,
    where = "npreg"
  )
}

npreg.formula <-
  function(bws, data = NULL, newdata = NULL, y.eval = FALSE,
           se = FALSE, ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npreg", data = data, newdata = newdata)


    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    npRejectLegacyBooleanErrors(dots, "npreg")
    se <- npValidateScalarLogical(se, "se")
    explicit.eval.exclude <- .npreg_explicit_eval_exclude(dots)

    mc <- match.call(expand.dots = FALSE)
    tt <- terms(bws)
    tmf <- if (!is.null(bws$call)) {
      m <- match(c("formula", "data", "subset", "na.action"),
                 names(bws$call), nomatch = 0)
      bws$call[c(1, m)]
    } else {
      mc <- match.call(expand.dots = FALSE)
      m <- match(c("bws", "data", "subset", "na.action"),
                 names(mc), nomatch = 0)
      tmf <- mc[c(1, m)]
      if ("bws" %in% names(tmf))
        names(tmf)[names(tmf) == "bws"] <- "formula"
      tmf
    }
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    if (!missing(data) && !is.null(data))
      tmf[["data"]] <- data
    mf.args <- as.list(tmf)[-1L]
    frame.state <- dots[[".np.formula.state", exact = TRUE]]
    dots$.np.formula.state <- NULL
    umf <- tmf <- if (is.null(frame.state)) .np_bws_formula_model_frame(
      bws, mf.args, data.override = !missing(data) && !is.null(data), overrides = dots) else
        .np_formula_frame_take(frame.state)
    if ("tydat" %in% names(dots)) {
      umf <- tmf <- .np_formula_replace_response(tmf, bws, dots[["tydat"]],
                                                 dots, data.override = !is.null(data))
      dots$tydat <- NULL
      dots$na.action <- NULL
    }
    tt <- attr(tmf, "terms")
    bws <- .np_bws_retain_fit_frame(bws, tmf)

    response.name <- attr(tmf, "names")[attr(attr(tmf, "terms"), "response")]
    tydat <- model.response(tmf)
    txdat <- tmf[, .np_formula_term_names(attr(attr(tmf, "terms"),"term.labels")), drop = FALSE]
    has.eval <- !is.null(newdata) && !("exdat" %in% names(dots))
    if (has.eval) {
      if (!y.eval){
        npValidateNewdataFormula(newdata, tt, include.response = FALSE)
        tt <- delete.response(tt)
      }
      
      if (y.eval)
        npValidateNewdataFormula(newdata, tt, include.response = TRUE)
      umf.args <- list(formula = tt, data = newdata)
      if (explicit.eval.exclude)
        umf.args$na.action <- stats::na.exclude
      umf <- do.call(.np_formula_model_frame, umf.args, envir = parent.frame())
      emf <- umf

      if (y.eval)
        eydat <- model.response(emf)
      
      exdat <- emf[, .np_formula_term_names(attr(attr(emf, "terms"),"term.labels")), drop = FALSE]
    }

    reg.bws <- if (!is.null(dots[["bws", exact = TRUE]])) {
      out <- dots[["bws", exact = TRUE]]
      dots[["bws"]] <- NULL
      out
    } else {
      bws
    }
    dots$.np.formula.state <- NULL

    reg.args <- list(txdat = txdat, tydat = tydat, bws = reg.bws)
    if (has.eval) {
      reg.args$exdat <- exdat
      if (y.eval)
        reg.args$eydat <- eydat
    }
    dots$na.action <- NULL
    ev <- do.call(npreg, c(reg.args, list(se = se), .np_formula_options(dots, "npreg.formula")))
    if (!is.null(ev$bws)) {
      preserve.bws.call <- inherits(bws, "rbandwidth") && !is.null(bws$call)
      bw.call <- mc[c(1, match(c("bws", "data", "subset", "na.action"),
                               names(mc), nomatch = 0))]
      if ("bws" %in% names(bw.call))
        names(bw.call)[names(bw.call) == "bws"] <- "formula"
      bw.call[[1L]] <- quote(npregbw)
      environment(bw.call) <- parent.frame()
      ev$bws$call <- if (preserve.bws.call) bws$call else bw.call
      ev$bws$formula <- if (preserve.bws.call && !is.null(bws$formula)) bws$formula else bws
      ev$bws$terms <- if (preserve.bws.call && !is.null(bws$terms)) bws$terms else attr(tmf, "terms")
      ev$bws$rows.omit <- as.vector(attr(tmf, "na.action"))
      ev$bws$nobs.omit <- length(ev$bws$rows.omit)
    }
    ev <- .np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame())
    ev$call <- .np_public_replay_call(match.call(expand.dots = FALSE), "npreg")
    environment(ev$call) <- parent.frame()

    if (length(response.name) == 1L && !is.na(response.name) && nzchar(response.name)) {
      if (!is.null(ev$bws))
        ev$bws$ynames <- response.name
    }

    if (explicit.eval.exclude && !isTRUE(ev$trainiseval)) {
      # Frame omissions index the original rows; native omissions index the
      # remaining frame. Keep their composition separate from training rows.
      eval.omit <- if (has.eval) {
        .npreg_compose_eval_omissions(attr(umf, "na.action"),
                                     ev$eval.rows.omit, nrow(umf), ev$nobs)
      } else {
        .npreg_eval_omit_indices(ev$eval.rows.omit)
      }
      train.action <- attr(tmf, "na.action")
      train.omit <- as.vector(train.action)
      ev$omit <- structure(eval.omit, class = "exclude")
      ev$rows.omit <- as.vector(eval.omit)
      ev$nobs.omit <- length(eval.omit)
      ev$train.rows.omit <- if (length(train.omit)) train.omit else NA
      ev$train.nobs.omit <- length(train.omit)
      ev$eval.rows.omit <- if (length(eval.omit)) as.vector(eval.omit) else NA
      ev$eval.nobs.omit <- length(eval.omit)
      ev <- .npreg_restore_eval_exclude(
        ev, fields = c("mean", "merr", if (ev$gradients) c("grad", "gerr")))
      if (ev$residuals)
        ev$resid <- naresid(train.action, ev$resid)
      return(ev)
    }

    ev$omit <- .np_formula_output_action(ev, umf, has.eval)
    ev$rows.omit <- as.vector(ev$omit)
    ev$nobs.omit <- length(ev$rows.omit)
    train.omit <- as.vector(attr(tmf, "na.action"))
    eval.omit <- if (isTRUE(ev$trainiseval)) integer(0) else as.vector(ev$omit)
    ev$train.rows.omit <- if (length(train.omit)) train.omit else NA
    ev$train.nobs.omit <- length(train.omit)
    ev$eval.rows.omit <- if (length(eval.omit)) eval.omit else NA
    ev$eval.nobs.omit <- length(eval.omit)

    ev$mean <- napredict(ev$omit, ev$mean)
    if (!is.null(ev$merr))
      ev$merr <- napredict(ev$omit, ev$merr)

    if(ev$gradients){
        ev$grad <- napredict(ev$omit, ev$grad)
        if (!is.null(ev$gerr))
          ev$gerr <- napredict(ev$omit, ev$gerr)
        certificate <- attr(ev, ".np.gradient.structural.zero", exact = TRUE)
        if (!is.null(certificate))
          attr(ev, ".np.gradient.structural.zero") <-
            napredict(ev$omit, certificate)
    }

    if(ev$residuals){
        # Residuals always belong to training rows, not the evaluation grid.
        ev$resid <- naresid(attr(tmf, "na.action"), ev$resid)
    }    
    return(ev)
  }

npreg.call <-
  function(bws, ...) {
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npreg", native = TRUE)

  .np_reject_native_data(substitute(list(...))[-1L])

    ev <- do.call(npreg, .np_retained_training_args(
      bws, c(txdat = "xdat", tydat = "ydat"), .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE), npreg.rbandwidth))
    ev <- .np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame())
    ev$call <- .np_public_replay_call(match.call(expand.dots = FALSE), "npreg")
    environment(ev$call) <- parent.frame()
    return(ev)
  }

.np_reg_fit_total <- function(bws, tnrow, enrow, se, reg.code) {
  base.total <- if (identical(as.character(bws$type)[1L], "adaptive_nn")) {
    as.integer(tnrow)
  } else {
    as.integer(enrow)
  }
  ordinary.hc0 <- isTRUE(se) &&
    as.integer(reg.code) %in% as.integer(c(REGTYPE_LP0, REGTYPE_LP))

  if (ordinary.hc0) as.integer(tnrow) + base.total else base.total
}

npreg.rbandwidth <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat = stop("training data 'tydat' missing"),
           exdat, eydat, gradient.order = 1L, gradients = FALSE,
           residuals = FALSE, se = FALSE,
           ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npreg", native = TRUE, native.eval = !missing(exdat))

  ev <- .np_regression_forward(.npreg_fit_impl, environment(),
    match.call(expand.dots = FALSE), match.call(), parent.frame(),
    substitute(tydat), substitute(list(...))[-1L], TRUE)
  .np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame())
}

.npreg_fit_impl <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat = stop("training data 'tydat' missing"),
           exdat, eydat, gradient.order = 1L, gradients = FALSE,
           residuals = FALSE, se = FALSE,
           ..., .np.context){
  .np_reject_native_data(.np.context$dots)

    fit.start <- proc.time()[3]
    gradients <- npValidateScalarLogical(gradients, "gradients")
    se <- npValidateScalarLogical(se, "se")
    residuals <- npValidateScalarLogical(residuals, "residuals")
    .npRmpi_require_active_slave_pool(where = "npreg()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    npRejectLegacyBooleanErrors(dots, "npreg")
    fit.progress.handoff <- isTRUE(dots$.np_fit_progress_handoff)
    reg.spec.raw <- npValidatedConditionalRegSpec(
      bws,
      where = "npreg",
      ncon.field = "ncon"
    )
    output.request <- .np_regression_output_request(
      se, gradients, dots[[".np.gradient.errors", exact = TRUE]])
    gradient.errors <- identical(output.request, 3L)
    regtype.raw <- reg.spec.raw$regtype
    if ("remin" %in% names(dots)) {
      warning("npreg: bandwidth-selection argument 'remin' is ignored when a bandwidth object is supplied",
              call. = FALSE)
      dots$remin <- NULL
    }
    if (isTRUE(gradients) && identical(regtype.raw, "lc")) {
      npValidateLcGradientOrder(
        regtype = regtype.raw,
        gradient.order = gradient.order,
        ncon = bws$ncon,
        where = "npreg"
      )
    }
    glp.gradient.order.raw <- if (identical(reg.spec.raw$regtype.engine, "lp")) {
      if (identical(regtype.raw, "lp")) {
        npValidateGlpGradientOrder(regtype = regtype.raw,
                                   gradient.order = gradient.order,
                                   ncon = bws$ncon)
      } else if (bws$ncon > 0L) {
        rep.int(1L, bws$ncon)
      } else {
        integer(0)
      }
    } else {
      NULL
    }
    lp.degree0.lc.gradient.raw <- isTRUE(gradients) &&
      npGlpDegree0FirstDerivativeLcOk(
        regtype.engine = reg.spec.raw$regtype.engine,
        degree.engine = reg.spec.raw$degree.engine,
        gradient.order = glp.gradient.order.raw,
        ncon = bws$ncon
      )
    glp.gradient.available.raw <- NULL
    glp.gradient.partial.raw <- FALSE
    if (isTRUE(gradients) &&
        identical(reg.spec.raw$regtype.engine, "lp") &&
        (bws$ncon > 0L)) {
      glp.gradient.available.raw <- npGlpGradientAvailability(
        regtype.engine = reg.spec.raw$regtype.engine,
        degree.engine = reg.spec.raw$degree.engine,
        gradient.order = glp.gradient.order.raw,
        ncon = bws$ncon
      )
      if (!any(glp.gradient.available.raw) &&
          (bws$nuno + bws$nord == 0L)) {
        npStopGlpGradientNoneAvailable(
          where = "npreg",
          action = "compute",
          degree.engine = reg.spec.raw$degree.engine,
          gradient.order = glp.gradient.order.raw,
          available = glp.gradient.available.raw,
          con.names = names(toFrame(txdat))[bws$icon]
        )
      }
      glp.gradient.partial.raw <- !lp.degree0.lc.gradient.raw &&
        any(!glp.gradient.available.raw)
    }
    if (isTRUE(gradients) &&
        identical(reg.spec.raw$regtype.engine, "lp") &&
        (bws$ncon > 0L) &&
        !lp.degree0.lc.gradient.raw &&
        all(reg.spec.raw$degree.engine == 0L) &&
        (bws$nuno + bws$nord == 0L)) {
      stop("regtype='lp' with degree=0 does not support derivatives; use gradients=FALSE for fitted/predicted values")
    }
    if (isTRUE(gradients) &&
        identical(reg.spec.raw$regtype.engine, "lp") &&
        !glp.gradient.partial.raw) {
      npValidateGlpGradientDegree(
        regtype.engine = reg.spec.raw$regtype.engine,
        degree.engine = reg.spec.raw$degree.engine,
        gradient.order = glp.gradient.order.raw,
        ncon = bws$ncon,
        where = "npreg"
      )
    }
    world.size <- .npRmpi_safe_int(mpi.comm.size(0))
    world.size <- if (is.na(world.size)) 1L else as.integer(world.size)

    use.spawn.local.exec <- .npRmpi_autodispatch_active() &&
      !isTRUE(.npRmpi_autodispatch_called_from_bcast()) &&
      (world.size <= 1L) &&
      identical(bws$type, "generalized_nn") &&
      identical(reg.spec.raw$regtype.engine, "lp") &&
      identical(reg.spec.raw$basis.engine, "glp") &&
      !isTRUE(reg.spec.raw$bernstein.basis.engine) &&
      (bws$ncon > 0L) &&
      all(reg.spec.raw$degree.engine == 1L) &&
      !isTRUE(gradients) &&
      !isTRUE(residuals) &&
      missing(eydat)

    .npRmpi_guard_no_auto_object_in_manual_bcast(bws, where = "npreg()")
    if (use.spawn.local.exec) {
      .npRmpi_bcast_cmd_expr(quote(invisible(NULL)), comm = 1L, caller.execute = FALSE)

      old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
      options(npRmpi.autodispatch.disable = TRUE)
      on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)

      local.args <- c(
        list(
          bws = .npRmpi_autodispatch_untag(bws),
          txdat = txdat,
          tydat = tydat,
          se = se,
          gradient.order = gradient.order,
          gradients = gradients,
          residuals = residuals
        ),
        if (!missing(exdat)) list(exdat = exdat) else NULL,
        dots
      )
      result <- do.call(npreg, local.args)
      return(.npRmpi_autodispatch_tag_result(result, mode = "auto"))
    }
    if (.npRmpi_autodispatch_active()) {
      dispatch.call <- .npreg_owned_dispatch_call(.np.context)
      dispatch.call$.np.defer.empty.rows <- TRUE
      result <- .npRmpi_autodispatch_call(dispatch.call, .np.context$caller, owner.name = "npreg.rbandwidth")
      if (is.list(result) && is.list(bws)) {
        has.nomad.optim <- (!is.null(bws$nomad.time) && is.finite(bws$nomad.time)) ||
          (!is.null(bws$powell.time) && is.finite(bws$powell.time))
        if ((is.null(result$nomad.time) || !is.finite(result$nomad.time)) &&
            !is.null(bws$nomad.time) && is.finite(bws$nomad.time))
          result$nomad.time <- as.double(bws$nomad.time)
        if ((is.null(result$powell.time) || !is.finite(result$powell.time)) &&
            !is.null(bws$powell.time) && is.finite(bws$powell.time))
          result$powell.time <- as.double(bws$powell.time)
        if (has.nomad.optim &&
            !is.null(bws$total.time) && is.finite(bws$total.time))
          result$optim.time <- as.double(bws$total.time)
        if (is.finite(result$optim.time) &&
            !is.null(result$fit.time) && is.finite(result$fit.time))
          result$total.time <- as.double(result$optim.time) + as.double(result$fit.time)
        if (is.list(result$bws)) {
          if ((is.null(result$bws$nomad.time) || !is.finite(result$bws$nomad.time)) &&
              !is.null(bws$nomad.time) && is.finite(bws$nomad.time))
            result$bws$nomad.time <- as.double(bws$nomad.time)
          if ((is.null(result$bws$powell.time) || !is.finite(result$bws$powell.time)) &&
              !is.null(bws$powell.time) && is.finite(bws$powell.time))
            result$bws$powell.time <- as.double(bws$powell.time)
          if ((is.null(result$bws$total.time) || !is.finite(result$bws$total.time)) &&
              !is.null(bws$total.time) && is.finite(bws$total.time))
            result$bws$total.time <- as.double(bws$total.time)
          if (is.null(result$bws$timing.profile) && is.list(bws$timing.profile))
            result$bws$timing.profile <- bws$timing.profile
        }
        result <- .npRmpi_restore_nomad_fit_bws_metadata(result, bws)
      }
      return(.npreg_finish_empty_rows(result,
        defer = isTRUE(dots[[".np.defer.empty.rows", exact = TRUE]])))
    }

    native.newdata <- dots[["newdata", exact = TRUE]]
    if (missing(exdat) && !is.null(native.newdata)) {
      native.eval <- .np_native_newdata_parts(
        native.newdata, list(exdat = bws$xnames), "npreg")
      exdat <- native.eval$exdat
    }

    no.ex = missing(exdat)
    no.ey = missing(eydat)
    npRejectLegacyLpArgs(names(dots), where = "npreg")
    warn.glp.gradient <- if (is.null(dots$warn.glp.gradient)) TRUE else isTRUE(dots$warn.glp.gradient)

    inference.bws <- if (isTRUE(dots[[".np.fit.inference", exact = TRUE]])) bws else NULL
    txdat = toFrame(txdat)
    bws <- .np_bws_retain_native_training(bws, xdat = txdat, ydat = tydat)

    if (.np.context$public) {
      .np_require_numeric_response(tydat, "npreg", "tydat")
      if (!no.ey)
        .np_require_numeric_response(eydat, "npreg", "eydat")
    }

    if (!(is.vector(tydat) || is.factor(tydat)))
      stop("'tydat' must be a vector or a factor")


    ## if no.ex then if !no.ey then ey and tx must match, to get oos errors
    ## alternatively if no.ey you get is errors
    ## if !no.ex then if !no.ey then ey and ex must match, to get oos errors
    ## alternatively if no.ey you get NO errors since we don't evaluate on the training
    ## data
    
     
    if (!no.ex){
      exdat = toFrame(exdat)

      if (! txdat %~% exdat )
        stop("'txdat' and 'exdat' are not similar data frames!")

      if (!no.ey){
        if (!(is.vector(eydat) || is.factor(eydat)))
          stop("'eydat' must be a vector or a factor")
        if (dim(exdat)[1] != length(eydat))
          stop("number of evaluation data 'exdat' and dependent data 'eydat' do not match")
        if (!identical(coarseclass(eydat),coarseclass(tydat)))
          stop("type of evaluation data 'eydat' does not match that of 'tydat'")
      }
      
    } else if(!no.ey) {
      if (dim(txdat)[1] != length(eydat))
        stop("number of training data 'txdat' and dependent data 'eydat' do not match")
    }

    if (length(bws$bw) != length(txdat))
      stop("length of bandwidth vector does not match number of columns of 'txdat'")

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
      where = "beta regression",
      regtype = bws[["regtype", exact = TRUE]],
      allow.categorical = TRUE,
      allow.general.lp = TRUE
    )
    npValidateRegressionNnLowerBound(bws, where = "npreg")
    npValidateRegressionExtendedNn(
      bws,
      where = "npreg",
      bandwidth.compute = FALSE
    )

    reg.spec <- npValidatedConditionalRegSpec(
      bws,
      where = "npreg",
      ncon.field = "ncon"
    )
    if (isTRUE(gradients) && bws$regtype %in% c("lc", "ll")) {
      npValidateFirstDerivativeOrder(
        regtype = bws$regtype,
        gradient.order = gradient.order,
        ncon = bws$ncon,
        where = "npreg"
      )
    }
    glp.gradient.order <- if (identical(reg.spec$regtype.engine, "lp")) {
      if (identical(bws$regtype, "lp")) {
        npValidateGlpGradientOrder(regtype = bws$regtype,
                                   gradient.order = gradient.order,
                                   ncon = bws$ncon)
      } else if (bws$ncon > 0L) {
        rep.int(1L, bws$ncon)
      } else {
        integer(0)
      }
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
          where = "npreg",
          action = "compute",
          degree.engine = reg.spec$degree.engine,
          gradient.order = glp.gradient.order,
          available = glp.gradient.available,
          con.names = names(txdat)[bws$icon]
        )
      }
      glp.gradient.partial <- !lp.degree0.lc.gradient &&
        any(!glp.gradient.available)
      if (glp.gradient.partial && any(!glp.gradient.available) &&
          isTRUE(warn.glp.gradient)) {
        npWarnGlpGradientPartialAvailability(
          where = "npreg",
          degree.engine = reg.spec$degree.engine,
          gradient.order = glp.gradient.order,
          available = glp.gradient.available,
          con.names = names(txdat)[bws$icon]
        )
      }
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
        where = "npreg"
      )
    }

    reg.c <- npRegtypeToC(regtype = if (lp.degree0.lc.gradient) "lc" else reg.spec$regtype.engine,
                          degree = if (lp.degree0.lc.gradient) rep.int(0L, bws$ncon) else reg.spec$degree.engine,
                          ncon = bws$ncon,
                          context = "npreg")
    degree.c <- if (bws$ncon > 0) {
      as.integer(if (is.null(reg.c$degree)) rep.int(0L, bws$ncon) else reg.c$degree)
    } else {
      integer(1)
    }

    if ((any(bws$icon) &&
         !all(vapply(txdat[, bws$icon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
        (any(bws$iord) &&
         !all(vapply(txdat[, bws$iord, drop = FALSE], inherits, logical(1), "ordered"))) ||
        (any(bws$iuno) &&
         !all(vapply(txdat[, bws$iuno, drop = FALSE], inherits, logical(1), "factor"))))
      stop("supplied bandwidths do not match 'txdat' in type")

    if (dim(txdat)[1] != length(tydat))
      stop("number of explanatory data 'txdat' and dependent data 'tydat' do not match")

    ## catch and destroy NA's
    keep.rows <- rep_len(TRUE, nrow(txdat))
    train.rows.omit <- attr(na.omit(data.frame(txdat,tydat)), "na.action")
    if (length(train.rows.omit) > 0L)
      keep.rows[as.integer(train.rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Training data has no rows without NAs")

    txdat <- .np_data_rows(txdat, keep.rows)
    tydat <- .np_data_rows(tydat, keep.rows, frame = FALSE)
    if (no.ex && !no.ey)
      eydat <- .np_data_rows(eydat, keep.rows, frame = FALSE)
    resid.response <- tydat

    ## no.ex = missing(exdat)
    ## no.ey = missing(eydat)

    eval.rows.omit <- integer(0)
    if (!no.ex){
      keep.eval <- rep_len(TRUE, nrow(exdat))
      eval.df <- data.frame(exdat)
      if (!no.ey)
        eval.df <- data.frame(eval.df, eydat)
      eval.rows.omit <- attr(na.omit(eval.df), "na.action")
      if (length(eval.rows.omit) > 0L)
        keep.eval[as.integer(eval.rows.omit)] <- FALSE

      if (!any(keep.eval))
        stop("Evaluation data has no rows without NAs")

      exdat <- .np_data_rows(exdat, keep.eval)
      if (!no.ey)
        eydat <- .np_data_rows(eydat, keep.eval, frame = FALSE)
    }

    if (identical(bws$regtype, "lp") &&
        isTRUE(bws$bernstein.basis) &&
        !no.ex &&
        any(bws$icon)) {
      out.of.support <- character(0)
      for (ii in which(bws$icon)) {
        tr <- range(as.numeric(txdat[[ii]]))
        ex <- as.numeric(exdat[[ii]])
        if (any(ex < tr[1] | ex > tr[2], na.rm = TRUE))
          out.of.support <- c(out.of.support, colnames(txdat)[ii])
      }
      if (length(out.of.support)) {
        .np_warning(
          "bernstein.basis=TRUE: evaluation continuous predictor(s) outside training support (",
          paste(unique(out.of.support), collapse = ", "),
          "); proceeding, but interpret extrapolated results with care",
          call. = FALSE
        )
      }
    }

    resid <- NULL
    compute.resid.from.fit <- isTRUE(residuals) && no.ex && !is.factor(resid.response)

    if (residuals && !compute.resid.from.fit){
      if (isTRUE(glp.gradient.partial)) {
        mean.args <- list(
          bws = bws,
          txdat = txdat,
          y = tydat,
          output = "apply",
          s = integer(bws$ncon)
        )
        resid <- tydat - as.vector(do.call(.npreghat_complete, mean.args))
      } else {
        resid <- tydat - npreg(txdat = txdat, tydat = tydat, bws = bws,
                               se = FALSE)$mean
      }
    }


    tnrow = dim(txdat)[1]
    enrow = (if (no.ex) tnrow else dim(exdat)[1])
    ncol = dim(txdat)[2]

    inference.response <- if (!is.null(inference.bws))
      .np_hat_response(tydat, bws[["ydati", exact = TRUE]]) else NULL

    ## convert tydat, eydat to numeric, from a factor with levels from the y-data
    ## used during bandwidth selection.
    
    if (is.factor(tydat)){
      tydat <- .np_regression_response_levels(data.frame(tydat), bws$ydati)[,1]
      tydat <- (bws$ydati$all.dlev[[1]])[as.integer(tydat)]
    }
    else
      tydat <- as.double(tydat)


    if (no.ey)
      eydat <- double()
    else {
      if (is.factor(eydat)){
        eydat <- .np_regression_response_levels(data.frame(eydat), bws$ydati, allowNewCells = TRUE)
        eydat <- toMatrix(eydat)[,1]
      }
      else
        eydat <- as.double(eydat)
    }

    mean.override <- !isTRUE(gradients) &&
      identical(bws$regtype, "lc") &&
      identical(bws$type, "adaptive_nn")
    grad.override <- isTRUE(gradients) &&
      identical(bws$regtype, "lc") &&
      identical(bws$type, "adaptive_nn") &&
      !beta.kernel &&
      (bws$ncon > 0L)
    txdat.frame <- txdat
    exdat.frame <- if (no.ex) NULL else exdat
    do.compiled.gradients <- isTRUE(gradients)

    ## re-assign levels in training and evaluation data to ensure correct
    ## conversion to numeric type.
    
    txdat <- adjustLevels(txdat, bws$xdati)
      
    if (!no.ex)
      exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)

    if (!no.ex)
      npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")

    ## grab the evaluation data before it is converted to numeric
    if(no.ex)
      teval <- txdat
    else
      teval <- exdat

    ## put the unordered, ordered, and continuous data in their own objects
    ## data that is not a factor is continuous.
    
    profile.frame <- txdat
    txdat = toMatrix(txdat)

    tuno = txdat[, bws$iuno, drop = FALSE]
    tcon = txdat[, bws$icon, drop = FALSE]
    tord = txdat[, bws$iord, drop = FALSE]

    npCheckRegressionDesignCondition(reg.code = reg.c$code,
                                     xcon = tcon,
                                     basis = reg.spec$basis.engine,
                                     degree = reg.spec$degree.engine,
                                     bernstein.basis = reg.spec$bernstein.basis.engine,
                                     where = "npreg")

    if (!no.ex){
      exdat = toMatrix(exdat)

      euno = exdat[, bws$iuno, drop = FALSE]
      econ = exdat[, bws$icon, drop = FALSE]
      eord = exdat[, bws$iord, drop = FALSE]

    } else {
      euno = data.frame()
      eord = data.frame()
      econ = data.frame()
    }

    # Fit the bandwidth retained by the constructor. Native scale-factor
    # reconstruction uses a legacy scale rule and can fit a different model.
    physical.bw <- .np_physical_bandwidth(bws)
    myopti = list(
      num_obs_train = tnrow,
      num_obs_eval = enrow,
      num_uno = bws$nuno, num_ord = bws$nord,
      num_con = bws$ncon,
      int_LARGE_SF = SF_ARB,
      BANDWIDTH_reg_extern = switch(bws$type,
        fixed = BW_FIXED,
        generalized_nn = BW_GEN_NN,
        adaptive_nn = BW_ADAP_NN),
      int_MINIMIZE_IO=if (isTRUE(getOption("np.messages"))) IO_MIN_FALSE else IO_MIN_TRUE, 
      kerneval = switch(bws$ckertype,
        gaussian = CKER_GAUSS + bws$ckerorder/2 - 1,
        epanechnikov = CKER_EPAN + bws$ckerorder/2 - 1,
        uniform = CKER_UNI,
        beta = CKER_COORDINATE
),
      ukerneval = switch(bws$ukertype,
        aitchisonaitken = UKER_AIT,
        liracine = UKER_LR),
      okerneval = switch(bws$okertype,
        wangvanryzin = OKER_WANG,
        liracine = OKER_LR,
        "racineliyan" = OKER_RLY),
      ey_is_ty = no.ey,
      do_grad = do.compiled.gradients,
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
      })
    myopti <- c(myopti, npContinuousKernelDescriptorOptions(bws))

    cker.bounds.c <- npKernelBoundsMarshal(bws$ckerlb[bws$icon], bws$ckerub[bws$icon])
    
   asDouble <- function(data){
	   if (is.null(data)){
	 	   result <- as.double(0.0)
	   }
	   else {
		   result <- as.double(data)
	   }
	   return(result)
   }


    glp.gradient.order.c <- if (bws$ncon > 0L) {
      as.integer(if (is.null(glp.gradient.order)) rep.int(1L, bws$ncon) else glp.gradient.order)
    } else {
      integer(1)
    }

    native.output.request <- c(output.request,
      as.integer(!no.ex && !isTRUE(dots[[".np.require.complete", exact = TRUE]]) &&
        reg.spec$regtype.engine %in% c("ll", "lp")))
    capture.inference <- isTRUE(dots[[".np.fit.inference", exact = TRUE]])
    if (capture.inference)
      native.output.request <- .np_regression_inference_request(
        native.output.request, bws, reg.spec, degree.c, se, no.ex)

    groups <- if (!no.ex && enrow > 1L && !capture.inference)
      .np_regression_global_groups(bws, tcon, econ, physical.bw)
    candidate <- NULL
    # Keep every training identity in the residual preparation. The second
    # pass for a fixed Gaussian fit depends on the evaluation site, so
    # share its output, including SEs, and expand before scoring the fit.
    profile.enabled <- .np_profile_enabled()
    fixed.gaussian <- profile.enabled && se &&
      reg.spec$regtype.engine %in% c("lc", "ll", "lp") &&
      identical(bws[["type"]], "fixed") &&
      identical(bws[["ckertype"]], "gaussian") &&
      identical(as.integer(bws[["ckerorder"]]), 2L) &&
      identical(bws[["ckerbound"]], "none")
    train.query <- profile.enabled && no.ex && no.ey && isTRUE(.np.context$public) &&
      identical(bws[["type"]], "fixed") && enrow >= 32L &&
      isTRUE(myopti$int_do_tree == DO_TREE_NO) &&
      (!se || fixed.gaussian)
    if (profile.enabled && (!no.ex || train.query) && no.ey &&
        (bws[["ncon"]] == ncol || npStrictLogicalOption("np.categorical.compress", TRUE)) &&
        !capture.inference && .np_profile_query_type(bws[["type", exact = TRUE]], no.ex) && !beta.kernel &&
        bws[["ncon"]] > 0L && enrow > 1L &&
        !isTRUE(attr(groups, "split", exact=TRUE)) &&
        as.double(enrow)*ncol <= 1048576) {
      part <- .np_exact_profiles(teval, enrow %/% 2L)
      if (is.list(part)) {
        candidate <- part
        if (train.query) {
          euno <- tuno
          eord <- tord
          econ <- tcon
          myopti$no.ex <- FALSE
        }
        euno <- euno[part$first,,drop=FALSE]
        eord <- eord[part$first,,drop=FALSE]
      }
    }
    training <- NULL
    # Keep individual donors in HC0. Pass the exact training partition,
    # never the external query partition, to the native preparation.
    if (fixed.gaussian && no.ey && isTRUE(.np.context$public) &&
        bws[["ncon"]] > 0L && tnrow >= 32L &&
        (bws[["ncon"]] == ncol || npStrictLogicalOption("np.categorical.compress", TRUE)) &&
        isTRUE(myopti$int_do_tree == DO_TREE_NO) &&
        !capture.inference && !isTRUE(attr(groups, "split", exact = TRUE)) &&
        as.double(tnrow)*ncol <= 1048576) {
      training <- if (no.ex) candidate else .np_exact_profiles(profile.frame, tnrow %/% 2L)
      if (is.list(training) && !is.null(training))
        attr(native.output.request, ".np.training.profile") <- training$id
    }
    fit.rows <- function(econ, eydat, myopti, enrow) {
      .Call("C_np_regression",
            asDouble(tuno), asDouble(tord), asDouble(tcon), asDouble(tydat),
            asDouble(euno), asDouble(eord), asDouble(econ), asDouble(eydat),
            asDouble(c(physical.bw[bws$icon], physical.bw[bws$iuno], physical.bw[bws$iord])),
            asDouble(bws$xmcv), asDouble(attr(bws$xmcv, "pad.num")),
            asDouble(bws$nconfac), asDouble(bws$ncatfac), asDouble(bws$sdev),
            as.integer(myopti),
            as.integer(degree.c),
            as.integer(glp.gradient.order.c),
            as.integer(isTRUE(reg.spec$bernstein.basis.engine)),
            as.integer(npLpBasisCode(reg.spec$basis.engine)),
            as.integer(enrow),
            as.integer(ncol),
            native.output.request,
            as.double(cker.bounds.c$lb),
            as.double(cker.bounds.c$ub),
            PACKAGE = "npRmpi")
    }

    local.regression.context <- .npRmpi_rank_local_regression_context(comm = 1L)

    call_regression <- function()
      if (is.null(candidate)) {
        .np_regression_fit_groups(groups, fit.rows, econ, eydat, myopti, enrow)
      } else {
        myopti$num_obs_eval <- candidate$G
        result <- fit.rows(econ[candidate$first,,drop=FALSE], eydat, myopti, candidate$G)
        result <- .np_expand_profile_result(result, candidate, ncol)
        if (train.query)
          result$xtra <- .Call("C_np_regression_batch_statistics", as.double(tydat),
                               result$mean, PACKAGE = "npRmpi")
        result
      }

    use.local.regression <- (
      identical(bws$type, "generalized_nn") &&
      identical(reg.spec$regtype.engine, "lp") &&
      identical(reg.spec$basis.engine, "glp") &&
      !isTRUE(reg.spec$bernstein.basis.engine) &&
      (bws$ncon > 0L) &&
      all(reg.spec$degree.engine == 1L) &&
      !isTRUE(gradients) &&
      !isTRUE(residuals) &&
      no.ey &&
      isTRUE(local.regression.context)
    ) || (
      identical(reg.spec$regtype.engine, "lp") &&
      identical(reg.spec$basis.engine, "glp") &&
      !isTRUE(reg.spec$bernstein.basis.engine) &&
      (bws$ncon > 0L) &&
      (isTRUE(glp.gradient.partial) || isTRUE(lp.degree0.lc.gradient)) &&
      isTRUE(local.regression.context)
    )

    myout <- .np_with_nn_radius_context(.np_with_compiled_fit_progress(
      label = if (is.list(training) && !is.null(training))
        sprintf("Fitting regression (%d training profiles)", training$G)
      else "Fitting regression",
      total = .np_reg_fit_total(
        bws = bws,
        # Scalar HC0 visits one kernel row per site. Polynomial packets
        # retain the original row traversal even for linked followers.
        tnrow = if (!is.null(training) && is.list(training) &&
                    reg.c$code == REGTYPE_LP0) training$G else tnrow,
        enrow = if (is.null(candidate)) enrow else candidate$G,
        se = se,
        reg.code = reg.c$code
      ),
      handoff = fit.progress.handoff,
      handoff.detail = if (fit.progress.handoff) "starting" else NULL,
      if (use.local.regression) {
        .npRmpi_with_local_regression(call_regression())
      } else {
        call_regression()
      }
    ), continuous.names = bws[["xnames", exact = TRUE]][bws[["icon", exact = TRUE]]],
       bws = bws, ntrain = tnrow)

    invalid.rows <- integer()
    if (mean.override) {
      override <- .np_regression_lc_mean_from_kernel_weights(
        bws = bws,
        txdat = txdat.frame,
        tydat = tydat,
        exdat = exdat.frame,
        return.status = TRUE
      )
      myout$mean <- override$value
      invalid.rows <- override$invalid
    }

    empty.eval.rows <- attr(myout, ".np.empty.rows", exact = TRUE)
    .npreg_report_variance_unavailable(myout)

    if (gradients){
      myout$g = matrix(data=myout$g, nrow = enrow, ncol = ncol, byrow = FALSE) 
      rorder = numeric(ncol)
      ord_idx <- seq_len(ncol)
      rorder[c(ord_idx[bws$icon], ord_idx[bws$iuno], ord_idx[bws$iord])] <- ord_idx
      myout$g = as.matrix(myout$g[,rorder, drop = FALSE])

      if (gradient.errors) {
        myout$gerr = matrix(data=myout$gerr, nrow = enrow, ncol = ncol, byrow = FALSE)
        myout$gerr = as.matrix(myout$gerr[,rorder, drop = FALSE])
      }

      if (grad.override) {
        override <- .np_regression_lc_gradient_from_kernel_weights(
          bws = bws,
          txdat = txdat.frame,
          tydat = tydat,
          exdat = exdat.frame,
          return.status = TRUE
        )
        myout$g[, bws$icon] <- override$value
        invalid.rows <- override$invalid
      }

      if (glp.gradient.partial) {
        unavailable <- which(bws$icon)[!glp.gradient.available]
        myout$g[, unavailable] <- NA_real_
        if (gradient.errors)
          myout$gerr[, unavailable] <- NA_real_
      }
    }

    if (length(invalid.rows)) {
      myout$mean[invalid.rows] <- NA_real_
      if (se)
        myout$merr[invalid.rows] <- NA_real_
      if (gradients) {
        myout$g[invalid.rows, ] <- NA_real_
        if (gradient.errors)
          myout$gerr[invalid.rows, ] <- NA_real_
      }
    }

    if (compute.resid.from.fit)
      resid <- as.double(resid.response) - myout$mean

    fit.elapsed <- proc.time()[3] - fit.start
    optim.time <- if (!is.null(bws$total.time) && is.finite(bws$total.time)) as.double(bws$total.time) else NA_real_
    total.time <- fit.elapsed + (if (is.na(optim.time)) 0.0 else optim.time)

    ev.args <- list(
      bws = bws,
      eval = teval,
      mean = myout$mean,
      merr = myout$merr,
      ntrain = tnrow,
      trainiseval = no.ex,
      se = se,
      gradients = gradients,
      residuals = residuals,
      # Native output has zero-filled scores when evaluation outcomes are absent.
      xtra = if (!no.ex && no.ey) rep(NA_real_, 6L) else myout$xtra,
      rows.omit = if (no.ex) train.rows.omit else eval.rows.omit,
      train.rows.omit = train.rows.omit,
      eval.rows.omit = if (no.ex) integer(0) else eval.rows.omit,
      timing = bws$timing,
      total.time = total.time,
      optim.time = optim.time,
      fit.time = fit.elapsed
    )
    if (gradients) {
      ev.args$grad <- myout$g
      if (gradient.errors)
        ev.args$gerr <- myout$gerr
    }
    if (residuals)
      ev.args$resid <- resid
    if (identical(bws$regtype, "lp"))
      ev.args$gradient.order <- glp.gradient.order
    ev <- do.call(npregression, ev.args)
    if (!is.null(candidate))
      ev <- .np_profile_store(ev, .np_profile_stat(if (train.query) "Training" else "Evaluation",
                                                 enrow, candidate$G, TRUE))
    else if (no.ex && isTRUE(.np.context$public) && .np_profile_enabled())
      ev <- .np_profile_store(ev, .np_profile_design("Training", teval, n = tnrow))
    if (capture.inference) {
      ev$fit.projection <- attr(myout, ".np.fit.projection", exact = TRUE)
      ev$fit.inference <- attr(myout, ".np.fit.inference", exact = TRUE)
      ev$fit.request <- list(bws = inference.bws, xdat = txdat.frame, ydat = inference.response,
        exdat = exdat.frame, gradients = gradients, gradient.order = gradient.order)
    }
    certificate <- attr(myout, ".np.gradient.structural.zero", exact = TRUE)
    if (gradient.errors && !is.null(certificate))
      attr(ev, ".np.gradient.structural.zero") <-
        matrix(certificate, enrow, ncol)[, rorder, drop = FALSE]
    ev$nomad.time <- if (!is.null(bws$nomad.time) && is.finite(bws$nomad.time)) as.double(bws$nomad.time) else NA_real_
    ev$powell.time <- if (!is.null(bws$powell.time) && is.finite(bws$powell.time)) as.double(bws$powell.time) else NA_real_


    ev$call <- if (isTRUE(.np.context$public))
      .np_public_replay_call(.np.context$call, "npreg") else .np.context$call
    environment(ev$call) <- .np.context$caller
    if (length(invalid.rows))
      .np_undefined_fit_rows(invalid.rows, "npreg()", external = !no.ex,
                             reason = "kernel weight sum is zero")
    return(.npreg_finish_empty_rows(ev, empty.eval.rows,
      omitted = if(no.ex) integer(0) else eval.rows.omit,
      defer = isTRUE(dots[[".np.defer.empty.rows", exact = TRUE]]),
      row.labels = row.names(teval)))
  }

.npreg_auxiliary <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat = stop("training data 'tydat' missing"),
           exdat, eydat, gradient.order = 1L, gradients = FALSE,
           residuals = FALSE, se = FALSE,
           ...){
  call <- match.call(expand.dots = FALSE)
  expanded <- match.call()
  call[[1L]] <- expanded[[1L]] <- quote(npreg.rbandwidth)
  .np_regression_forward(.npreg_fit_impl, environment(), call, expanded,
    parent.frame(), substitute(tydat), substitute(list(...))[-1L], FALSE)
}

npreg.default <- function(bws, txdat, tydat, nomad = FALSE,
                          se = FALSE, ...){

  .npRmpi_require_active_slave_pool(where = "npreg()")
  if (.npRmpi_master_local_entry_needed()) {
    .np.local.entry <- new.env(parent=emptyenv())
    on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
    .npRmpi_local_entry_begin(.np.local.entry)
  }
  .npRmpi_guard_no_auto_object_in_manual_bcast(bws, where = "npreg()")
  sc <- .np_formula_default_call(sys.call(), sys.function(), parent.frame())
  sc.names <- names(sc)
  dots <- .np_formula_dispatch_args(
    NULL, substitute(list(...))[-1L], environment())
  npRejectLegacyBooleanErrors(dots, "npreg")
  se <- npValidateScalarLogical(se, "se")
  nomad <- npValidateNomadControl(nomad, "nomad")

  named.formula <- missing(bws) && missing(txdat) && missing(tydat) &&
    inherits(dots[["formula", exact = TRUE]], "formula")
  if (named.formula || (!missing(bws) &&
      !isa(bws, "rbandwidth") &&
      (inherits(bws, "formula") || is.call(bws)))) {
    dots$nomad <- nomad
    bw.args <- if (missing(txdat) && missing(tydat)) {
      list(formula = if (named.formula) dots[["formula", exact = TRUE]] else bws)
    } else {
      list(xdat = txdat, ydat = tydat)
    }
    if (named.formula) dots$formula <- NULL
    frame.state <- if ("formula" %in% names(bw.args)) new.env(parent = emptyenv()) else NULL
    if (!is.null(frame.state)) {
      dots$.np.formula.state <- frame.state
      on.exit(rm(list = ls(frame.state, all.names = TRUE), envir = frame.state), add = TRUE)
    }
    tbw <- .np_formula_dispatch_call(
      npregbw,
      .np_public_dots_filter_args(c(bw.args, dots), "npregbw"),
      substitute(list(...))[-1L], environment()
    )
    reg.args <- list(bws = tbw)
    if (!missing(txdat))
      reg.args$txdat <- txdat
    if (!missing(tydat))
      reg.args$tydat <- tydat
    fit.dots <- dots
    fit.dots$remin <- NULL
    fit.dots$.np_fit_progress_handoff <- TRUE
    if (!is.null(frame.state))
      fit.dots <- .np_formula_options(fit.dots, "npreg.default")
    ev <- do.call(npreg, c(reg.args, list(se = se), fit.dots))
    ev <- .np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame(), keep.literal.training = TRUE)
    ev$call <- .np_public_replay_call(match.call(definition = function(...) NULL,
    call = sys.call(), expand.dots = FALSE, envir = parent.frame()), "npreg")
    environment(ev$call) <- parent.frame()
    return(ev)
  }

  has.fixed.bws.value <- !missing(bws) && !isa(bws, "rbandwidth")
  if (.npRmpi_autodispatch_active() && !npNomadControlRequested(nomad) && !isTRUE(has.fixed.bws.value)) {
    ev <- .npRmpi_autodispatch_call(.np_omit_missing_na_call(match.call(), environment()), parent.frame(), owner.name = "npreg.default")
    ev <- .np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame(), keep.literal.training = TRUE)
    return(ev)
  }

  sc <- .np_formula_default_call(sys.call(), sys.function(), parent.frame())
  sc.names <- names(sc)

  ## here we check to see if the function was called with tdat =
  ## if it was, we need to catch that and map it to dat =
  ## otherwise the call is passed unadulterated to npudensbw

  bws.named <- any(sc.names == "bws")
  txdat.named <- any(sc.names == "txdat")
  tydat.named <- any(sc.names == "tydat")

  no.bws <- missing(bws)
  no.txdat <- missing(txdat)
  no.tydat <- missing(tydat)
  has.explicit.bws <- (!no.bws) && isa(bws, "rbandwidth")

  ## autodispatch normalizes calls via match.call(), which can turn an
  ## originally unnamed formula first argument into named bws=... .
  ## Preserve legacy formula behavior by rewriting npregbw() call shape.
  if (bws.named && no.txdat && no.tydat && inherits(bws, "formula")) {
    sc$`bws` <- NULL
    sc$formula <- bws
    sc.bw <- sc
    sc.bw[[1]] <- quote(npregbw)
    bws.named <- FALSE
  } else {
    sc.bw <- sc
    sc.bw[[1]] <- quote(npregbw)
  }
  sc.bw$se <- NULL

  ## if bws was passed in explicitly, do not compute bandwidths
    
  if(txdat.named) {
    if ("data" %in% sc.names)
      .np_data_argument_preflight(substitute(txdat), "txdat", sys.call(), parent.frame(), value = txdat)
    # Preserve vector syntax before coercion gives it the formal's name.
    original.name <- if (is.null(dim(txdat)))
      paste(deparse(.np_formula_dot_expression(substitute(txdat), parent.frame())), collapse = "") else NULL
    txdat <- toFrame(txdat)
    if (!is.null(original.name)) names(txdat) <- original.name
  }

  if(bws.named){
    sc.bw$bandwidth.compute <- FALSE
  }

  ostxy <- c('txdat','tydat')
  nstxy <- c('xdat','ydat')
  
  m.txy <- match(ostxy, names(sc.bw), nomatch = 0)

  if(any(m.txy > 0)) {
    names(sc.bw)[m.txy] <- nstxy[m.txy > 0]
  }
  sc.bw <- .np_public_dots_filter_call(sc.bw, "npregbw")
  formula.input <- .np_formula_dispatch_args(
    NULL, substitute(list(...))[-1L], environment())[["formula", exact = TRUE]]
  frame.state <- if (!has.explicit.bws &&
      (inherits(formula.input, "formula") ||
       (!no.txdat && inherits(txdat, "formula"))))
    new.env(parent = emptyenv()) else NULL
  if (!is.null(frame.state)) {
    sc.bw$.np.formula.state <- frame.state
    on.exit(rm(list = ls(frame.state, all.names = TRUE), envir = frame.state), add = TRUE)
  }
    
  use.outer.bandwidth.progress <- !.np_bw_call_uses_nomad_degree_search(
    sc.bw,
    caller_env = parent.frame()
  )

  tbw <- if (!has.explicit.bws) {
    if (use.outer.bandwidth.progress) {
      .np_progress_select_bandwidth_enhanced(
        "Selecting regression bandwidth",
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
      )
    } else {
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
    }
  } else {
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
  }
  
  call.args <- list(bws = tbw)
  if (!is.null(frame.state))
    call.args$.np.formula.state <- frame.state
  if (no.bws) {
    call.args$txdat <- txdat
    call.args$tydat <- tydat
  } else {
    if (txdat.named) call.args$txdat <- txdat
    if (tydat.named) call.args$tydat <- tydat
    if ((!bws.named) && (!txdat.named) && (!no.tydat) && (!tydat.named)) {
      call.args <- c(call.args, list(tydat))
    }
  }
  if (!has.explicit.bws)
    call.args$.np_fit_progress_handoff <- TRUE
  fit.dots <- if (!is.null(tbw[["formula", exact = TRUE]]))
    .np_formula_options(.np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment()), "npreg.default")
  else .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
  ev <- do.call(npreg, c(call.args, list(se = se), fit.dots))

  ev <- .np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame(), keep.literal.training = TRUE)
  ev$call <- .np_public_replay_call(match.call(definition = function(...) NULL,
    call = sys.call(), expand.dots = FALSE, envir = parent.frame()), "npreg")
  environment(ev$call) <- parent.frame()
  return(ev)
}
