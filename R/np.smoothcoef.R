npscoef <-
  function(bws, ...){
  if (!missing(bws)) .np_shape_guard(bws)
    mc <- match.call(expand.dots = FALSE)
    .np_validate_public_dots(mc[["..."]], "npscoef")
    if (!missing(bws) && "na.action" %in% names(mc[["..."]]))
      .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npscoef")
    args <- .np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment(),
      data.roles = c("txdat", "tydat", "tzdat"),
      call = sys.call(), caller = parent.frame())
    npRejectLegacyBooleanErrors(args, "npscoef")

    if (!missing(bws)){
      if (is.recursive(bws)){
        if (length(args) && inherits(bws, "scbandwidth"))
          .np_check_saved_bandwidth_formula(bws, args, "npscoef")
        if (!is.null(bws$formula) && is.null(args$txdat))
          UseMethod("npscoef",bws$formula)
        else if (!is.null(bws$call) && is.null(args$txdat))
          UseMethod("npscoef",bws$call)
        else if (!is.call(bws))
          UseMethod("npscoef",bws)
        else
          UseMethod("npscoef",NULL)
      } else {
        UseMethod("npscoef", NULL)
      }
    } else {
      UseMethod("npscoef", NULL)
    }
  }

npscoef.formula <-
  function(bws, data = NULL, newdata = NULL, y.eval = FALSE,
           se = FALSE, ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npscoef", data = data, newdata = newdata)


    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    npRejectLegacyBooleanErrors(dots, "npscoef")
    se <- npValidateScalarLogical(se, "se")

    tt <- terms(bws)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(bws$call), nomatch = 0)
    tmf <- bws$call[c(1,m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    if (!is.null(data))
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
    txdat <- tmf[, .np_formula_term_names(bws$chromoly[[2]]), drop = FALSE]
    miss.z <- !(length(bws$chromoly) == 3)
    if (!miss.z)
      tzdat <- tmf[, .np_formula_term_names(bws$chromoly[[3]]), drop = FALSE]

    has.eval <- !is.null(newdata) && !any(c("exdat", "ezdat") %in% names(dots))
    if (has.eval) {
      if (!y.eval){
        npValidateNewdataFormula(newdata, tt, include.response = FALSE)
        tt <- delete.response(tt)

      }
      
      if (y.eval)
        npValidateNewdataFormula(newdata, tt, include.response = TRUE)
      umf.args <- list(formula = tt, data = newdata)
      umf <- do.call(.np_formula_model_frame, umf.args, envir = parent.frame())
      emf <- umf

      if (y.eval)
        eydat <- model.response(emf)
      
      exdat <- emf[, .np_formula_term_names(bws$chromoly[[2]]), drop = FALSE]
      if (!miss.z)
        ezdat <- emf[, .np_formula_term_names(bws$chromoly[[3]]), drop = FALSE]
    }


    sc.args <- list(txdat = txdat, tydat = tydat)
    if (!miss.z)
      sc.args$tzdat <- tzdat
    if (has.eval) {
      sc.args$exdat <- exdat
      if (y.eval)
        sc.args$eydat <- eydat
      if (!miss.z)
        sc.args$ezdat <- ezdat
    }
    sc.args$bws <- bws
    dots$na.action <- NULL
    ev <- do.call(npscoef, c(sc.args, list(se = se), .np_formula_options(dots, "npscoef.formula")))

    if (length(response.name) == 1L && !is.na(response.name) && nzchar(response.name)) {
      if (!is.null(ev$bws))
        ev$bws$ynames <- response.name
    }

    ev$omit <- .np_formula_output_action(ev, umf, has.eval)
    ev$rows.omit <- as.vector(ev$omit)
    ev$nobs.omit <- length(ev$rows.omit)

    ev$mean <- napredict(ev$omit, ev$mean)
    ev$merr <- napredict(ev$omit, ev$merr)

    # Coefficients and their effects share the fitted/evaluation row owner.
    # Unrequested outputs retain their NULL/scalar sentinel representation.
    if (isTRUE(ev$betas))
      ev$beta <- napredict(ev$omit, ev$beta)
    if (is.matrix(ev$grad))
      ev$grad <- napredict(ev$omit, ev$grad)
    if (is.matrix(ev$gerr))
      ev$gerr <- napredict(ev$omit, ev$gerr)

    if(ev$residuals){
        ev$resid <- naresid(attr(tmf, "na.action"), ev$resid)
    }    
    return(.np_restore_grid_names(ev, match.call(expand.dots = FALSE), parent.frame()))
  }

npscoef.call <-
  function(bws, ...) {
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npscoef", native = TRUE)

  .np_reject_native_data(substitute(list(...))[-1L])

    roles <- c(txdat = "xdat", tydat = "ydat")
    if (!is.null(bws$zdati))
      roles <- c(roles, tzdat = "zdat")
    result <- do.call(npscoef, .np_retained_training_args(bws, roles, .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE), npscoef.scbandwidth))
    .np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame())
  }

.np_scoef_fit_progress_begin <- function(handoff = FALSE, detail = NULL) {
  state <- .np_progress_begin(
    "Fitting smooth coefficient model",
    surface = "bandwidth"
  )

  if (isTRUE(handoff)) {
    state <- .np_progress_show_now(
      state = state,
      detail = detail
    )
  }

  state
}

.npRmpi_npscoef_should_localize <- function(bws) {
  isa(bws, "scbandwidth") && identical(bws$type, "adaptive_nn")
}

npscoef.default <- function(bws, txdat, tydat, tzdat, nomad = FALSE,
                            se = FALSE, ...) {
  grid.vectors <- list()
  .npRmpi_require_active_slave_pool(where = "npscoef()")
  if (.npRmpi_master_local_entry_needed()) {
    .np.local.entry <- new.env(parent=emptyenv())
    on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
    .npRmpi_local_entry_begin(.np.local.entry)
  }
  explicit.scbandwidth <- (!missing(bws)) && inherits(bws, "scbandwidth")
  if (!missing(txdat) && "data" %in% names(substitute(list(...))))
    .np_data_argument_preflight(substitute(txdat), "txdat", sys.call(), parent.frame(), value = txdat)
  formula.forwarded <- (!missing(txdat)) && inherits(txdat, "formula")
  early.dots <- .np_formula_dispatch_args(
    NULL, substitute(list(...))[-1L], environment())
  formula.input <- early.dots[["formula", exact = TRUE]]
  formula.only <- missing(tydat) && missing(tzdat) &&
    (missing(txdat) || formula.forwarded) &&
    (formula.forwarded || inherits(formula.input, "formula") ||
     (!missing(bws) && inherits(bws, "formula")))
  nomad <- npValidateNomadControl(nomad, "nomad")
  npRejectLegacyBooleanErrors(early.dots, "npscoef")
  se <- npValidateScalarLogical(se, "se")
  degree.select.value <- if (npNomadControlRequested(nomad)) {
    "coordinate"
  } else if ("degree.select" %in% names(early.dots)) {
    match.arg(early.dots$degree.select, c("manual", "coordinate", "exhaustive"))
  } else {
    "manual"
  }
  if (!missing(bws) &&
      .npRmpi_npscoef_should_localize(bws) &&
      !isTRUE(getOption("npRmpi.local.regression.mode", FALSE))) {
    result <- .npRmpi_with_local_regression(.npRmpi_eval_without_dispatch(match.call(), parent.frame()))
    return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors, keep.literal.training = TRUE))
  }
  sc <- .np_formula_default_call(sys.call(), sys.function(), parent.frame(),
                               required.training = c("txdat", "tydat"))
  if (.npRmpi_autodispatch_active() &&
      (missing(bws) || "bws" %in% names(sc)) &&
      !formula.forwarded && !formula.only &&
      (explicit.scbandwidth || identical(degree.select.value, "manual"))) {
    result <- .npRmpi_autodispatch_call(.np_omit_missing_na_call(match.call(), environment()), parent.frame(), owner.name = "npscoef.default")
    return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors, keep.literal.training = TRUE))
  }

  sc.names <- names(sc)

  ## here we check to see if the function was called with tdat =
  ## if it was, we need to catch that and map it to dat =
  ## otherwise the call is passed unadulterated to npudensbw

  bws.named <- any(sc.names == "bws")
  txdat.named <- any(sc.names == "txdat")
  tydat.named <- any(sc.names == "tydat")
  tzdat.named <- any(sc.names == "tzdat")

  no.bws <- missing(bws)
  no.txdat <- missing(txdat)
  no.tydat <- missing(tydat)
  no.tzdat <- missing(tzdat)
  has.explicit.bws <- (!no.bws) && isa(bws, "scbandwidth")

  ## if bws was passed in explicitly, do not compute bandwidths

  if(txdat.named) {
    if ("data" %in% sc.names)
      .np_data_argument_preflight(substitute(txdat), "txdat", sys.call(), parent.frame(), value = txdat)
    # Preserve vector syntax before coercion gives it the formal's name.
    original.name <- if (is.null(dim(txdat)))
      paste(deparse(.np_formula_dot_expression(substitute(txdat), parent.frame())), collapse = "") else NULL
    grid.vectors$txdat <- .np_grid_vector(txdat)
    txdat <- toFrame(txdat)
    if (!is.null(original.name)) names(txdat) <- original.name
  }

  ## if(tydat.named)
  ## tydat <- toFrame(tydat)

  if(tzdat.named) {
    if ("data" %in% sc.names)
      .np_data_argument_preflight(substitute(tzdat), "tzdat", sys.call(), parent.frame(), value = tzdat)
    # Preserve vector syntax before coercion gives it the formal's name.
    original.name <- if (is.null(dim(tzdat)))
      paste(deparse(.np_formula_dot_expression(substitute(tzdat), parent.frame())), collapse = "") else NULL
    grid.vectors$tzdat <- .np_grid_vector(tzdat)
    tzdat <- toFrame(tzdat)
    if (!is.null(original.name)) names(tzdat) <- original.name
  }

  sc.bw <- sc
  
  sc.bw[[1]] <- quote(npscoefbw)
  sc.bw$se <- NULL

  bws.formula <- (!no.bws) && inherits(bws, "formula")
  if (bws.formula) {
    ib <- match("bws", names(sc.bw), nomatch = 0L)
    if (ib > 0L) names(sc.bw)[ib] <- "formula"
  }

  if(bws.named && !bws.formula){
    sc.bw$bandwidth.compute <- FALSE
  }

  ostxy <- c('txdat','tydat','tzdat')
  nstxy <- c('xdat','ydat','zdat')
  
  m.txy <- match(ostxy, names(sc.bw), nomatch = 0)

  if(any(m.txy > 0)) {
    names(sc.bw)[m.txy] <- nstxy[m.txy > 0]
  }
  sc.bw <- .np_public_dots_filter_call(sc.bw, "npscoefbw")
  formula.input <- early.dots[["formula", exact = TRUE]]
  frame.state <- if (!has.explicit.bws &&
      (bws.formula || inherits(formula.input, "formula") ||
       (!no.txdat && inherits(txdat, "formula"))) &&
      no.tydat && no.tzdat &&
      (no.txdat || inherits(txdat, "formula")))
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
        "Selecting smooth coefficient bandwidth",
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat", zdat = "tzdat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
      )
    } else {
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat", zdat = "tzdat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
    }
  } else {
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat", zdat = "tzdat"), native.frame = environment(),
                         formula.value = .np_formula_value(formula.input, bws, txdat))
  }

  ## because of some ambiguities in how the function might be called
  ## we only drop up to two unnamed arguments, when sometimes dropping
  ## three would be appropriate.  also, for simplicity, we don't allow
  ## for inconsistent mixes of named/unnamed arguments so bws is named
  ## or unnamed, and t[xyz]dat collectively either named or unnamed

  call.args <- list(bws = tbw)
  if (!is.null(frame.state)) {
    call.args$.np.formula.state <- frame.state
  } else if (no.bws) {
    call.args$txdat <- txdat
    call.args$tydat <- tydat
    if (!no.tzdat) call.args$tzdat <- tzdat
  } else {
    if (txdat.named) call.args$txdat <- txdat
    if (tydat.named) call.args$tydat <- tydat
    if (tzdat.named) call.args$tzdat <- tzdat
    if ((!bws.named) && (!txdat.named) && (!no.tydat) && (!tydat.named)) {
      call.args <- c(call.args, list(tydat))
    }
    if ((!bws.named) && (!txdat.named) && (!no.tzdat) && (!tzdat.named)) {
      call.args <- c(call.args, list(tzdat))
    }
  }
  if (!has.explicit.bws)
    call.args$.np_fit_progress_handoff <- TRUE
  fit.dots <- if (!is.null(tbw[["formula", exact = TRUE]]))
    .np_formula_options(.np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment()), "npscoef.default")
  else .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
  result <- do.call(npscoef, c(call.args, list(se = se), fit.dots))
  .np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors, keep.literal.training = TRUE)

}

.npscoef_fast_moment_solve <- function(tww.slice, tyw.slice, ridge.add, ridge.val) {
  ncoef.local <- nrow(tww.slice)

  if (ncoef.local == 1L) {
    denom <- tww.slice[1L, 1L] + ridge.add
    if (!is.finite(denom) || abs(denom) <= .Machine$double.eps)
      return(NULL)
    return((tyw.slice[1L] + ridge.val) / denom)
  }

  if (ncoef.local == 2L) {
    a11 <- tww.slice[1L, 1L] + ridge.add
    a12 <- tww.slice[1L, 2L]
    a21 <- tww.slice[2L, 1L]
    a22 <- tww.slice[2L, 2L] + ridge.add
    b1 <- tyw.slice[1L] + ridge.val
    b2 <- tyw.slice[2L]
    detA <- a11 * a22 - a12 * a21
    scale <- max(abs(c(a11, a12, a21, a22, b1, b2)), 1.0)
    # For a 2 by 2 matrix, |det| / (||A||_1 ||adj(A)||_1) is
    # the reciprocal condition number. Near cancellation delegate to
    # the existing checked solve. Only that solve can trigger more ridge.
    norm.product <- max(abs(a11) + abs(a21), abs(a12) + abs(a22)) *
      max(abs(a22) + abs(a21), abs(a12) + abs(a11))
    if (!is.finite(detA) || !is.finite(norm.product) ||
        abs(detA) <= max(.Machine$double.eps * scale,
                         sqrt(.Machine$double.eps) * norm.product))
      return(NULL)
    return(c(
      (b1 * a22 - a12 * b2) / detA,
      (a11 * b2 - b1 * a21) / detA
    ))
  }

  NULL
}

.np_scoef_fit_internal <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat = stop("training data 'tydat' missing"),
           tzdat = NULL,
           exdat,
           eydat,
           ezdat,
           betas = FALSE,
           se = FALSE,
           iterate = TRUE,
           leave.one.out = FALSE,
           maxiter = 100,
           residuals = FALSE,
           tol = .Machine$double.eps,
           .np_allow_undefined = FALSE,
           .np_coefficient_projection = NULL,
           ...){

    fit.start <- proc.time()[3]
    residuals <- npValidateScalarLogical(residuals, "residuals")
    se <- npValidateScalarLogical(se, "se")
    iterate <- npValidateScalarLogical(iterate, "iterate")
    leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")
    betas <- npValidateScalarLogical(betas, "betas")
    if (!is.numeric(maxiter) || length(maxiter) != 1L || is.na(maxiter) ||
        !is.finite(maxiter) || maxiter < 1 || maxiter != floor(maxiter))
      stop("'maxiter' must be a positive integer")
    if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) ||
        !is.finite(tol) || tol < 0)
      stop("'tol' must be a finite numeric scalar >= 0")
    maxiter <- as.integer(maxiter)
    tol <- as.double(tol)
    regtype <- if (is.null(bws$regtype)) "lc" else bws$regtype
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    fit.progress.allow <- !isFALSE(dots$.np_fit_progress_allow) &&
      isTRUE(.np_progress_enabled(domain = "bandwidth"))
    fit.progress.handoff <- fit.progress.allow && isTRUE(dots$.np_fit_progress_handoff)
    fit.progress <- NULL
    fit.progress.active <- FALSE
    fit.progress.step <- NULL
    if (isTRUE(fit.progress.allow)) {
      fit.progress <- .np_scoef_fit_progress_begin(
        handoff = fit.progress.handoff,
        detail = if (fit.progress.handoff) "building moments" else NULL
      )
      fit.progress.active <- TRUE
      fit.progress.counter <- 0L
      fit.progress.step <- function(detail) {
        fit.progress.counter <<- fit.progress.counter + 1L
        fit.progress <<- .np_progress_step(
          fit.progress,
          done = fit.progress.counter,
          detail = detail
        )
        invisible(NULL)
      }
      on.exit({
        if (isTRUE(fit.progress.active))
          .np_progress_abort(fit.progress)
      }, add = TRUE)
    }

    miss.z <- missing(tzdat) || is.null(tzdat)

    # The returned native fit must replay the same z=x convention, including
    # prediction without ezdat, rather than the bandwidth call's old z data.
    if (miss.z && is.null(bws[["formula", exact = TRUE]])) {
      bws$zdati <- NULL
      bws$znames <- NULL
      bws <- .np_scbandwidth_role_metadata(bws)
    }

    native.newdata <- dots[["newdata", exact = TRUE]]
    if (missing(exdat) && missing(ezdat) && !is.null(native.newdata)) {
      native.eval <- .np_native_newdata_parts(
        native.newdata, if (is.null(bws$znames)) list(exdat = bws$xnames) else list(exdat = bws$xnames, ezdat = bws$znames), "npscoef")
      exdat <- native.eval$exdat
      if (!is.null(native.eval$ezdat)) ezdat <- native.eval$ezdat
    }

    explicit.ez <- !missing(ezdat)
    if (missing(exdat) && explicit.ez)
      exdat <- txdat
    if (!missing(exdat) && missing(ezdat) && !miss.z)
      ezdat <- tzdat
    eval.z <- !miss.z || explicit.ez
    miss.ex = missing(exdat)
    miss.ey = missing(eydat)

    ## if miss.ex then if !miss.ey then ey and tx must match, to get
    ## oos errors alternatively if miss.ey you get is errors if
    ## !miss.ex then if !miss.ey then ey and ex must match, to get oos
    ## se alternatively if miss.ey you get NO errors since we
    ## don't evaluate on the training data

    txdat <- toFrame(txdat)

    if (!(is.vector(tydat) || is.factor(tydat)))
      stop("'tydat' must be a vector or a factor")

    if (!miss.z)
      tzdat <- toFrame(tzdat)

    .np_require_paired_rows(txdat, tydat, "txdat", "tydat")
    if (!miss.z)
      .np_require_paired_rows(txdat, tzdat, "txdat", "tzdat")

    bws <- .np_bws_retain_native_training(bws, xdat = txdat, ydat = tydat,
      zdat = if (miss.z) NULL else tzdat)

    if (!miss.ex){
      exdat <- toFrame(exdat)

      if (eval.z)
        ezdat <- toFrame(ezdat)

      if (eval.z)
        .np_require_paired_rows(exdat, ezdat, "exdat", "ezdat")

      if (! txdat %~% exdat )
        stop("'txdat' and 'exdat' are not similar data frames!")

      if (!miss.ey){
        if (dim(exdat)[1] != length(eydat))
          stop("number of evaluation data 'exdat' and dependent data 'eydat' do not match")
      }

    } else if(!miss.ey) {
      if (dim(txdat)[1] != length(eydat))
        stop("number of training data 'txdat' and dependent data 'eydat' do not match")
    }

    if(iterate && !is.null(bws$bw.fitted) && !miss.ex){
      .np_warning("iteration is not supported for out of sample evaluations; using overall bandwidths")
      iterate = FALSE
    }

    ## catch and destroy NA's
    keep.rows <- rep_len(TRUE, nrow(txdat))
    train.df <- data.frame(txdat, tydat)
    if (!miss.z)
      train.df <- data.frame(train.df, tzdat)
    rows.omit <- attr(na.omit(train.df), "na.action")
    if (length(rows.omit) > 0L)
      keep.rows[as.integer(rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Training data has no rows without NAs")

    txdat <- .np_data_rows(txdat, keep.rows)
    tydat <- .np_data_rows(tydat, keep.rows, frame = FALSE)
    if (miss.ex && !miss.ey)
      eydat <- .np_data_rows(eydat, keep.rows, frame = FALSE)
    if (!miss.z)
      tzdat <- .np_data_rows(tzdat, keep.rows)

    if (!miss.ex){
      keep.eval <- rep_len(TRUE, nrow(exdat))
      eval.df <- data.frame(exdat)
      if (!miss.ey)
        eval.df <- data.frame(eval.df, eydat)
      if (eval.z)
        eval.df <- data.frame(eval.df, ezdat)
      rows.omit <- attr(na.omit(eval.df), "na.action")
      if (length(rows.omit) > 0L)
        keep.eval[as.integer(rows.omit)] <- FALSE

      exdat <- .np_data_rows(exdat, keep.eval)
      if (!miss.ey)
        eydat <- .np_data_rows(eydat, keep.eval, frame = FALSE)
      if (eval.z)
        ezdat <- .np_data_rows(ezdat, keep.eval)

      if (!any(keep.eval))
        stop("Evaluation data has no rows without NAs")
    }

    ## convert tydat, eydat to numeric, from a factor with levels from the y-data
    ## used during bandwidth selection.

    if (is.factor(tydat)){
      tydat <- adjustLevels(as.data.frame(tydat), bws$ydati)[,1]
      tydat <- (bws$ydati$all.dlev[[1]])[as.integer(tydat)]
    }
    else
      tydat <- as.double(tydat)

    if (miss.ey)
      eydat <- double()
    else {
      if (is.factor(eydat)){
        eydat <- adjustLevels(as.data.frame(eydat), bws$ydati)[,1]
        eydat <- (bws$ydati$all.dlev[[1]])[as.integer(eydat)]
      }
      else
        eydat <- as.double(eydat)
    }

    ## re-assign levels in training and evaluation data to ensure correct
    ## conversion to numeric type.

    txdat <- adjustLevels(txdat, bws$xdati)
    if (!miss.z)
      tzdat <- adjustLevels(tzdat, bws$zdati)

    if (!miss.ex){
      exdat <- adjustLevels(exdat, bws$xdati)
      if (eval.z)
        ezdat <- adjustLevels(ezdat, if (miss.z) bws$xdati else bws$zdati)
    }

    ## grab the evaluation data before it is converted to numeric
    if(miss.ex){
      teval <- txdat
      if (!miss.z)
        teval <- list(exdat = txdat, ezdat = tzdat)
    } else {
      teval <- exdat
      if (eval.z)
        teval <- list(exdat = exdat, ezdat = ezdat)
    }

    ## put the unordered, ordered, and continuous data in their own objects
    ## data that is not a factor is continuous.

    txdat <- toMatrix(txdat)

    if (!miss.ex){
      exdat <- toMatrix(exdat)
    }

    if (miss.z){
      tzdat <- txdat
      if (!miss.ex && !explicit.ez)
        ezdat <- exdat
      else if (!miss.ex)
        ezdat <- toMatrix(ezdat)
    }
    ## from this point on txdat and exdat have been recast as matrices
    ## construct 'W' matrix

    spec <- .npscoef_canonical_spec(source = bws, zdat = tzdat, where = "npscoef")
    reg.engine <- if (npIsCanonicalLp0Spec(spec, ncon = bws$ncon))
      "lc"
    else
      spec$regtype.engine
    W.train <- W <- as.matrix(data.frame(1,txdat))
    tnrow <- nrow(txdat)
    enrow <- (if (miss.ex) nrow(txdat) else nrow(exdat))

    if (!miss.ex)
      W <- as.matrix(data.frame(1,exdat))

    accepted_moment_covariance <- function(a, ridge0, s){
      nc.local <- ncol(a)
      I.local <- diag(rep(1.0, nc.local))
      ridge.local <- max(as.double(ridge0), 0.0)
      a.ridge <- a + ridge.local * I.local
      chol.inverse <- TRUE
      cm <- tryCatch(
        chol2inv(chol(a.ridge)),
        error = function(e) NULL
      )
      if (is.null(cm)) {
        # Signed kernels may yield an accepted nonsingular indefinite system.
        # Change the factorization, never the ridge or the fitted operator.
        chol.inverse <- FALSE
        cm <- tryCatch(
          solve(a.ridge),
          error = function(e) NULL
        )
      }
      if (is.null(cm))
        return(NULL)

      if (ridge.local > 0.0) {
        # The point solve corrects the intercept RHS: theta = C D b.
        # Apply its established overflow-safe correction to C's first column.
        cm[, 1L] <- cm[, 1L] + npRidgeInterceptCorrection(
          ridge = ridge.local, intercept = cm[, 1L],
          pristine.anchor = a[1L, 1L])
        if (any(!is.finite(cm[, 1L])))
          return(NULL)
        return(cm %*% s %*% t(cm))
      }
      if (chol.inverse)
        cm %*% s %*% cm
      else
        cm %*% s %*% t(cm)
    }

    solve_moment_system <- function(tyw, tww, W.eval.design, Wz.eval = NULL,
                                     progress_detail = NULL, allow.undefined = FALSE) {
      neval.local <- ncol(tyw)
      ncoef <- nrow(tyw)
      pcoef <- ncol(W.eval.design)
      coef.out <- matrix(NA_real_, nrow = pcoef, ncol = neval.local)
      theta.out <- if (is.null(Wz.eval)) NULL else matrix(NA_real_, nrow = ncoef, ncol = neval.local)
      theta.batch <- .npscoef_batch_zero_solve(tyw = tyw, tww = tww)
      if (!is.null(theta.batch)) {
        if (is.null(Wz.eval)) {
          coef.out[,] <- theta.batch
        } else {
          theta.out[,] <- theta.batch
          coef.out[,] <- .npscoef_batch_project(theta.batch, Wz.eval)
        }
        if (!is.null(fit.progress.step))
          for (ii in seq_len(neval.local))
            fit.progress.step(progress_detail)
        return(list(
          coef = coef.out,
          theta = theta.out,
          ridge = rep.int(0.0, neval.local)
        ))
      }
      ridge.grid <- npRidgeSequenceAdditive(n.train = tnrow, cap = 1.0)
      invalid <- rep.int(FALSE, neval.local)
      ridge <- rep.int(ridge.grid[1L], neval.local)
      ridge.idx <- rep.int(1L, neval.local)
      doridge <- rep.int(TRUE, neval.local)

      while(any(doridge)){
        iloo <- seq_len(neval.local)[doridge]
        for (ii in iloo) {
          doridge[ii] <- FALSE
          ridge.val <- npRidgeInterceptCorrection(
            ridge = ridge[ii], intercept = tyw[, ii][1L],
            pristine.anchor = tww[, , ii][1L, 1L]
          )
          if (is.finite(ridge.val)) {
            theta.ii <- .npscoef_fast_moment_solve(
              tww.slice = tww[, , ii],
              tyw.slice = tyw[, ii],
              ridge.add = ridge[ii],
              ridge.val = ridge.val
            )
            if (is.null(theta.ii)) {
              theta.ii <- tryCatch(
                solve(tww[,,ii] + diag(rep(ridge[ii], ncoef)),
                      tyw[,ii] + c(ridge.val, rep(0, ncoef - 1))),
                error = function(e) e
              )
            }
            if (inherits(theta.ii, "error")) {
              ridge.idx[ii] <- ridge.idx[ii] + 1L
              if (ridge.idx[ii] <= length(ridge.grid)) {
                ridge[ii] <- ridge.grid[ridge.idx[ii]]
                doridge[ii] <- TRUE
              }
              theta.ii <- rep(NA_real_, ncoef)
            }
          } else {
            theta.ii <- rep(NA_real_, ncoef)
          }

          if (!doridge[ii] && any(!is.finite(theta.ii))) {
            invalid[ii] <- TRUE
            theta.ii[] <- NA_real_
          }

          if (is.null(Wz.eval)) {
            coef.out[,ii] <- theta.ii
          } else {
            theta.out[,ii] <- theta.ii
            coef.out[,ii] <- as.vector(crossprod(
              Wz.eval[ii,],
              matrix(theta.ii, nrow = ncol(Wz.eval), ncol = pcoef)
            ))
          }
          if (!is.null(fit.progress.step))
            fit.progress.step(progress_detail)
        }
      }

      invalid <- which(invalid)
      if (length(invalid) && !allow.undefined)
        .np_undefined_fit_rows(invalid, "npscoef()")
      list(coef = coef.out, theta = theta.out, ridge = ridge, invalid = invalid)
    }

    solve_single_moment_system <- function(tyw.vec, tww.mat, allow.undefined = FALSE) {
      ncoef <- length(tyw.vec)
      ridge.grid <- npRidgeSequenceAdditive(n.train = tnrow, cap = 1.0)
      ridge <- ridge.grid[1L]
      ridge.idx <- 1L

      repeat {
        ridge.val <- npRidgeInterceptCorrection(
          ridge = ridge, intercept = tyw.vec[1L],
          pristine.anchor = tww.mat[1L, 1L]
        )
        if (!is.finite(ridge.val))
          break
        theta <- .npscoef_fast_moment_solve(
          tww.slice = tww.mat,
          tyw.slice = tyw.vec,
          ridge.add = ridge,
          ridge.val = ridge.val
        )
        if (is.null(theta)) {
          theta <- tryCatch(
            solve(
              tww.mat + diag(rep(ridge, ncoef)),
              tyw.vec + c(ridge.val, rep(0, ncoef - 1L))
            ),
            error = function(e) e
          )
        }
        if (!inherits(theta, "error")) {
          if (all(is.finite(theta)))
            return(list(coef = as.double(theta), ridge = ridge))
          break
        }

        ridge.idx <- ridge.idx + 1L
        if (ridge.idx > length(ridge.grid))
          break
        ridge <- ridge.grid[ridge.idx]
      }
      if (!allow.undefined)
        .np_undefined_fit_rows(1L, "npscoef()")
      list(coef = rep(NA_real_, ncoef), ridge = ridge, invalid = 1L)
    }

    moment_npksum <- function(args) {
      .npscoefbw_search_ksum(if (identical(reg.engine, "lc")) .np_estimator_loo_ksum else .npscoef_npksum,
              args)
    }
    lp1_moment_npksum <- function(...) {
      moment_npksum(list(...))
    }

    cat.profile.moments.cache <- NULL
    get_cat_profile_moments_cache <- function() {
      if (is.null(cat.profile.moments.cache)) {
        yW.local <- cbind(tydat, W.train)
        train.codes <- .np_cat_profile_code_matrix(tzdat)
        train.keys <- .np_cat_profile_keys(train.codes)
        profile.keys <- unique(train.keys)
        train.id <- match(train.keys, profile.keys)
        train.rep <- match(profile.keys, train.keys)
        train.profile.codes <- train.codes[train.rep, , drop = FALSE]
        train.profile.dat <- tzdat[train.rep, , drop = FALSE]
        G <- length(profile.keys)
        p <- ncol(yW.local)
        cross.profile <- matrix(0.0, nrow = G, ncol = p * p)
        for (j in seq_len(p)) {
          for (k in seq_len(p)) {
            cross.profile[, (j - 1L) * p + k] <-
              .np_cat_profile_rowsum(yW.local[, j] * yW.local[, k],
                                     train.id, G)[, 1L]
          }
        }
        cat.profile.moments.cache <<- list(
          train.id = train.id,
          train.profile.codes = train.profile.codes,
          train.profile.dat = train.profile.dat,
          G = G,
          p = p,
          cross.profile = cross.profile
        )
      }
      cat.profile.moments.cache
    }

    lc_cat_profile_moments <- function(z.eval, u2 = NULL) {
      z.eval.local <- if (is.null(z.eval)) tzdat else z.eval
      eval.codes <- .np_cat_profile_code_matrix(z.eval.local)
      cp <- get_cat_profile_moments_cache()

      L.eval <- .np_regression_cat_profile_kernel_matrix(
        eval.codes = eval.codes,
        train.codes = cp$train.profile.codes,
        xdat = cp$train.profile.dat,
        bws = bws
      )

      p <- cp$p
      main.flat <- L.eval %*% cp$cross.profile
      main.ks <- array(t(main.flat),
                       dim = c(p, p, nrow(z.eval.local)))
      tyw.out <- main.ks[-1L, 1L, , drop = FALSE]
      if (length(dim(tyw.out)) == 3L)
        dim(tyw.out) <- c(dim(tyw.out)[1L], dim(tyw.out)[3L])
      tww.out <- main.ks[-1L, -1L, , drop = FALSE]

      s.out <- NULL
      if (!is.null(u2)) {
        pw <- ncol(W.train)
        cross.s.profile <- matrix(0.0, nrow = cp$G, ncol = pw * pw)
        for (j in seq_len(pw)) {
          for (k in seq_len(pw)) {
            cross.s.profile[, (j - 1L) * pw + k] <-
              .np_cat_profile_rowsum(as.double(u2) * W.train[, j] * W.train[, k],
                                     cp$train.id, cp$G)[, 1L]
          }
        }
        s.flat <- (L.eval^2) %*% cross.s.profile
        s.out <- array(t(s.flat),
                       dim = c(pw, pw, nrow(z.eval.local)))
      }

      list(tyw = tyw.out, tww = tww.out, s = s.out)
    }

    use.cat.profile.lc <- identical(reg.engine, "lc") &&
      !leave.one.out &&
      identical(bws$type, "fixed") &&
      npUseCategoricalCompress(ncon = bws$ncon,
                               ncat = bws$nuno + bws$nord) &&
      !miss.z &&
      isTRUE(bws$ncon == 0L) &&
      isTRUE((bws$nuno + bws$nord) > 0L) &&
      !(iterate && !is.null(bws$bw.fitted) && miss.ex)

    lc_moments <- function(z.eval, leave.one.out.eval, u2 = NULL) {
      if (use.cat.profile.lc && !leave.one.out.eval)
        return(lc_cat_profile_moments(z.eval = z.eval, u2 = u2))

      yW.local <- cbind(tydat, W.train)
      ksum.args <- list(
        txdat = tzdat,
        tydat = yW.local,
        weights = yW.local,
        bws = bws,
        leave.one.out = leave.one.out.eval,
        bandwidth.divide = TRUE
      )
      if (!leave.one.out.eval && !is.null(z.eval))
        ksum.args$exdat <- z.eval
      main.ks <- moment_npksum(ksum.args)$ksum
      tyw.out <- main.ks[-1L, 1L, , drop = FALSE]
      if (length(dim(tyw.out)) == 3L)
        dim(tyw.out) <- c(dim(tyw.out)[1L], dim(tyw.out)[3L])
      tww.out <- main.ks[-1L, -1L, , drop = FALSE]

      s.out <- NULL
      if (!is.null(u2)) {
        cov.args <- list(
          txdat = tzdat,
          tydat = W.train,
          weights = W.train * as.double(u2),
          bws = bws,
          leave.one.out = leave.one.out.eval,
          bandwidth.divide = TRUE,
          kernel.pow = 2
        )
        if (!leave.one.out.eval && !is.null(z.eval))
          cov.args$exdat <- z.eval
        s.out <- moment_npksum(cov.args)$ksum
      }

      list(tyw = tyw.out, tww = tww.out, s = s.out)
    }

    lp_state <- if (identical(reg.engine, "lp")) {
      .npscoef_lp_state(
        bws = bws,
        tzdat = tzdat,
        ezdat = if (miss.ex) tzdat else ezdat,
        leave.one.out = leave.one.out,
        where = "npscoef"
      )
    } else {
      NULL
    }

    do.iterate <- (iterate && !is.null(bws$bw.fitted) && miss.ex && identical(reg.engine, "lc"))
    gate.zdat <- if (miss.ex) tzdat else {
      # Native columns are positional. Align only the eligibility copy;
      # rbind.data.frame otherwise imposes an unrelated name-matching rule.
      gate.eval <- ezdat
      if (!identical(colnames(gate.eval), colnames(tzdat)))
        colnames(gate.eval) <- colnames(tzdat)
      rbind(tzdat, gate.eval)
    }
    fast.largeh.lc <- identical(reg.engine, "lc") &&
      !leave.one.out &&
      identical(bws$type, "fixed") &&
      !do.iterate &&
      .npscoefbw_fast_eligible(bws, eval.zdat = gate.zdat)
    fast.largeh.lp1 <- identical(reg.engine, "lp") &&
      !leave.one.out &&
      identical(bws$type, "fixed") &&
      identical(spec$basis.engine, "glp") &&
      !isTRUE(spec$bernstein.basis.engine) &&
      all(as.integer(spec$degree.engine) == 1L) &&
      .npscoefbw_fast_eligible(bws, eval.zdat = gate.zdat)
    fast.largeh <- fast.largeh.lc || fast.largeh.lp1

    lc_fast_global_moments <- function(z.eval.one, u2 = NULL) {
      yW.local <- cbind(tydat, W.train)
      ksum.args <- list(
        txdat = tzdat,
        tydat = yW.local,
        weights = yW.local,
        exdat = z.eval.one,
        bws = bws,
        bandwidth.divide = TRUE
      )
      main.ks <- moment_npksum(ksum.args)$ksum
      out <- list(
        tyw = as.double(main.ks[-1L, 1L, 1L]),
        tww = main.ks[-1L, -1L, 1L, drop = TRUE]
      )

      if (!is.null(u2)) {
        cov.args <- list(
          txdat = tzdat,
          tydat = W.train,
          weights = W.train * as.double(u2),
          exdat = z.eval.one,
          bws = bws,
          bandwidth.divide = TRUE,
          kernel.pow = 2
        )
        out$s <- moment_npksum(cov.args)$ksum[, , 1L, drop = TRUE]
      } else {
        out$s <- NULL
      }

      out
    }

    lp_tensor_moments <- function(state, u2 = NULL) {
      tensor.train <- .npscoef_row_tensor_design(W.train, state$W.train)
      ytensor <- cbind(tydat, tensor.train)
      ksum.args <- list(
        txdat = state$z.train,
        tydat = ytensor,
        weights = ytensor,
        bws = state$rbw,
        leave.one.out = state$leave.one.out,
        bandwidth.divide = TRUE
      )
      if (!state$leave.one.out)
        ksum.args$exdat <- state$z.eval
      main.ks <- moment_npksum(ksum.args)$ksum
      tyw.out <- main.ks[-1L, 1L, , drop = FALSE]
      if (length(dim(tyw.out)) == 3L)
        dim(tyw.out) <- c(dim(tyw.out)[1L], dim(tyw.out)[3L])
      tww.out <- main.ks[-1L, -1L, , drop = FALSE]

      s.out <- NULL
      if (!is.null(u2)) {
        cov.args <- list(
          txdat = state$z.train,
          tydat = tensor.train,
          weights = tensor.train * as.double(u2),
          bws = state$rbw,
          leave.one.out = state$leave.one.out,
          bandwidth.divide = TRUE,
          kernel.pow = 2
        )
        if (!state$leave.one.out)
          cov.args$exdat <- state$z.eval
        s.out <- moment_npksum(cov.args)$ksum
      }

      list(tyw = tyw.out, tww = tww.out, s = s.out)
    }

    moments <- NULL
    allow.undefined <- !miss.ex && isTRUE(.np_allow_undefined)
    if (fast.largeh.lc) {
      eval.z.one <- if (miss.ex) tzdat[1L, , drop = FALSE] else ezdat[1L, , drop = FALSE]
      fast.eval <- lc_fast_global_moments(z.eval.one = eval.z.one)
      if (!is.null(fit.progress.step))
        fit.progress.step("solving global coefficients")
      fast.solve <- solve_single_moment_system(
        tyw.vec = fast.eval$tyw,
        tww.mat = fast.eval$tww,
        allow.undefined = allow.undefined
      )
      if (!is.null(fit.progress.step))
        fit.progress.step("assembling fitted values")
      coef.vec <- fast.solve$coef
      coef.mat <- matrix(coef.vec, nrow = length(coef.vec), ncol = enrow)
      ridge <- rep.int(fast.solve$ridge, enrow)
    } else if (fast.largeh.lp1) {
      fast.eval <- .npscoef_lp1_largeh_global_fit(
        bws = bws,
        tzdat = tzdat,
        ezdat = if (miss.ex) tzdat else ezdat,
        W.train = W.train,
        tydat = tydat,
        leave.one.out = leave.one.out,
        where = "npscoef",
        solver = function(a, b)
          solve_single_moment_system(a, b, allow.undefined = allow.undefined),
        ksum_fun = lp1_moment_npksum
      )
      if (!is.null(fit.progress.step))
        fit.progress.step("solving global coefficients")
      coef.mat <- fast.eval$coef
      ridge <- rep.int(fast.eval$ridge, enrow)
    } else if (identical(reg.engine, "lc")) {
      moments <- lc_moments(
        z.eval = if (miss.ex) NULL else ezdat,
        leave.one.out.eval = leave.one.out
      )
      solver <- solve_moment_system(
        tyw = moments$tyw,
        tww = moments$tww,
        W.eval.design = W,
        progress_detail = "solving coefficient rows",
        allow.undefined = allow.undefined
      )
    } else {
      moments <- lp_tensor_moments(lp_state)
      solver <- solve_moment_system(
        tyw = moments$tyw,
        tww = moments$tww,
        W.eval.design = W,
        Wz.eval = lp_state$W.eval,
        progress_detail = "solving coefficient rows",
        allow.undefined = allow.undefined
      )
    }

    if (!fast.largeh) {
      coef.mat <- solver$coef
      ridge <- solver$ridge
    }
    invalid.rows <- if (!fast.largeh) solver[["invalid"]] else {
      invalid <- if (fast.largeh.lc) fast.solve[["invalid"]] else fast.eval[["invalid"]]
      if (length(invalid)) seq_len(enrow) else integer()
    }

    # Plot-only demand: retain the canonical full-geometry moment/ridge owner.
    # Ordinary fits never construct or retain a response projection.
    if (!is.null(.np_coefficient_projection)) {
      j <- .np_coefficient_projection
      if (iterate || se || leave.one.out || length(j) != 1L ||
          !is.numeric(j) || !is.finite(j) || j != floor(j) ||
          j < 0L || j >= nrow(coef.mat))
        stop("invalid private smooth coefficient projection request", call. = FALSE)
      if (isTRUE(fit.progress.active)) {
        fit.progress <- .np_progress_end(fit.progress)
        fit.progress.active <- FALSE
      }
      return(list(
        bws = if (is.null(lp_state)) bws else lp_state$rbw,
        z.train = if (is.null(lp_state)) tzdat else lp_state$z.train,
        z.eval = if (is.null(lp_state)) {
          if (miss.ex) tzdat else ezdat
        } else lp_state$z.eval,
        design = if (is.null(lp_state)) W.train else
          .npscoef_row_tensor_design(W.train, lp_state$W.train),
        basis.eval = if (is.null(lp_state)) matrix(1, enrow, 1L) else lp_state$W.eval,
        tww = if (fast.largeh) array(fast.eval$tww,
          c(nrow(fast.eval$tww), ncol(fast.eval$tww), 1L)) else moments$tww,
        ridge = ridge, invalid = invalid.rows, global = fast.largeh,
        profile.weights = !fast.largeh && use.cat.profile.lc,
        profile = if (!fast.largeh && use.cat.profile.lc)
          get_cat_profile_moments_cache()[c("train.id", "train.profile.codes",
                                            "train.profile.dat")] else NULL,
        index = as.integer(j), t0 = as.double(coef.mat[j + 1L, ])
      ))
    }

    if (iterate && !is.null(bws$bw.fitted) && miss.ex && !identical(reg.engine, "lc"))
      .np_warning("iterate=TRUE currently supports regtype='lc' for npscoef; using iterate=FALSE")
    if (do.iterate){
      resid <- tydat - sapply(seq_len(enrow), function(i) { W[i,, drop = FALSE] %*% coef.mat[,i] })

      i = 0
      max.err <- .Machine$double.xmax
      aydat <- max(mean(abs(tydat)),
                   stats::sd(as.double(tydat)),
                   .Machine$double.eps,
                   na.rm = TRUE)

      n.part <- (ncol(txdat)+1)

      while((max.err > tol) && ((i <- i + 1) <= maxiter)){
        resid.old <- resid
        for (j in seq_len(n.part)) {
          partial <- W[,j] * coef.mat[j,] + resid

          partial.bws <- bws
          if (!is.null(bws$bw.fitted))
            partial.bws <- .npscoef_apply_bw_to_scbw(
              scbw = bws,
              param = bws$bw.fitted[, j],
              nobs = nrow(txdat)
            )

          twww <- .npscoefbw_search_ksum(.np_estimator_loo_ksum, list(
            txdat=tzdat,
            tydat=cbind(partial * W[,j],W[,j]^2),
            weights=cbind(partial * W[,j],1),
            bws=partial.bws,
            leave.one.out=leave.one.out
          ))$ksum

          coef.mat[j,] <- twww[2,1,]/NZD(twww[2,2,])
          resid <- partial - W[,j] * coef.mat[j,]
          if (!is.null(fit.progress.step))
            fit.progress.step(sprintf("backfit cycle %d partial %d/%d", i, j, n.part))
        }
        max.err <- max(abs(resid.old - resid))/aydat
      }
      if (max.err > tol)
        .np_warning(paste("backfit iterations did not converge. max err= ", max.err,", tol= ", tol,", maxiter= ", maxiter, sep=''))
      mean <- tydat - resid
    } else {
      mean <- sapply(seq_len(enrow), function(i) { W[i,, drop = FALSE] %*% coef.mat[,i] })
    }

    if (!miss.ey) {
      RSQ = RSQfunc(eydat, mean)
      MSE = MSEfunc(eydat, mean)
      MAE = MAEfunc(eydat, mean)
      MAPE = MAPEfunc(eydat, mean)
      CORR = CORRfunc(eydat, mean)
      SIGN = SIGNfunc(eydat, mean)
    } else if(miss.ex) {
      RSQ = RSQfunc(tydat, mean)
      MSE = MSEfunc(tydat, mean)
      MAE = MAEfunc(tydat, mean)
      MAPE = MAPEfunc(tydat, mean)
      CORR = CORRfunc(tydat, mean)
      SIGN = SIGNfunc(tydat, mean)
    }

    if (se && do.iterate) {
      .np_warning("standard errors are not available for iterated npscoef fits; returning fitted values without merr/gerr")
      se <- FALSE
    }

    # Training residuals have the same owner with or without uncertainty.
    # External residual-only requests need the training solve, not its sandwich.
    if (se || residuals) {
      if (se || !miss.ex) {
        if (fast.largeh.lc) {
          if (miss.ex) {
            train.solve <- fast.solve
            mean.fit <- mean
          } else {
            train.fast <- lc_fast_global_moments(z.eval.one = tzdat[1L, , drop = FALSE])
            train.solve <- solve_single_moment_system(
              tyw.vec = train.fast$tyw,
              tww.mat = train.fast$tww
            )
            mean.fit <- as.vector(W.train %*% train.solve$coef)
          }
          resid <- tydat - mean.fit
          if (se) {
            u2.W <- resid^2
            s.fast <- lc_fast_global_moments(
              z.eval.one = if (miss.ex) tzdat[1L, , drop = FALSE] else ezdat[1L, , drop = FALSE],
              u2 = u2.W
            )$s
            if (!is.null(fit.progress.step))
              fit.progress.step("estimating standard errors")
            vcv.beta.fast <- if (length(invalid.rows)) NULL else
              accepted_moment_covariance(fast.eval$tww, fast.solve$ridge, s.fast)
            merr <- rep(NA_real_, enrow)
            beta.se <- matrix(NA_real_, nrow = enrow, ncol = nrow(coef.mat))
            if (!is.null(vcv.beta.fast)) {
              merr <- sqrt(pmax(rowSums((W %*% vcv.beta.fast) * W), 0.0))
              beta.se[] <- rep(sqrt(pmax(diag(vcv.beta.fast), 0.0)), each = enrow)
            }
          }
        } else if (fast.largeh.lp1) {
          if (miss.ex) {
            train.fast <- fast.eval
            mean.fit <- mean
          } else {
            train.fast <- .npscoef_lp1_largeh_global_fit(
              bws = bws,
              tzdat = tzdat,
              ezdat = tzdat,
              W.train = W.train,
              tydat = tydat,
              leave.one.out = leave.one.out,
              where = "npscoef",
              solver = solve_single_moment_system,
              ksum_fun = lp1_moment_npksum
            )
            mean.fit <- sapply(seq_len(tnrow), function(i) { W.train[i,, drop = FALSE] %*% train.fast$coef[,i] })
          }
          resid <- tydat - mean.fit
          if (se) {
            u2.W <- resid^2
            s.fast <- .npscoef_lp1_largeh_global_fit(
              bws = bws,
              tzdat = tzdat,
              ezdat = if (miss.ex) tzdat else ezdat,
              W.train = W.train,
              tydat = tydat,
              u2 = u2.W,
              leave.one.out = leave.one.out,
              where = "npscoef",
              solver = solve_single_moment_system,
              ksum_fun = lp1_moment_npksum
            )$s
            if (!is.null(fit.progress.step))
              fit.progress.step("estimating standard errors")
            vcv.theta.fast <- if (length(invalid.rows)) NULL else
              accepted_moment_covariance(fast.eval$tww, fast.eval$ridge, s.fast)
            merr <- rep(NA_real_, enrow)
            beta.se <- matrix(NA_real_, nrow = enrow, ncol = nrow(coef.mat))
            if (!is.null(vcv.theta.fast)) {
              for (i in seq_len(enrow)) {
                trans.i <- kronecker(diag(ncol(W)), matrix(fast.eval$lp_state$W.eval[i,], nrow = 1L))
                vcv.beta.fast <- trans.i %*% vcv.theta.fast %*% t(trans.i)
                w.i <- W[i,, drop = FALSE]
                merr[i] <- sqrt(max(drop(w.i %*% vcv.beta.fast %*% t(w.i)), 0.0))
                beta.se[i,] <- sqrt(pmax(diag(vcv.beta.fast), 0.0))
              }
            }
          }
        } else if (miss.ex && !do.iterate) {
          mean.fit <- mean
          resid <- tydat - mean.fit
          u2.W <- resid^2
          if (identical(reg.engine, "lc")) {
            moments$s <- lc_moments(
              z.eval = NULL,
              leave.one.out.eval = leave.one.out,
              u2 = u2.W
            )$s
          } else {
            moments$s <- lp_tensor_moments(lp_state, u2 = u2.W)$s
          }
        } else if (identical(reg.engine, "lc")) {
          train.moments <- lc_moments(z.eval = NULL, leave.one.out.eval = leave.one.out)
          train.solve <- solve_moment_system(
            tyw = train.moments$tyw,
            tww = train.moments$tww,
            W.eval.design = W.train
          )
          mean.fit <- sapply(seq_len(tnrow), function(i) { W.train[i,, drop = FALSE] %*% train.solve$coef[,i] })
          resid <- tydat - mean.fit
          if (se) {
            u2.W <- resid^2
            moments$s <- lc_moments(
              z.eval = if (miss.ex) NULL else ezdat,
              leave.one.out.eval = leave.one.out,
              u2 = u2.W
            )$s
          }
        } else {
          lp_state.err <- .npscoef_lp_state(
            bws = bws,
            tzdat = tzdat,
            ezdat = tzdat,
            leave.one.out = leave.one.out,
            where = "npscoef"
          )
          train.moments <- lp_tensor_moments(lp_state.err)
          train.solve <- solve_moment_system(
            tyw = train.moments$tyw,
            tww = train.moments$tww,
            W.eval.design = W.train,
            Wz.eval = lp_state.err$W.eval
          )
          mean.fit <- sapply(seq_len(tnrow), function(i) { W.train[i,, drop = FALSE] %*% train.solve$coef[,i] })
          resid <- tydat - mean.fit
          if (se) {
            u2.W <- resid^2
            moments$s <- lp_tensor_moments(lp_state, u2 = u2.W)$s
          }
        }
      } else if (residuals && miss.ex) {
        resid <- tydat - mean
      }
    }

    if (!se)
      beta.se <- NULL
    if(se && !fast.largeh){
      u2 <- as.double(u2.W)
      merr <- rep(NA_real_, enrow)
      beta.se <- matrix(NA_real_, nrow = enrow, ncol = nrow(coef.mat))
      valid.rows <- seq_len(enrow)
      if (length(invalid.rows))
        valid.rows <- valid.rows[-invalid.rows]
      for (i in valid.rows) {
        vcv.theta <- accepted_moment_covariance(
          moments$tww[,,i], ridge[i], moments$s[,,i])
        if (is.null(vcv.theta))
          next

        if (identical(reg.engine, "lc")) {
          vcv.beta <- vcv.theta
        } else {
          trans.i <- kronecker(diag(ncol(W)), matrix(lp_state$W.eval[i,], nrow = 1L))
          vcv.beta <- trans.i %*% vcv.theta %*% t(trans.i)
        }

        w.i <- W[i,,drop=FALSE]
        merr[i] <- sqrt(max(drop(w.i %*% vcv.beta %*% t(w.i)), 0.0))
        beta.se[i,] <- sqrt(pmax(diag(vcv.beta), 0.0))
        if (!is.null(fit.progress.step))
          fit.progress.step("estimating standard errors")
      }

    }

    sc.obj.args <- list(
      bws = bws,
      eval = teval,
      mean = mean,
      residuals = residuals,
      betas = betas,
      se = se,
      ntrain = nrow(txdat),
      trainiseval = miss.ex
    )
    if (se && !do.iterate)
      sc.obj.args$merr <- merr
    if (ncol(txdat) > 0L) {
      sc.obj.args$grad <- t(coef.mat[-1,,drop = FALSE])
      if (se && !do.iterate && !is.null(beta.se))
        sc.obj.args$gerr <- beta.se[, -1, drop = FALSE]
    }
    if (betas)
      sc.obj.args$beta <- t(coef.mat)
    if (residuals)
      sc.obj.args$resid <- resid
    if (!(miss.ey && !miss.ex))
      sc.obj.args$xtra <- c(RSQ, MSE, MAE, MAPE, CORR, SIGN)
    ev <- do.call(smoothcoefficient, sc.obj.args)
    ev <- .np_profile_describe(ev, if (miss.ex) "Training Z" else "Evaluation Z",
                               if (miss.ex) tzdat else ezdat)
    # An outcome-only override changes reported scores, not the fitted sample.
    # Reuse the existing training score on the ordinary path; never refit.
    ev$training.MSE <- if (miss.ex) {
      if (miss.ey) MSE else MSEfunc(tydat, mean)
    } else NA_real_
    ev$eval.rows.omit <- if (miss.ex) integer(0) else which(!keep.eval)
    # Replay only fitting controls, never calls, caller frames or training data.
    ev$fit.controls <- list(iterate = iterate, maxiter = maxiter, tol = tol,
                            leave.one.out = leave.one.out)
    fit.elapsed <- proc.time()[3] - fit.start
    optim.time <- if (!is.null(bws$total.time) && is.finite(bws$total.time)) as.double(bws$total.time) else NA_real_
    total.time <- fit.elapsed + (if (is.na(optim.time)) 0.0 else optim.time)
    ev$timing <- bws$timing
    ev$total.time <- total.time
    ev$optim.time <- optim.time
    ev$fit.time <- fit.elapsed
    ev$nomad.time <- if (!is.null(bws$nomad.time) && is.finite(bws$nomad.time)) as.double(bws$nomad.time) else NA_real_
    ev$powell.time <- if (!is.null(bws$powell.time) && is.finite(bws$powell.time)) as.double(bws$powell.time) else NA_real_
    if (isTRUE(fit.progress.active)) {
      fit.progress <- .np_progress_end(fit.progress)
      fit.progress.active <- FALSE
    }
    if (length(invalid.rows))
      .np_undefined_fit_rows(invalid.rows, "npscoef()", external = TRUE)
    ev

  }

npscoef.scbandwidth <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat = stop("training data 'tydat' missing"),
           tzdat = NULL,
           exdat,
           eydat,
           ezdat,
           betas = FALSE,
           se = FALSE,
           iterate = TRUE,
           leave.one.out = FALSE,
           maxiter = 100,
           residuals = FALSE,
           tol = .Machine$double.eps,
           ...){
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npscoef", native = TRUE)

  .np_reject_native_data(substitute(list(...))[-1L])

    npRejectLegacyBooleanErrors(.np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE), "npscoef")
    residuals <- npValidateScalarLogical(residuals, "residuals")
    se <- npValidateScalarLogical(se, "se")
    iterate <- npValidateScalarLogical(iterate, "iterate")
    leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")
    betas <- npValidateScalarLogical(betas, "betas")
    if (!is.numeric(maxiter) || length(maxiter) != 1L || is.na(maxiter) ||
        !is.finite(maxiter) || maxiter < 1 || maxiter != floor(maxiter))
      stop("'maxiter' must be a positive integer")
    if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) ||
        !is.finite(tol) || tol < 0)
      stop("'tol' must be a finite numeric scalar >= 0")
    maxiter <- as.integer(maxiter)
    tol <- as.double(tol)

    .npRmpi_require_active_slave_pool(where = "npscoef()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    if (.npRmpi_npscoef_should_localize(bws) &&
        !isTRUE(getOption("npRmpi.local.regression.mode", FALSE))) {
      result <- .npRmpi_with_local_regression(.npRmpi_eval_without_dispatch(match.call(), parent.frame()))
      return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame()))
    }
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    fit.progress.allow <- !isFALSE(dots$.np_fit_progress_allow)
    use.master.fit.progress <- .npRmpi_autodispatch_active() &&
      !isTRUE(.npRmpi_autodispatch_called_from_bcast()) &&
      isTRUE(fit.progress.allow) &&
      isTRUE(.np_progress_enabled(domain = "bandwidth"))
    if (!use.master.fit.progress && .npRmpi_autodispatch_active()) {
      result <- .npRmpi_autodispatch_call(.np_omit_missing_na_call(match.call(), environment()), parent.frame(), owner.name = "npscoef.scbandwidth")
      # A native replacement fit can adopt z=x. Preserve that role decision
      # when restoring the selected bandwidth's other labels and telemetry.
      if (is.null(result$bws[["formula", exact = TRUE]]) &&
          is.null(result$bws$zdati)) {
        bws$znames <- NULL
        bws$zdati <- NULL
        bws <- .np_scbandwidth_role_metadata(bws)
      }
      result <- .npRmpi_restore_nomad_fit_bws_metadata(result, bws)
      return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame()))
    }

    .np_require_numeric_response(tydat, "npscoef", "tydat")
    if (!missing(eydat))
      .np_require_numeric_response(eydat, "npscoef", "eydat")
    result <- .np_scoef_fit_internal(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      tzdat = tzdat,
      exdat = exdat,
      eydat = eydat,
      ezdat = ezdat,
      betas = betas,
      se = se,
      iterate = iterate,
      leave.one.out = leave.one.out,
      maxiter = maxiter,
      residuals = residuals,
      tol = tol,
      .np_allow_undefined = TRUE,
      ...
    )
    .np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame())
  }
