# We implement Ichimura's single index model and Klein and Spady's
# single index model using npksum() and the nlm() minimization
# routine in R. These semiparametric models are used to reduce
# dimensionality to a one-dimensional nonparametric estimator, though
# at the potential cost of misspecification.

# Note also that we will use the so-called scale normalization, i.e.,
# that beta_1=1 (no need to estimate) which reduces search by 1
# parameter (this is obviously restricted search subject to beta_1=1).

# Define the index function model... it is a simple local constant
# estimator of y on a linear index X\beta where beta_1 is presumed to
# be 1 by restriction though, at this stage, the user may feed in any
# value they so desire.

npindex <-
  function(bws, ..., B = 399){
  if (!missing(bws)) .np_shape_guard(bws)
    mc <- match.call(expand.dots = FALSE)
    .np_validate_public_dots(mc[["..."]], "npindex")
    if (!missing(bws) && "na.action" %in% names(mc[["..."]]))
      .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npindex")
    args <- .np_formula_dispatch_args(
      NULL, substitute(list(...))[-1L], environment(),
      data.roles = c("txdat", "tydat"),
      call = sys.call(), caller = parent.frame())
    npRejectLegacyBooleanErrors(args, "npindex")
    npRejectLegacyBootstrapCount(names(args), "npindex")
    .np_singleindex_reject_higher_gradient_order(args, where = "npindex")

    if (!missing(bws) && length(args) && inherits(bws, "sibandwidth")) {
      # The index interface also accepts the formula as the first argument after bws.
      if (!("formula" %in% names(args)) && inherits(args[[1L]], "formula") &&
          is.null(args$txdat))
        names(args)[1L] <- "formula"
      .np_check_saved_bandwidth_formula(bws, args, "npindex")
    }
    formula.input <- args[["formula", exact = TRUE]]
    if (inherits(formula.input, "formula") && is.null(args$txdat)) {
      args$formula <- NULL
      if (!missing(bws)) args$.np_index_explicit_bws <- bws
      args$B <- B
      fit <- .np_formula_dispatch_call(npindex.formula,
                     c(list(bws = formula.input), args),
                     substitute(list(...))[-1L], envir = environment())
      if (!missing(bws) && inherits(bws, "sibandwidth")) {
        # Record the user's bandwidth expression, not a literal copy of the object.
        fit$call <- .np_public_replay_call(mc, "npindex")
        environment(fit$call) <- .np_call_owner_environment(
          parent.frame(), replacement = environment(formula.input))
      }
      return(fit)
    }

    if (!missing(bws)){
      if (length(args) > 0L &&
          inherits(args[[1L]], "formula") &&
          is.null(args$txdat)) {
        formula <- args[[1L]]
        args <- args[-1L]
        args$.np_index_explicit_bws <- bws
        args$B <- B
        return(.np_formula_dispatch_call(npindex.formula,
                       c(list(bws = formula), args),
                       substitute(list(...))[-1L], envir = environment()))
      }
      if (inherits(bws, "formula") && is.null(args$txdat))
        UseMethod("npindex", bws)
      if (is.recursive(bws)){
        if (!is.null(bws$formula) && is.null(args$txdat))
          UseMethod("npindex",bws$formula)
        else if (!is.null(bws$call) && is.null(args$txdat))
          UseMethod("npindex",bws$call)
        else if (!is.call(bws))
          UseMethod("npindex",bws)
        else
          UseMethod("npindex",NULL)
      } else {
        UseMethod("npindex", NULL)
      }
    } else {
      UseMethod("npindex", NULL)
    }
  }

npindex.formula <-
    function(bws, data = NULL, newdata = NULL, y.eval = NULL,
             se = TRUE, ..., se.type = c("asymptotic", "bootstrap")){
    # The generic already checked the assertion. With no replacement data,
    # use the saved model frame just as an unadorned bandwidth refit does.
    if (inherits(bws, "formula")) {
      supplied <- match(".np_index_explicit_bws", ...names(), nomatch = 0L)
      if (supplied && inherits(...elt(supplied), "sibandwidth") && is.null(data))
        bws <- ...elt(supplied)
    }
    if (!inherits(bws, "formula"))
      .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npindex", data = data, newdata = newdata)


        if (!is.null(y.eval)) y.eval <- npValidateScalarLogical(y.eval, "y.eval")
        raw.formula <- inherits(bws, "formula")
        dots <- if (raw.formula)
          .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment())
        else .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
        # Preserve an explicit evaluation policy before training-response
        # replacement consumes its control arguments. Retained training and
        # native evaluation routes keep their existing separate owners.
        has.eval <- !is.null(newdata) && !("exdat" %in% names(dots))
        eval.na.action <- if (has.eval && "na.action" %in% names(dots))
          dots["na.action"] else NULL
        npRejectLegacyBooleanErrors(dots, "npindex")
        se <- npValidateScalarLogical(se, "se")
        se.type <- match.arg(se.type)

        mc <- match.call(expand.dots = FALSE)
        tt <- if (inherits(bws, "formula")) terms(bws, data = data) else terms(bws)
        tmf <- if (!is.null(bws$call)) {
          m <- match(c("formula", "data", "subset", "na.action"),
                     names(bws$call), nomatch = 0)
          bws$call[c(1, m)]
        } else {
          frame.call <- match.call()
          m <- match(c("bws", "data", "subset", "na.action"),
                     names(frame.call), nomatch = 0)
          tmf <- frame.call[c(1, m)]
          if ("bws" %in% names(tmf))
            names(tmf)[names(tmf) == "bws"] <- "formula"
          tmf
        }
        tmf[[1]] <- as.name("model.frame")
        tmf[["formula"]] <- tt
        if (!missing(data) && !is.null(data))
          tmf[["data"]] <- data
        mf.args <- as.list(tmf)[-1L]
        if (raw.formula && "subset" %in% names(mf.args))
          mf.args$.np.subset <- .np_formula_subset_inputs(
            data, mf.args[["subset"]], parent.frame(), resolve.only = TRUE)
        if (inherits(bws, "sibandwidth") &&
            is.null(bws[[".np.formula.training", exact = TRUE]]) &&
            (missing(data) || is.null(data)) &&
            all(c("xdat", "ydat") %in% names(bws[["call"]])) &&
            !("tydat" %in% names(dots))) {
          # Historical formula fits without a retained frame may store only
          # prepared native inputs. New snapshots use the canonical frame
          # owner below so their omission map survives without re-evaluation.
          txdat <- toFrame(.np_eval_bws_call_arg(bws, "xdat"))
          tydat <- .np_eval_bws_call_arg(bws, "ydat")
          response.name <- bws[["ynames"]]
          umf <- tmf <- NULL
          attr(tt, "predvars") <- .np_formula_unwrap_prediction(tt)$prediction
        } else {
          umf <- tmf <- .np_bws_formula_model_frame(bws, mf.args,
            data.override = !missing(data) && !is.null(data), overrides = dots)
          if ("tydat" %in% names(dots)) {
            umf <- tmf <- .np_formula_replace_response(tmf, bws, dots[["tydat"]],
                                                       dots, data.override = !is.null(data))
            dots$tydat <- NULL
            dots$na.action <- NULL
          }
          tt <- attr(tmf, "terms")
          if (!raw.formula) bws <- .np_bws_retain_fit_frame(bws, tmf)
          response.name <- attr(tmf, "names")[attr(attr(tmf, "terms"), "response")]
          tydat <- model.response(tmf)
          txdat <- .np_index_formula_xdat(tmf)
        }
        if (has.eval) {
          # Outcomes are optional scoring data, not part of the prediction frame.
          response <- if (!identical(y.eval, FALSE) && !("eydat" %in% names(dots)))
            .np_diagnostics_optional(
              .np_diagnostics_response(newdata, tt = tt, required = isTRUE(y.eval)),
              required = isTRUE(y.eval)) else NULL
          eval.tt <- delete.response(tt)
          npValidateNewdataFormula(newdata, eval.tt, include.response = FALSE)
          umf <- if (is.null(eval.na.action))
            .np_diagnostics_model_frame(eval.tt, newdata) else
            .np_diagnostics_model_frame(eval.tt, newdata,
                                        na.action = eval.na.action[[1L]])
          emf <- umf
          if ("eydat" %in% names(dots))
            dots$eydat <- .np_diagnostics_align_response(dots$eydat, emf)
          if (!is.null(response))
            response <- .np_diagnostics_optional(
              .np_diagnostics_align_response(response, emf), required = isTRUE(y.eval))
          exdat <- emf[, .np_formula_term_names(attr(attr(emf, "terms"), "term.labels")), drop = FALSE]
        }

        si.bws <- if (!is.null(dots$.np_index_explicit_bws)) {
            out <- dots$.np_index_explicit_bws
            dots$.np_index_explicit_bws <- NULL
            out
        } else if (!is.null(dots[["bws", exact = TRUE]])) {
            out <- dots[["bws", exact = TRUE]]
            dots[["bws"]] <- NULL
            out
        } else {
            bws
        }

        if (inherits(si.bws, "sibandwidth")) txdat <- .np_index_role_wire(txdat)
        si.args <- list(txdat = txdat, tydat = tydat, y.eval = y.eval)
        if (has.eval) {
          response <- .np_index_diagnostics_response(response,
            method = if (inherits(si.bws, "sibandwidth")) si.bws$method else
              if (!is.null(dots$method)) dots$method else "ichimura",
            required = isTRUE(y.eval),
            training.info = if (inherits(si.bws, "sibandwidth")) si.bws$ydati
              else untangle(data.frame(tydat)))
          si.args$exdat <- exdat
          if (!is.null(response))
            si.args$eydat <- response
        }
        # Raw formula variables above are already prepared. Do not apply the
        # formula again through the explicit-native formula reentry interface.
        if (!inherits(si.bws, "formula"))
          si.args$bws <- si.bws
        # The raw formula owner has already applied the training NA policy
        # and retained the evaluation policy above. Native constructors must
        # not receive this consumed formula-only argument a second time.
        dots$na.action <- NULL
        ev <- do.call(npindex, c(si.args, list(se = se, se.type = se.type), .np_formula_options(dots, "npindex.formula")))
        ev$call <- .np_public_replay_call(mc, "npindex")
        environment(ev$call) <- .np_call_owner_environment(
          parent.frame(), replacement = environment(tt))

        if (length(response.name) == 1L && !is.na(response.name) && nzchar(response.name)) {
            ev$ynames <- response.name
            if (!is.null(ev$bws))
                ev$bws <- updateBwNameMetadata(list(ynames = response.name), ev$bws)
        }
        if (!is.null(ev$bws) && inherits(bws, "formula")) {
            # Preserve the existing materialized native call fields used by
            # explicit plotting/replay consumers, and add formula provenance.
            ev$bws$call["formula"] <- list(mc[["bws"]])
            if ("data" %in% names(mc)) ev$bws$call["data"] <- list(mc[["data"]])
            ev$bws$formula <- bws
            ev$bws$terms <- attr(tmf, "terms")
            ev$bws <- .np_bws_retain_fit_frame(ev$bws, tmf)
        }

        # A pass/NULL/custom policy can leave predictor NAs for the native
        # owner to remove. Reconcile those rows in the original formula frame
        # before deriving the public map; preserve omit versus exclude policy.
        if (has.eval && length(ev[["eval.rows.omit", exact = TRUE]]))
            umf <- .np_formula_complete_training_frame(umf)
        ev$omit <- .np_formula_output_action(ev, umf, has.eval)
        ev$rows.omit <- as.vector(ev$omit)
        ev$nobs.omit <- length(ev$rows.omit)

        ev$mean <- napredict(ev$omit, ev$mean)
        ev$merr <- napredict(ev$omit, ev$merr)

        if(ev$gradients){
            ev$grad <- napredict(ev$omit, ev$grad)
            ev$gerr <- napredict(ev$omit, ev$gerr)
        }

        if(ev$residuals){
            # Residuals always belong to training rows, not the evaluation grid.
            ev$resid <- naresid(attr(tmf, "na.action"), ev$resid)
        }    
        return(ev)
    }

npindex.call <-
  function(bws, ...) {
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npindex", native = TRUE)

  .np_reject_native_data(substitute(list(...))[-1L])

    do.call(npindex, .np_retained_training_args(
      bws, c(txdat = "xdat", tydat = "ydat"), .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE), npindex.sibandwidth))
  }

.np_index_kernel <- function(bws) {
  .np_semihat_kernel_choice(bws[["ckertype", exact = TRUE]],
    c("gaussian", "epanechnikov", "uniform"), "single-index preparation")
}

.np_index_kernel_args <- function(bws) {
  args <- list(
    bwtype = bws$type,
    ckertype = .np_index_kernel(bws),
    ckerorder = bws$ckerorder
  )
  if (!is.null(bws$ckerbound))
    args$ckerbound <- bws$ckerbound
  if (identical(bws$ckerbound, "fixed")) {
    args$ckerlb <- bws$ckerlb
    args$ckerub <- bws$ckerub
  }
  args
}

.np_index_ks_prediction <- function(prob) {
  pred <- as.integer(round(as.double(prob)))
  pmax(0L, pmin(1L, pred))
}

.np_index_ks_confusion_matrix <- function(actual, pred) {
  table(
    factor(as.integer(actual), levels = 0:1),
    factor(pred, levels = 0:1),
    dnn = c("Actual", "Predicted")
  )
}

.np_index_regression_bw_state <- function(index.df, ydat, bws) {
  bws[["ckertype"]] <- .np_index_kernel(bws)
  .np_semihat_make_regbw_state(
    source = bws,
    xdat = index.df,
    ydat = ydat,
    bw = bws$bw
  )
}

.np_index_formula_reentry_xdat <- function(mf) {
  .np_index_formula_xdat(mf)
}

.np_index_formula_reentry_rhs_terms <- function(formula, xdat) {
  .np_formula_validate_terms(delete.response(terms(formula, data = toFrame(xdat))))
}

.np_index_formula_reentry_response_name <- function(formula) {
  response.vars <- all.vars(formula[[2L]])
  if (length(response.vars) != 1L)
    stop("direct formula 'bws' with explicit 'txdat'/'tydat' requires a single response variable",
         call. = FALSE)
  response.vars
}

.np_index_formula_reentry_model_frame <- function(formula, txdat, tydat, call, caller_env) {
  data <- toFrame(txdat)
  if (is.data.frame(tydat) && ncol(tydat) == 1L)
    tydat <- tydat[[1L]]
  data[[.np_index_formula_reentry_response_name(formula)]] <- tydat
  data[[".np_index_formula_reentry_response"]] <- tydat

  rhs.formula <- formula(.np_index_formula_reentry_rhs_terms(formula, txdat))
  mf.formula <- as.formula(
    as.call(list(as.name("~"),
                 as.name(".np_index_formula_reentry_response"),
                 rhs.formula[[2L]])),
    env = environment(formula)
  )

  mf.call <- as.call(list(quote(stats::model.frame),
                          formula = mf.formula,
                          data = as.name(".np_index_formula_reentry_data")))
  call.names <- names(call)
  for (arg in c("subset", "na.action")) {
    pos <- match(arg, call.names, nomatch = 0L)
    if (pos > 0L)
      mf.call[[arg]] <- call[[pos]]
  }

  eval.env <- new.env(parent = caller_env)
  eval.env$.np_index_formula_reentry_data <- data
  eval(mf.call, envir = eval.env)
}

.np_index_formula_reentry_eval_xdat <- function(formula, xdat, caller_env) {
  tt <- .np_index_formula_reentry_rhs_terms(formula, xdat)
  mf.call <- as.call(list(quote(stats::model.frame),
                          formula = tt,
                          data = as.name(".np_index_formula_reentry_data")))
  eval.env <- new.env(parent = caller_env)
  eval.env$.np_index_formula_reentry_data <- toFrame(xdat)
  mf <- eval(mf.call, envir = eval.env)
  .np_index_formula_reentry_xdat(mf)
}

npindex.default <- function(bws, txdat, tydat, nomad = FALSE,
                            se = TRUE, ..., se.type = c("asymptotic", "bootstrap")){
  .npRmpi_require_active_slave_pool(where = "npindex()")
  if (.npRmpi_master_local_entry_needed()) {
    .np.local.entry <- new.env(parent=emptyenv())
    on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
    .npRmpi_local_entry_begin(.np.local.entry)
  }
  sc <- .np_formula_default_call(sys.call(), sys.function(), parent.frame())
  sc.names <- names(sc)

  no.bws <- missing(bws)
  no.txdat <- missing(txdat)
  no.tydat <- missing(tydat)
  explicit.sibandwidth <- (!no.bws) && inherits(bws, "sibandwidth")
  bws.formula <- (!no.bws) && inherits(bws, "formula")
  bws.call <- (!no.bws) && is.call(bws)
  nomad <- npValidateNomadControl(nomad, "nomad")
  dots <- if (bws.formula)
    .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment())
  else .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
  npRejectLegacyBooleanErrors(dots, "npindex")
  se <- npValidateScalarLogical(se, "se")
  se.type <- match.arg(se.type)
  degree.select.value <- if (npNomadControlRequested(nomad)) {
    "coordinate"
  } else if ("degree.select" %in% names(dots)) {
    match.arg(dots$degree.select, c("manual", "coordinate", "exhaustive"))
  } else {
    "manual"
  }
  if (.npRmpi_autodispatch_active() &&
      (missing(bws) || "bws" %in% names(sc)) &&
      !bws.formula &&
      !bws.call &&
      (explicit.sibandwidth || identical(degree.select.value, "manual"))) {
    dispatch.call <- .np_omit_missing_na_call(match.call(), environment())
    if (explicit.sibandwidth && isTRUE(.np_progress_enabled(domain = "bandwidth")))
      dispatch.call$.np_lc_fixed_progress_route <- TRUE
    if (!explicit.sibandwidth && !no.txdat && !no.tydat) {
      if ("data" %in% sc.names) {
        input.call <- sys.call()
        input.caller <- parent.frame()
        return(.np_index_dispatch(dispatch.call,
          { .np_data_argument_preflight(substitute(txdat), "txdat", input.call, input.caller, value = txdat); txdat },
          { .np_data_argument_preflight(substitute(tydat), "tydat", input.call, input.caller, value = tydat); tydat },
          parent.frame(), owner.name = "npindex.default", data.names = c("txdat", "tydat")))
      }
      return(.np_index_dispatch(dispatch.call, txdat, tydat, parent.frame(),
        owner.name = "npindex.default", data.names = c("txdat", "tydat")))
    }
    return(.npRmpi_autodispatch_call(dispatch.call, parent.frame(), owner.name = "npindex.default"))
  }

  if (!explicit.sibandwidth && (bws.formula || bws.call) && !no.txdat && !no.tydat) {
    txdat <- toFrame(txdat)
    if (bws.formula) {
      mf <- .np_index_formula_reentry_model_frame(
        formula = bws,
        txdat = txdat,
        tydat = tydat,
        call = sc,
        caller_env = parent.frame()
      )
      txdat <- .np_index_formula_reentry_xdat(mf)
      tydat <- model.response(mf)
    }

    bw.dots <- dots
    bw.dots$.np_fit_progress_handoff <- NULL
    if (bws.formula)
      bw.dots[c("subset", "na.action")] <- NULL
    if (bws.formula)
      bw.dots <- .np_formula_options(bw.dots, "npindex.default")
    bw.args <- c(list(xdat = txdat, ydat = tydat, nomad = nomad), bw.dots)
    tbw <- do.call(
      npindexbw,
      .np_public_dots_filter_args(bw.args, "npindexbw")
    )

    fit.args <- list(bws = tbw, txdat = txdat, tydat = tydat)
    fit.dots <- dots
    fit.dots$.np_fit_progress_handoff <- TRUE
    if (bws.formula) {
      fit.dots[c("subset", "na.action")] <- NULL
      if (!is.null(fit.dots$exdat))
        fit.dots$exdat <- .np_index_formula_reentry_eval_xdat(
          formula = bws,
          xdat = fit.dots$exdat,
          caller_env = parent.frame()
        )
    }
    if (bws.formula)
      fit.dots <- .np_formula_options(fit.dots, "npindex.default")
    return(do.call(npindex, c(fit.args, list(se = se, se.type = se.type), fit.dots)))
  }

  ## here we check to see if the function was called with tdat =
  ## if it was, we need to catch that and map it to dat =
  ## otherwise the call is passed unadulterated to npudensbw

  bws.named <- any(sc.names == "bws")
  txdat.named <- any(sc.names == "txdat")
  tydat.named <- any(sc.names == "tydat")

  has.explicit.bws <- (!no.bws) && isa(bws, "sibandwidth")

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

  sc.bw <- sc
  
  sc.bw[[1]] <- quote(npindexbw)
  sc.bw$se <- NULL
  sc.bw$se.type <- NULL

  if (bws.formula) {
    ib <- match("bws", names(sc.bw), nomatch = 0L)
    if (ib > 0L)
      names(sc.bw)[ib] <- "formula"
    drop.xy <- names(sc.bw) %in% c("txdat", "tydat")
    if (any(drop.xy))
      sc.bw <- sc.bw[!drop.xy]
  }

  if(bws.named && !bws.formula){
    sc.bw$bandwidth.compute <- FALSE
  }

  ostxy <- c('txdat','tydat')
  nstxy <- c('xdat','ydat')
  
  m.txy <- match(ostxy, names(sc.bw), nomatch = 0)

  if(!bws.formula && any(m.txy > 0)) {
    names(sc.bw)[m.txy] <- nstxy[m.txy > 0]
  }
  sc.bw <- .np_public_dots_filter_call(sc.bw, "npindexbw")
    
  use.outer.bandwidth.progress <- !.np_bw_call_uses_nomad_degree_search(
    sc.bw,
    caller_env = parent.frame()
  )

  tbw <- if (!has.explicit.bws) {
    if (use.outer.bandwidth.progress) {
      .np_progress_select_bandwidth_enhanced(
        "Selecting single-index bandwidth",
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(dots[["formula", exact = TRUE]], bws, txdat))
      )
    } else {
        .np_eval_bw_call(sc.bw, caller_env = parent.frame(),
                        native.map = c(bws = "bws", xdat = "txdat", ydat = "tydat"), native.frame = environment(),
                         formula.value = .np_formula_value(dots[["formula", exact = TRUE]], bws, txdat))
    }
  } else {
    bws
  }

  call.args <- list(bws = tbw)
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
  if (no.bws || bws.formula || bws.call)
    call.args$.np_fit_progress_handoff <- TRUE
  if (!is.null(tbw[["formula", exact = TRUE]]))
    dots <- .np_formula_options(dots, "npindex.default")
  do.call(npindex, c(call.args, list(se = se, se.type = se.type), dots))
}

.npindex_local_regression_fit <- function(source,
                                          idx.train,
                                          ydat,
                                          idx.eval = NULL,
                                          gradients = FALSE,
                                          gradient.order = 1L, allow.empty.rows = FALSE) {
  source[["ckertype"]] <- .np_index_kernel(source)
  rbw <- .np_semihat_make_regbw_state(
    source = source,
    xdat = idx.train,
    ydat = ydat,
    bw = source$bw
  )

  direct.args <- list(
    bws = rbw,
    txdat = idx.train,
    tydat = ydat,
    exdat = idx.eval,
    gradients = gradients,
    gradient.order = gradient.order,
    allow.empty.rows = allow.empty.rows
  )

  if (isTRUE(gradients) && identical(source$type, "generalized_nn")) {
    return(.npRmpi_with_local_regression(do.call(.np_regression_direct, direct.args)))
  }

  do.call(.np_regression_direct, direct.args)
}

.npindex_spmd_active <- function(comm = 1L) {
  if (!isTRUE(.npRmpi_autodispatch_called_from_bcast()))
    return(FALSE)
  size <- tryCatch(as.integer(mpi.comm.size(comm)), error = function(e) NA_integer_)
  !is.na(size) && size >= 2L
}

.npindex_spmd_row_task <- function(neval, comm = 1L) {
  neval <- as.integer(neval)
  if (is.na(neval) || neval < 1L)
    return(list(active = FALSE, rank = 0L, size = 1L, rows = integer(0L)))

  if (!.npindex_spmd_active(comm = comm))
    return(list(active = FALSE, rank = 0L, size = 1L,
                rows = as.integer(seq_len(neval))))

  rank <- tryCatch(as.integer(mpi.comm.rank(comm)), error = function(e) NA_integer_)
  size <- tryCatch(as.integer(mpi.comm.size(comm)), error = function(e) NA_integer_)
  if (is.na(rank) || is.na(size) || size < 2L || rank < 0L)
    return(list(active = FALSE, rank = 0L, size = 1L,
                rows = as.integer(seq_len(neval))))

  base <- neval %/% size
  extra <- neval %% size
  bsz <- base + if (rank < extra) 1L else 0L
  start <- rank * base + min(rank, extra) + 1L
  rows <- if (bsz > 0L) seq.int(start, length.out = bsz) else integer(0L)
  list(active = TRUE, rank = rank, size = size, rows = as.integer(rows))
}

.npindex_as_chunk_matrix <- function(x, nrow.out, ncol.out, what) {
  nrow.out <- as.integer(nrow.out)
  ncol.out <- as.integer(ncol.out)
  if (nrow.out == 0L)
    return(matrix(numeric(0L), nrow = 0L, ncol = ncol.out))
  if (!is.matrix(x))
    x <- matrix(as.numeric(x), nrow = nrow.out, ncol = ncol.out)
  if (!identical(dim(x), c(nrow.out, ncol.out))) {
    if (length(x) != nrow.out * ncol.out)
      stop(sprintf("%s returned a malformed chunk", what), call. = FALSE)
    x <- matrix(as.numeric(x), nrow = nrow.out, ncol = ncol.out)
  }
  x
}

.npindex_spmd_collect_matrix <- function(local,
                                         rows,
                                         neval,
                                         ncol.out,
                                         what,
                                         comm = 1L) {
  neval <- as.integer(neval)
  ncol.out <- as.integer(ncol.out)
  rows <- as.integer(rows)
  if (!.npindex_spmd_active(comm = comm))
    return(local)

  rank <- tryCatch(as.integer(mpi.comm.rank(comm)), error = function(e) NA_integer_)
  payload <- list(list(rank = rank, rows = rows, value = local))
  gathered <- mpi.allgather.Robj(payload, comm = comm)

  out <- matrix(NA_real_, nrow = neval, ncol = ncol.out)
  seen <- integer(neval)
  empty.rows <- NULL
  if (!is.list(gathered) || !length(gathered))
    stop(sprintf("%s failed to gather worker chunks", what), call. = FALSE)
  for (wrapped in gathered) {
    part <- if (is.list(wrapped) && length(wrapped) == 1L &&
                is.list(wrapped[[1L]]) && !is.null(wrapped[[1L]]$rows)) {
      wrapped[[1L]]
    } else {
      wrapped
    }
    if (!is.list(part) || is.null(part$rows) || is.null(part$value))
      stop(sprintf("%s gathered a malformed worker payload", what), call. = FALSE)
    if (inherits(part$value, "npRmpi_local_failure"))
      .npRmpi_raise_completed_failure(part$value)
    part.rows <- as.integer(part$rows)
    if (length(part.rows)) {
      if (any(is.na(part.rows)) || any(part.rows < 1L) || any(part.rows > neval))
        stop(sprintf("%s gathered out-of-range row ownership", what), call. = FALSE)
      part.value <- .npindex_as_chunk_matrix(
        part$value,
        length(part.rows),
        ncol.out,
        what
      )
      flags <- attr(part.value, ".np.empty.rows", exact = TRUE)
      if(!is.null(flags)) {
        if(length(flags) != length(part.rows))
          stop("invalid index external-row metadata length", call. = FALSE)
        if(is.null(empty.rows)) empty.rows <- integer(neval)
        empty.rows[part.rows] <- flags
      }
      out[part.rows, ] <- part.value
      seen[part.rows] <- seen[part.rows] + 1L
    }
  }
  if (any(seen != 1L))
    stop(sprintf("%s row ownership was incomplete or duplicated", what), call. = FALSE)
  if(!is.null(empty.rows)) attr(out, ".np.empty.rows") <- empty.rows
  out
}

.npindex_spmd_eval_rows <- function(neval,
                                    ncol.out,
                                    worker,
                                    what,
                                    comm = 1L) {
  task <- .npindex_spmd_row_task(neval = neval, comm = comm)
  rows <- task$rows
  evaluate <- function() {
    .npindex_as_chunk_matrix(worker(rows), length(rows), ncol.out, what)
  }
  # These workers own local numerical work, with no nested MPI collectives.
  # Carry a cooperative failure in the already-scheduled result gather rather
  # than letting one rank leave peers waiting for its chunk. Successful wire
  # payloads and row ownership are unchanged.
  local <- if (isTRUE(task$active)) {
    .npRmpi_capture_local_work(evaluate())
  } else {
    evaluate()
  }
  .npindex_spmd_collect_matrix(
    local = local,
    rows = rows,
    neval = neval,
    ncol.out = ncol.out,
    what = what,
    comm = comm
  )
}

npindex.sibandwidth <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat = stop("training data 'tydat' missing"),
           exdat,
           eydat,
           B = 399,
           se = TRUE,
           gradients = FALSE,
           residuals = FALSE, ..., se.type = c("asymptotic", "bootstrap"),
           y.eval = NULL) {
    .np_reject_fit_subset(substitute(list(...))[-1L])
    .np_fit_na_preflight(bws, substitute(list(...))[-1L], environment(), "npindex", native = TRUE)

  .np_reject_native_data(substitute(list(...))[-1L])


    if (!is.null(y.eval)) y.eval <- npValidateScalarLogical(y.eval, "y.eval")
    fit.start <- proc.time()[3]
    se.type <- match.arg(se.type)
    asymptotic.se <- isTRUE(se) && identical(se.type, "asymptotic")
    bootstrap.se <- isTRUE(se) && identical(se.type, "bootstrap")
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    npRejectLegacyBooleanErrors(dots, "npindex")
    npRejectLegacyBootstrapCount(names(dots), "npindex")
    fit.progress.handoff <- isTRUE(dots$.np_fit_progress_handoff)
    lc.fixed.progress.intent <- isTRUE(dots$.np_lc_fixed_progress_route)
    dots$.np_lc_fixed_progress_route <- NULL
    fit.progress.allow <- isTRUE(.np_progress_enabled(domain = "bandwidth"))
    gradients <- npValidateScalarLogical(gradients, "gradients")
    residuals <- npValidateScalarLogical(residuals, "residuals")
    se <- npValidateScalarLogical(se, "se")
    if (!is.numeric(B) || length(B) != 1L || is.na(B) ||
        !is.finite(B) || B < 1 || B != floor(B))
      stop("'B' must be a positive integer")
    B <- as.integer(B)
    .npRmpi_require_active_slave_pool(where = "npindex()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    spec <- .npindex_resolve_spec(bws, where = "npindex")
    native.newdata <- dots[["newdata", exact = TRUE]]
    if (missing(exdat) && !is.null(native.newdata)) {
      native.eval <- .np_native_newdata_parts(
        native.newdata, list(exdat = .np_index_predictor_names(bws)), "npindex")
      exdat <- native.eval$exdat
      if (missing(eydat) && !identical(y.eval, FALSE)) {
        response <- .np_diagnostics_optional(
          .np_diagnostics_response(native.newdata, ynames = bws$ynames,
                                   required = isTRUE(y.eval)), required = isTRUE(y.eval))
        response <- .np_index_diagnostics_response(response, bws$method,
          required = isTRUE(y.eval), training.info = bws$ydati)
        if (!is.null(response)) eydat <- response
      }
    }

    design <- bws[["index.design", exact = TRUE]]
    no.ex = missing(exdat)
    no.ey = missing(eydat)
    if (!no.ey)
      eydat <- .np_index_diagnostics_response(eydat, bws$method,
        required = TRUE, training.info = bws$ydati)
    if (!no.ex && no.ey && isTRUE(y.eval))
      stop("'y.eval = TRUE' requires evaluation outcomes in 'newdata' or 'eydat'",
           call. = FALSE)

    txdat <- toFrame(txdat)
    if (!(is.vector(tydat) || is.factor(tydat)))
      stop("'tydat' must be a vector or a factor")
    .np_require_paired_rows(txdat, tydat, "txdat", "tydat")
    if (bws$method == "kleinspady") {
      .npindex_check_binary_response(tydat, "npindex() 'tydat'")
      if (!no.ey)
        .npindex_check_binary_response(eydat, "npindex() 'eydat'")
    } else {
      .np_require_numeric_response(tydat, "npindex", "tydat")
    }
    bws <- .np_bws_retain_native_training(bws, xdat = txdat, ydat = tydat)
    if (!no.ex)
      exdat <- toFrame(exdat)

    use.local.exact.exec <- .npRmpi_autodispatch_active() &&
      !isTRUE(.npRmpi_autodispatch_called_from_bcast()) &&
      identical(spec$regtype.engine, "lc") &&
      !identical(bws$type, "fixed") &&
      !isTRUE(gradients) &&
      !isTRUE(se) &&
      !isTRUE(residuals) &&
      missing(eydat)
    .npRmpi_guard_no_auto_object_in_manual_bcast(bws, where = "npindex()")
    if (use.local.exact.exec) {
      .npRmpi_bcast_cmd_expr(quote(invisible(NULL)), comm = 1L, caller.execute = FALSE)

      old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
      options(npRmpi.autodispatch.disable = TRUE)
      on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)

      local.args <- c(
        list(
          bws = .npRmpi_autodispatch_untag(bws),
          txdat = txdat,
          tydat = tydat,
          B = B,
          se = se,
          se.type = se.type,
          gradients = gradients,
          residuals = residuals,
          y.eval = y.eval
        ),
        if (!missing(exdat)) list(exdat = exdat) else NULL,
        dots
      )
      result <- do.call(npindex, local.args)
      result <- .npRmpi_autodispatch_tag_result(result, mode = "auto")
      result <- .npRmpi_restore_nomad_fit_bws_metadata(result, bws)
      result$bws <- .np_index_bandwidth_terms_restore(
        result$bws, bws[["index.design", exact = TRUE]][["terms", exact = TRUE]])
      return(result)
    }
    if (.npRmpi_autodispatch_active() &&
        !(isTRUE(gradients) && identical(bws$type, "generalized_nn"))) {
      dispatch.call <- .np_omit_missing_na_call(match.call(), environment())
      if (identical(bws$method, "ichimura") &&
          identical(spec$regtype.engine, "lc") &&
          identical(bws$type, "fixed") &&
          !gradients &&
          !se &&
          !residuals &&
          (no.ex || (!no.ex && no.ey)) &&
          (fit.progress.allow || fit.progress.handoff)) {
        dispatch.call$.np_lc_fixed_progress_route <- TRUE
      }
      dispatch.call$.np.defer.empty.rows <- TRUE
      result <- .npRmpi_autodispatch_call(dispatch.call, parent.frame(), owner.name = "npindex.sibandwidth")
      result <- .npRmpi_restore_nomad_fit_bws_metadata(result, bws)
      result$bws <- .np_index_bandwidth_terms_restore(
        result$bws, bws[["index.design", exact = TRUE]][["terms", exact = TRUE]])
      return(.npreg_finish_empty_rows(result,
        defer = isTRUE(dots[[".np.defer.empty.rows", exact = TRUE]]), owner = "npindex"))
    }

    # Retention and MPI reentry must see the caller's original response type
    # and names. Arithmetic conversion before dispatch would make a worker
    # rebuild an unchanged integer-response formula frame as a replacement.
    tydat <- if (is.factor(tydat)) {
      if (any(bws$ydati$iord | bws$ydati$iuno))
        .np_plreg_numeric_response(tydat, bws$ydati)
      else
        as.numeric(levels(tydat))[as.integer(tydat)]
    } else as.double(tydat)

    fit.activity <- .np_progress_activity_begin(
      label = "Fitting single-index model", detail = "fitted values")
    on.exit(.np_progress_activity_end(fit.activity), add = TRUE)

    ## if no.ex then if !no.ey then ey and tx must match, to get
    ## oos errors alternatively if no.ey you get is errors if
    ## !no.ex then if !no.ey then ey and ex must match, to get
    ## oos errors alternatively if no.ey you get NO errors since we
    ## don't evaluate on the training data

    if (!no.ex){
      if (is.null(design) && ! txdat %~% exdat )
        stop("'txdat' and 'exdat' are not similar data frames!")

      if (!no.ey){
        if (dim(exdat)[1] != length(eydat))
          stop("number of evaluation data 'exdat' and dependent data 'eydat' do not match")
      }

    } else if(!no.ey) {
      if (dim(txdat)[1] != length(eydat))
        stop("number of training data 'txdat' and dependent data 'eydat' do not match")
    }

    ## catch and destroy NA's
    keep.rows <- rep_len(TRUE, nrow(txdat))
    rows.omit <- attr(na.omit(data.frame(txdat,tydat)), "na.action")
    if (length(rows.omit) > 0L)
      keep.rows[as.integer(rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Training data has no rows without NAs")

    txdat <- .np_data_rows(txdat, keep.rows)
    tydat <- .np_data_rows(tydat, keep.rows, frame = FALSE)
    if (no.ex && !no.ey)
      eydat <- .np_data_rows(eydat, keep.rows, frame = FALSE)

    if (!no.ex){
      keep.eval <- rep_len(TRUE, nrow(exdat))
      eval.df <- data.frame(exdat)
      rows.omit <- attr(na.omit(eval.df), "na.action")
      if (length(rows.omit) > 0L)
        keep.eval[as.integer(rows.omit)] <- FALSE

      if (!any(keep.eval))
        stop("Evaluation data has no rows without NAs")

      exdat <- .np_data_rows(exdat, keep.eval)
      if (!no.ey)
        eydat <- .np_data_rows(eydat, keep.eval, frame = FALSE)
    }

    ## Convert eydat to numeric, from a factor with levels from the y-data
    ## used during bandwidth selection.

    if (no.ey)
      eydat <- double()
    else {
      if (is.factor(eydat)){
        eydat <- .np_regression_response_levels(data.frame(eydat), bws$ydati)[,1]
        eydat <- (bws$ydati$all.dlev[[1]])[as.integer(eydat)]
      }
      else
        eydat <- as.double(eydat)
    }

    ## re-assign levels in training and evaluation data to ensure correct
    ## conversion to numeric type.

    if (is.null(design)) {
      txdat <- adjustLevels(txdat, bws$xdati)
      if (!no.ex)
        exdat <- adjustLevels(exdat, bws$xdati)
    }

    ## grab the evaluation data before it is converted to numeric
    if(no.ex)
      teval <- txdat
    else
      teval <- exdat

    ## put the unordered, ordered, and continuous data in their own objects
    ## data that is not a factor is continuous.

    if (!is.null(design)) {
      txdat <- .np_index_design_apply(design, txdat)
      if (!no.ex) exdat <- .np_index_design_apply(design, exdat)
    }
    txdat = toMatrix(txdat)

    if (!no.ex){
      exdat = toMatrix(exdat)
    }

    ## from this point on txdat and exdat have been recast as matrices

    ## First, create the scalar index (n x 1 vector)

    index <- txdat %*% bws$beta

    if(no.ex) {
      index.eval <- index
      exdat <- txdat
      if (no.ey) eydat <- tydat
    } else {
      index.eval <- exdat %*% bws$beta
    }
    index.df <- data.frame(index = as.vector(index))
    index.eval.df <- data.frame(index = as.vector(index.eval))

    regtype <- spec$regtype.engine
    lc.fixed.progress.route <- identical(bws$method, "ichimura") &&
      identical(regtype, "lc") &&
      identical(bws$type, "fixed") &&
      !gradients &&
      !se &&
      !residuals &&
      (no.ex || (!no.ex && no.ey)) &&
      (fit.progress.allow || fit.progress.handoff || lc.fixed.progress.intent)
    npreg.idx.args <- list(
      txdat = if (gradients) index.df else index,
      tydat = tydat,
      bws = bws$bw,
      regtype = regtype,
      warn.glp.gradient = FALSE
    )
    kernel.args <- .np_index_kernel_args(bws)
    npreg.idx.args <- c(npreg.idx.args, kernel.args)
    if (identical(regtype, "lp")) {
      npreg.idx.args$basis <- spec$basis.engine
      npreg.idx.args$degree <- spec$degree.engine
      npreg.idx.args$bernstein.basis <- spec$bernstein.basis.engine
    }
    npreg.idx.bw <- if (identical(regtype, "lp") || lc.fixed.progress.route) {
      .np_index_regression_bw_state(
        index.df = index.df,
        ydat = tydat,
        bws = bws
      )
    } else {
      NULL
    }
    empty.state <- new.env(hash = FALSE, parent = emptyenv())
    empty.state$rows <- NULL
    empty.state$bootstrap <- NULL
    record_empty_rows <- function(value, bootstrap = FALSE) {
      key <- if (bootstrap) "bootstrap" else "rows"
      empty.state[[key]] <- .npreg_merge_empty_rows(
        empty.state[[key]], attr(value, ".np.empty.rows", exact = TRUE))
      attr(value, ".np.empty.rows") <- NULL
      value
    }
    row_matrix <- function(value) {
      out <- matrix(as.numeric(value), ncol = 1L)
      flags <- attr(value, ".np.empty.rows", exact = TRUE)
      if (!is.null(flags)) attr(out, ".np.empty.rows") <- flags
      out
    }
    next_npreg_fit_args <- function(exdat = NULL, gradients = FALSE, se = FALSE,
                                    allow.empty.rows = FALSE, gradient.errors = NULL) {
      args <- if (identical(regtype, "lp") || lc.fixed.progress.route) {
        c(
          list(
            bws = npreg.idx.bw,
            txdat = index.df,
            tydat = tydat,
            gradients = gradients,
            warn.glp.gradient = FALSE
          ),
          if (!is.null(exdat)) list(exdat = exdat) else list()
        )
      } else {
        c(
          npreg.idx.args,
          list(gradients = gradients),
          if (!is.null(exdat)) list(exdat = exdat) else list()
        )
      }
      if (fit.progress.handoff) {
        args$.np_fit_progress_handoff <- TRUE
        fit.progress.handoff <<- FALSE
      }
      args$se <- se
      if (!is.null(gradient.errors))
        args[[".np.gradient.errors"]] <- gradient.errors
      args$.np.require.complete <- !isTRUE(allow.empty.rows)
      args$.np.defer.empty.rows <- TRUE
      args
    }

    run_npreg_fit <- function(args) {
      if(is.null(args[[".np.require.complete", exact = TRUE]]))
        args$.np.require.complete <- TRUE
      args$.np.defer.empty.rows <- TRUE
      fit.once <- function() .np_index_fit_rows(do.call(npreg, args),
        args$txdat, args$exdat, bws,
        allow.empty.rows = identical(args$.np.require.complete, FALSE))
      if (isTRUE(lc.fixed.progress.route) ||
          isTRUE(.npRmpi_autodispatch_called_from_bcast()) ||
          isTRUE(.npRmpi_autodispatch_in_context()))
        .npRmpi_with_local_regression(fit.once())
      else
        fit.once()
    }

    eval_fixed_lc_mean <- function(eval.df, label, allow.empty.rows = FALSE) {
      out <- .npindex_spmd_eval_rows(
        neval = nrow(eval.df),
        ncol.out = 1L,
        what = label,
        worker = function(rows) {
          if (!length(rows))
            return(matrix(numeric(0L), nrow = 0L, ncol = 1L))
          tww <- .npRmpi_with_local_regression(.np_retained_uniform_constructor(.np_index_kernel_sum,
            txdat = index.df,
            tydat = as.matrix(data.frame(tydat, 1)),
            weights = as.matrix(data.frame(tydat, 1)),
            exdat = eval.df[rows, , drop = FALSE],
            bws = bws$bw,
            bwtype = bws$type,
            ckertype = .np_index_kernel(bws),
            ckerorder = bws$ckerorder,
            ckerbound = bws$ckerbound,
            ckerlb = kernel.args$ckerlb,
            ckerub = kernel.args$ckerub
          ))$ksum
          row_matrix(.npRmpi_with_local_regression(.np_index_normalized_mean(
            tww, index.df, eval.df[rows, , drop = FALSE], bws,
            allow.empty.rows = allow.empty.rows)))
        }
      )
      out <- record_empty_rows(out)
      as.vector(out[, 1L])
    }

    eval_exact_mean <- function(eval.df, label, allow.empty.rows = FALSE) {
      out <- .npindex_spmd_eval_rows(
        neval = nrow(eval.df),
        ncol.out = 1L,
        what = label,
        worker = function(rows) {
          if (!length(rows))
            return(matrix(numeric(0L), nrow = 0L, ncol = 1L))
          val <- .npRmpi_with_local_regression(.np_indexhat_exact(
            bws = bws,
            idx.train = index.df,
            idx.eval = eval.df[rows, , drop = FALSE],
            y = tydat,
            output = "apply",
            s = 0L, allow.empty.rows = allow.empty.rows
          ))
          row_matrix(val)
        }
      )
      out <- record_empty_rows(out)
      as.vector(out[, 1L])
    }

    eval_npreg_scalar <- function(eval.df, gradients.flag, label, se.flag = FALSE,
                                    allow.empty.rows = FALSE,
                                    gradient.errors = se.flag && gradients.flag) {
      gradients.flag <- isTRUE(gradients.flag)
      ncol.base <- if (gradients.flag) 2L else 1L
      ncol.out <- ncol.base + as.integer(se.flag) + as.integer(gradient.errors)
      out <- .npindex_spmd_eval_rows(
        neval = nrow(eval.df),
        ncol.out = ncol.out,
        what = label,
        worker = function(rows) {
          if (!length(rows))
            return(matrix(numeric(0L), nrow = 0L, ncol = ncol.out))
          model <- run_npreg_fit(next_npreg_fit_args(
            exdat = eval.df[rows, , drop = FALSE],
            gradients = gradients.flag, se = se.flag, allow.empty.rows = allow.empty.rows,
            gradient.errors = gradient.errors
          ))
          values <- if (gradients.flag) {
            cbind(as.numeric(model$mean), as.numeric(as.matrix(model$grad)[, 1L]))
          } else {
            matrix(as.numeric(model$mean), ncol = 1L)
          }
          if (se.flag) {
            values <- cbind(values, as.numeric(model$merr))
            if (gradient.errors)
              values <- cbind(values, as.numeric(as.matrix(model$gerr)[, 1L]))
          }
          flags <- attr(model, ".np.empty.rows", exact = TRUE)
          if(!is.null(flags)) attr(values, ".np.empty.rows") <- flags
          values
        }
      )
      empty.state$rows <- .npreg_merge_empty_rows(empty.state$rows,
        attr(out, ".np.empty.rows", exact = TRUE))
      list(
        mean = as.vector(out[, 1L]),
        grad = if (gradients.flag) matrix(out[, 2L], ncol = 1L) else NULL,
        merr = if (se.flag) as.vector(out[, ncol.base + 1L]) else NULL,
        gerr = if (gradient.errors) matrix(out[, 4L], ncol = 1L) else NULL
      )
    }

    eval_index_gradient <- function(eval.df, label, allow.empty.rows = FALSE) {
      if (identical(bws$type, "generalized_nn")) {
        out <- .npindex_spmd_eval_rows(
          neval = nrow(eval.df),
          ncol.out = 2L,
          what = label,
          worker = function(rows) {
            if (!length(rows))
              return(matrix(numeric(0L), nrow = 0L, ncol = 2L))
            model <- .npindex_local_regression_fit(
              source = bws,
              idx.train = index.df,
              ydat = tydat,
              idx.eval = eval.df[rows, , drop = FALSE],
              gradients = TRUE,
              gradient.order = 1L, allow.empty.rows = allow.empty.rows
            )
            values <- cbind(as.numeric(model$mean), as.numeric(as.matrix(model$grad)[, 1L]))
            flags <- attr(model, ".np.empty.rows", exact = TRUE)
            if(!is.null(flags)) attr(values, ".np.empty.rows") <- flags
            values
          }
        )
        empty.state$rows <- .npreg_merge_empty_rows(empty.state$rows,
          attr(out, ".np.empty.rows", exact = TRUE))
        list(mean = as.vector(out[, 1L]), grad = matrix(out[, 2L], ncol = 1L))
      } else {
        eval_npreg_scalar(eval.df = eval.df, gradients.flag = TRUE, label = label, allow.empty.rows = allow.empty.rows)
      }
    }

    fast.largeh <- FALSE
    fast.largeh.eval.mean <- NULL
    fast.largeh.train.mean <- NULL
    if (identical(regtype, "lc") && !gradients && !se &&
        identical(bws$type, "fixed") && !lc.fixed.progress.route &&
        identical(bws$ckerbound, "none")) {
      gate.index <- if (no.ex) index else c(index, index.eval)
      fast.largeh <- .npindexbw_fast_eligible(
        h = as.double(bws$bw),
        bws = bws,
        eval.index = gate.index
      )
      if (fast.largeh) {
        fast.largeh.eval.mean <- {
          tww.fast <- .np_retained_uniform_constructor(.np_index_kernel_sum,
            txdat = as.matrix(txdat) %*% as.matrix(bws$beta),
            tydat = as.matrix(data.frame(tydat, 1)),
            weights = as.matrix(data.frame(tydat, 1)),
            exdat = matrix(index.eval[1L], nrow = 1L),
            bws = bws$bw,
            bwtype = bws$type,
            ckertype = .np_index_kernel(bws),
            ckerorder = bws$ckerorder,
            ckerbound = bws$ckerbound,
            ckerlb = kernel.args$ckerlb,
            ckerub = kernel.args$ckerub
          )$ksum
          as.double(.np_index_normalized_mean(
            tww.fast, index.df, index.eval.df[1L, , drop = FALSE], bws))
        }

        if (!no.ex && (no.ey || residuals)) {
          fast.largeh.train.mean <- {
            tww.fast <- .np_retained_uniform_constructor(.np_index_kernel_sum,
              txdat = as.matrix(txdat) %*% as.matrix(bws$beta),
              tydat = as.matrix(data.frame(tydat, 1)),
              weights = as.matrix(data.frame(tydat, 1)),
              exdat = matrix(index[1L], nrow = 1L),
              bws = bws$bw,
              bwtype = bws$type,
              ckertype = .np_index_kernel(bws),
              ckerorder = bws$ckerorder,
              ckerbound = bws$ckerbound,
              ckerlb = kernel.args$ckerlb,
              ckerub = kernel.args$ckerub
            )$ksum
            as.double(.np_index_normalized_mean(
              tww.fast, index.df, index.df[1L, , drop = FALSE], bws))
          }
        }
      }
    }

    ## Next, if no gradients are requested, use (faster) npksum

    if (asymptotic.se) {
      model <- eval_npreg_scalar(
        eval.df = index.eval.df,
        gradients.flag = gradients || (no.ex && ncol(txdat) > 1L),
        label = "npindex asymptotic evaluation", se.flag = TRUE, allow.empty.rows = !no.ex,
        gradient.errors = gradients
      )
      index.mean <- model$mean
      uncertainty <- .np_index_asymptotic_outputs(model, bws$beta, gradients)
      index.merr <- uncertainty$merr
      if (gradients) {
        index.grad <- as.matrix(model$grad) %*% t(as.vector(bws$beta))
        index.gerr <- uncertainty$gerr
      }
      if (no.ex) {
        index.tgrad <- model$grad
      } else if (ncol(txdat) > 1L || no.ey || residuals) {
        training <- eval_index_gradient(index.df, "npindex covariance training")
        index.tmean <- training$mean
        index.tgrad <- training$grad
      }
    } else if(gradients==FALSE) {
      if (identical(regtype, "lc") && !lc.fixed.progress.route) {
        if (fast.largeh) {
          index.mean <- rep.int(fast.largeh.eval.mean, length(index.eval))
        } else if (identical(bws$type, "fixed")) {
          index.mean <- eval_fixed_lc_mean(
            eval.df = index.eval.df,
            label = "npindex fixed LC evaluation mean", allow.empty.rows = !no.ex
          )
        } else {
          index.mean <- eval_exact_mean(
            eval.df = index.eval.df,
            label = "npindex exact evaluation mean", allow.empty.rows = !no.ex
          )
        }

        if (!no.ex && (no.ey || residuals)) {

          ## want to evaluate on training data for in sample se even
          ## if evaluation x's are different from training but no y's
          ## are specified

          if (fast.largeh) {
            index.tmean <- rep.int(fast.largeh.train.mean, length(tydat))
          } else if (identical(bws$type, "fixed")) {
            index.tmean <- eval_fixed_lc_mean(
              eval.df = index.df,
              label = "npindex fixed LC training mean"
            )
          } else {
            index.tmean <- eval_exact_mean(
              eval.df = index.df,
              label = "npindex exact training mean"
            )
          }

        }
      } else {
        model <- eval_npreg_scalar(
          eval.df = index.eval.df,
          gradients.flag = FALSE,
          label = "npindex scalar npreg evaluation mean", allow.empty.rows = !no.ex
        )
        index.mean <- model$mean

        if (!no.ex && (no.ey || residuals)) {
          model <- eval_npreg_scalar(
            eval.df = index.df,
            gradients.flag = FALSE,
            label = "npindex scalar npreg training mean"
          )
          index.tmean <- model$mean
        }

      }

    } else if(gradients==TRUE) {
      model <- eval_index_gradient(
        eval.df = index.eval.df,
        label = "npindex scalar gradient evaluation", allow.empty.rows = !no.ex
      )

      index.mean <- model$mean

      ## index.grad is a matrix, one column for each variable, each
      ## equal to its coefficient beta_i times the first derivative of
      ## the local-constant model

      index.grad <- as.matrix(model$grad)%*%t(as.vector(bws$beta))

      if (!no.ex) {

        ## Want to evaluate on training data for in sample se even
        ## if evaluation x's are different from training but no y's
        ## are specified. Also, needed for variance-covariance matrix
        ## (uses on ly the training data)

        model <- eval_index_gradient(
          eval.df = index.df,
          label = "npindex scalar gradient training"
        )

        index.tmean <- model$mean

        index.tgrad <- model$grad

      }

    }

    if (no.ex) {
      index.tmean <- index.mean
    }

    if (no.ex && gradients) {
      index.tgrad <- index.grad
    }

    ## 5/3/2010, jracine, added vcov methods... thanks to Juan Carlos
    ## Escanciano <jescanci@indiana.edu> for pushing me on this for
    ## the Klein and Spady estimator... use index.tmean, index.tgrad
    ## (training X). Coefficient inference needs the training derivative,
    ## independently of whether public gradients are requested.

    if (se && ncol(txdat) > 1L) {
      .np_progress_activity_step(fit.activity, detail = "coefficient covariance")
      if (!asymptotic.se && !gradients) {
        training <- eval_index_gradient(index.df, "npindex covariance training")
        covariance.mean <- training$mean
        covariance.grad <- as.matrix(training$grad)
      } else {
        covariance.mean <- index.tmean
        covariance.grad <- as.matrix(index.tgrad)
      }
    }
    if (se) {
      Bvcov <- matrix(0, ncol(txdat), ncol(txdat),
                      dimnames = list(bws$xnames, bws$xnames))
    }

    if (bws$method == "ichimura" && se && ncol(txdat) > 1L) {

      ## First row & column of covariance matrix `Bvcov' are zero due
      ## to identification condition that beta_1=1. Note the n n^{-1}
      ## n in V^{-1}\Sigma V^{-1} and the \sqrt{n} in the
      ## normalization of \hat\beta will cancel.

      ## Use the weight matrix so we can compute all expectations with
      ## only one call to npksum (the kernel arguments x\beta do not
      ## change, only the j for X_{ij} in E(X_{ij}|X_i'\beta)

      W <- txdat[,-1,drop=FALSE]
      covariance.kbw <- if (identical(bws$type, "generalized_nn"))
        .np_indexhat_kbw(bws = bws, idx.train = index.df) else bws$bw
      eval_ichimura_conditional_index <- function(eval.df, label) {
        n.w <- ncol(W)
        out <- .npindex_spmd_eval_rows(
          neval = nrow(eval.df),
          ncol.out = n.w + 1L,
          what = label,
          worker = function(rows) {
            if (!length(rows))
              return(matrix(numeric(0L), nrow = 0L, ncol = n.w + 1L))
            moments <- .npRmpi_with_local_regression(.np_retained_uniform_constructor(.np_index_kernel_moments,
              y = W,
              txdat = index.df,
              exdat = eval.df[rows, , drop = FALSE],
              .np.internal.eval.train.index = if (identical(bws$type, "generalized_nn")) as.integer(rows) else NULL,
              bws = covariance.kbw,
              bwtype = bws$type,
              ckertype = .np_index_kernel(bws),
              ckerorder = bws$ckerorder,
              ckerbound = bws$ckerbound,
              ckerlb = kernel.args$ckerlb,
              ckerub = kernel.args$ckerub
            ))
            cbind(t(moments$numerator), moments$denominator)
          }
        )
        list(
          tyindex = t(out[, seq_len(n.w), drop = FALSE]),
          tindex = as.numeric(out[, n.w + 1L])
        )
      }

      cond.index <- eval_ichimura_conditional_index(
        eval.df = index.df,
        label = "npindex Ichimura covariance conditional expectations"
      )
      tyindex <- cond.index$tyindex
      tindex <- cond.index$tindex

      ## Need to trap case where k-1=1... ksum will return a 1 D
      ## array, need a 1 x n matrix

      if(length(dim(tyindex))==1) tyindex <- matrix(tyindex,nrow=1,ncol=dim(tyindex))

      ## xmex = X_i-\hat E(X_i|X_i'\beta), dimension k\times n.

      xmex <- sapply(seq_along(tydat),function(i){W[i,]-tyindex[,i]/tindex[i]})

      ## Need to trap case where k-1=1..., sapply will return a
      ## vector, need a 1 x n matrix
      if(is.vector(xmex)) {
        xmex <- matrix(xmex,nrow=1,ncol=length(xmex))
      }

      dg.db.xmex <- sweep(xmex, 2L, covariance.grad[,1L], `*`)

      uhat <- tydat - covariance.mean

      Vinv <- .np_index_covariance_inverse(dg.db.xmex%*%t(dg.db.xmex))

      weighted.score <- sweep(dg.db.xmex, 2L, uhat, `*`)

      Sigma <- weighted.score%*%t(weighted.score)

      Bvcov[-1,-1] <- Vinv %*% Sigma %*% Vinv

      dimnames(Bvcov) <- list(bws$xnames,bws$xnames)

      ## Now export this in an S3 method...

    } else if (bws$method == "kleinspady" && se && ncol(txdat) > 1L) {

      ## We divide by P(1-P) so test for P=0 or 1...

      keep <- which(covariance.mean < 1 & covariance.mean > 0)
      # The unknown link absorbs the conditional covariate mean. Use the
      # centered semiparametric score, including for numeric-only designs.
      W <- txdat[, -1L, drop = FALSE]
      moments <- .np_retained_uniform_constructor(.np_index_kernel_moments,
        y = W, txdat = index.df, bws = bws$bw, bwtype = bws$type,
        ckertype = .np_index_kernel(bws), ckerorder = bws$ckerorder,
        ckerbound = bws$ckerbound, ckerlb = kernel.args$ckerlb,
        ckerub = kernel.args$ckerub)
      centered <- W - t(sweep(moments$numerator, 2L,
                              moments$denominator, `/`))
      dg.db <- centered * covariance.grad[, 1L]

      ## First row & column of covariance matrix are zero due to
      ## identification condition that beta_1=1. Note the n^{-1} in
      ## the E and the \sqrt{n} in the normalization of \hat\beta will
      ## cancel.

      score <- dg.db[keep, , drop = FALSE]
      Bvcov[-1,-1] <- .np_index_covariance_inverse(
        t(score) %*% (score / (covariance.mean[keep] * (1-covariance.mean[keep]))))

      ## Now export this in an S3 method...

    }

    if (gradients){
      boofun = function(data, indices){
        rindex <- index[indices]
        boot.args <- list(
          txdat = rindex,
          tydat = tydat[indices],
          exdat = index.eval,
          bws = bws$bw,
          bwtype = bws$type,
          ckertype = .np_index_kernel(bws),
          ckerorder = bws$ckerorder,
          ckerbound = bws$ckerbound,
          ckerlb = kernel.args$ckerlb,
          ckerub = kernel.args$ckerub,
          regtype = regtype,
          gradients = TRUE,
          warn.glp.gradient = FALSE,
          .np.require.complete = FALSE
        )
        if (identical(regtype, "lp")) {
          boot.args$basis <- spec$basis.engine
          boot.args$degree <- spec$degree.engine
          boot.args$bernstein.basis <- spec$bernstein.basis.engine
        }
        model <- record_empty_rows(run_npreg_fit(boot.args),
          bootstrap = TRUE)[c('mean','grad')]
        
        c(model$mean, model$grad, mean(model$grad))
      }

    } else {
      boofun = function(data, indices){
        rindex <- index[indices]
        if (identical(regtype, "lc")) {
          tww <- .np_retained_uniform_constructor(.np_index_kernel_sum,txdat = rindex,
                        tydat = cbind(tydat[indices],1),
                        weights = cbind(tydat[indices],1),
                        exdat = index.eval,
                        bws = bws$bw,
                        bwtype = bws$type,
                        ckertype = .np_index_kernel(bws),
                        ckerorder = bws$ckerorder,
                        ckerbound = bws$ckerbound,
                        ckerlb = kernel.args$ckerlb,
                        ckerub = kernel.args$ckerub)$ksum

          record_empty_rows(.np_index_normalized_mean(
            tww, rindex, index.eval, bws, allow.empty.rows = TRUE),
            bootstrap = TRUE)
        } else {
          boot.args <- list(
            txdat = rindex,
            tydat = tydat[indices],
            exdat = index.eval,
            bws = bws$bw,
            bwtype = bws$type,
            ckertype = .np_index_kernel(bws),
            ckerorder = bws$ckerorder,
            ckerbound = bws$ckerbound,
            regtype = regtype,
            gradients = FALSE,
            ckerlb = kernel.args$ckerlb,
            ckerub = kernel.args$ckerub,
            warn.glp.gradient = FALSE,
            .np.require.complete = FALSE
          )
          if (identical(regtype, "lp")) {
            boot.args$basis <- spec$basis.engine
            boot.args$degree <- spec$degree.engine
            boot.args$bernstein.basis <- spec$bernstein.basis.engine
          }
          record_empty_rows(run_npreg_fit(boot.args), bootstrap = TRUE)$mean
        }
        
      }
    }

    spmd_bootstrap_index_plan <- function() {
      if (!.npindex_spmd_active(comm = 1L))
        return(NULL)
      rank <- tryCatch(as.integer(mpi.comm.rank(1L)), error = function(e) NA_integer_)
      if (!is.na(rank) && rank == 0L) {
        boot.plan <- suppressWarnings(boot(
          data.frame(txdat, tydat),
          function(data, indices) 0.0,
          R = B
        ))
        boot.indices <- boot.array(boot.plan, indices = TRUE)
        mpi.bcast.Robj(boot.indices, rank = 0L, comm = 1L)
        boot.indices
      } else {
        mpi.bcast.Robj(rank = 0L, comm = 1L)
      }
    }

    spmd_bootstrap_t <- function() {
      boot.indices <- spmd_bootstrap_index_plan()
      if (is.null(boot.indices))
        return(NULL)
      boot.indices <- as.matrix(boot.indices)
      n.eval <- length(index.eval)
      ncol.boot <- n.eval + if (gradients) n.eval + 1L else 0L
      boot.t <- matrix(NA_real_, nrow = B, ncol = ncol.boot)

      for (bb in seq_len(B)) {
        if (!is.null(progress))
          .np_progress_activity_step(progress, bb - 1L,
            sprintf("replication %d of %d", bb, B))
        indices <- as.integer(boot.indices[bb, ])
        rindex <- index[indices]
        rindex.df <- data.frame(index = as.vector(rindex))

        if (gradients) {
          out <- .npindex_spmd_eval_rows(
            neval = n.eval,
            ncol.out = 2L,
            what = "npindex bootstrap gradient replicate",
            worker = function(rows) {
              if (!length(rows))
                return(matrix(numeric(0L), nrow = 0L, ncol = 2L))
              boot.args <- list(
                txdat = rindex.df,
                tydat = tydat[indices],
                exdat = index.eval.df[rows, , drop = FALSE],
                bws = bws$bw,
                bwtype = bws$type,
                ckertype = .np_index_kernel(bws),
                ckerorder = bws$ckerorder,
                ckerbound = bws$ckerbound,
                ckerlb = kernel.args$ckerlb,
                ckerub = kernel.args$ckerub,
                regtype = regtype,
                gradients = TRUE,
                warn.glp.gradient = FALSE,
                .np.require.complete = FALSE
              )
              if (identical(regtype, "lp")) {
                boot.args$basis <- spec$basis.engine
                boot.args$degree <- spec$degree.engine
                boot.args$bernstein.basis <- spec$bernstein.basis.engine
              }
              model <- run_npreg_fit(boot.args)
              value <- cbind(as.numeric(model$mean), as.numeric(as.matrix(model$grad)[, 1L]))
              flags <- attr(model, ".np.empty.rows", exact = TRUE)
              if (!is.null(flags)) attr(value, ".np.empty.rows") <- flags
              value
            }
          )
          out <- record_empty_rows(out, bootstrap = TRUE)
          boot.t[bb, ] <- c(out[, 1L], out[, 2L], mean(out[, 2L]))
        } else if (identical(regtype, "lc")) {
          out <- .npindex_spmd_eval_rows(
            neval = n.eval,
            ncol.out = 1L,
            what = "npindex bootstrap LC replicate",
            worker = function(rows) {
              if (!length(rows))
                return(matrix(numeric(0L), nrow = 0L, ncol = 1L))
              tww <- .npRmpi_with_local_regression(.np_retained_uniform_constructor(.np_index_kernel_sum,
                txdat = rindex.df,
                tydat = cbind(tydat[indices], 1),
                weights = cbind(tydat[indices], 1),
                exdat = index.eval.df[rows, , drop = FALSE],
                bws = bws$bw,
                bwtype = bws$type,
                ckertype = .np_index_kernel(bws),
                ckerorder = bws$ckerorder,
                ckerbound = bws$ckerbound,
                ckerlb = kernel.args$ckerlb,
                ckerub = kernel.args$ckerub
              ))$ksum
              row_matrix(.npRmpi_with_local_regression(.np_index_normalized_mean(
                tww, rindex.df, index.eval.df[rows, , drop = FALSE], bws,
                allow.empty.rows = TRUE)))
            }
          )
          out <- record_empty_rows(out, bootstrap = TRUE)
          boot.t[bb, ] <- out[, 1L]
        } else {
          out <- .npindex_spmd_eval_rows(
            neval = n.eval,
            ncol.out = 1L,
            what = "npindex bootstrap scalar npreg replicate",
            worker = function(rows) {
              if (!length(rows))
                return(matrix(numeric(0L), nrow = 0L, ncol = 1L))
              boot.args <- list(
                txdat = rindex.df,
                tydat = tydat[indices],
                exdat = index.eval.df[rows, , drop = FALSE],
                bws = bws$bw,
                bwtype = bws$type,
                ckertype = .np_index_kernel(bws),
                ckerorder = bws$ckerorder,
                ckerbound = bws$ckerbound,
                regtype = regtype,
                gradients = FALSE,
                ckerlb = kernel.args$ckerlb,
                ckerub = kernel.args$ckerub,
                warn.glp.gradient = FALSE,
                .np.require.complete = FALSE
              )
              if (identical(regtype, "lp")) {
                boot.args$basis <- spec$basis.engine
                boot.args$degree <- spec$degree.engine
                boot.args$bernstein.basis <- spec$bernstein.basis.engine
              }
              model <- run_npreg_fit(boot.args)
              value <- matrix(as.numeric(model$mean), ncol = 1L)
              flags <- attr(model, ".np.empty.rows", exact = TRUE)
              if (!is.null(flags)) attr(value, ".np.empty.rows") <- flags
              value
            }
          )
          out <- record_empty_rows(out, bootstrap = TRUE)
          boot.t[bb, ] <- out[, 1L]
        }
        if (!is.null(progress))
          .np_progress_activity_step(progress, bb)
      }
      boot.t
    }

    .np_progress_activity_end(fit.activity, completed = TRUE)

    if (bootstrap.se){

      progress <- .np_bootstrap_progress_begin(B, "Bootstrapping single-index fit")
      on.exit(.np_progress_activity_end(progress), add = TRUE)
      boot.t <- spmd_bootstrap_t()
      if (is.null(boot.t)) {
        boot.out = suppressWarnings(boot(data.frame(txdat,tydat),
          .np_bootstrap_progress_statistic(progress, boofun), R = B))
        boot.t <- boot.out$t
      }
      .np_progress_activity_step(progress, B, "computing bootstrap standard errors")

      index.merr = matrix(data = 0, ncol = 1, nrow = length(index.eval))
      index.merr[,] = .np_plot_bootstrap_col_sds(boot.t[, seq_len(length(index.eval)), drop = FALSE])
      missing.bootstrap <- which(empty.state$bootstrap == 1L)
      if (length(missing.bootstrap))
        index.merr[missing.bootstrap, ] <- NA_real_

      if (gradients) {
        index.gerr = matrix(data = 0, ncol = ncol(txdat), nrow = length(index.eval))
        index.gerr[,] = .np_plot_bootstrap_col_sds(
          boot.t[, (length(index.eval) + 1):(2 * length(index.eval)), drop = FALSE]
        )

        for (i in seq_len(ncol(txdat)))
          index.gerr[,i] = abs(bws$beta[i])*index.gerr[,i]
        if (length(missing.bootstrap))
          index.gerr[missing.bootstrap, ] <- NA_real_

        index.mgerr = sd(boot.t[,2*length(index.eval)+1])
        index.mgerr = abs(bws$beta)*index.mgerr
      }
      .np_progress_activity_end(progress, completed = TRUE)
    }
    ## Diagnostics refer to one explicitly identified sample.
    diagnostics.sample <- if (!no.ey) "evaluation" else if (no.ex || identical(y.eval, FALSE))
      "training" else "unavailable"
    score.y <- if (!no.ey) eydat else if (diagnostics.sample == "training") tydat else numeric(0)
    score.mean <- if (!no.ey) index.mean else if (diagnostics.sample == "training") index.tmean else numeric(0)
    score.keep <- !is.na(score.y) & !is.na(score.mean)
    score.y <- score.y[score.keep]
    score.mean <- score.mean[score.keep]
    diagnostics.nobs <- length(score.y)
    if (!diagnostics.nobs) diagnostics.sample <- "unavailable"

    if (bws$method == "ichimura") {
      RSQ <- MSE <- MAE <- MAPE <- CORR <- SIGN <- NA_real_
      if (diagnostics.nobs) {
        RSQ <- RSQfunc(score.y, score.mean)
        MSE <- MSEfunc(score.y, score.mean)
        MAE <- MAEfunc(score.y, score.mean)
        MAPE <- MAPEfunc(score.y, score.mean)
        CORR <- if (fast.largeh) suppressWarnings(CORRfunc(score.y, score.mean)) else CORRfunc(score.y, score.mean)
        SIGN <- SIGNfunc(score.y, score.mean)
      }
    } else if (bws$method == "kleinspady") {
      confusion.matrix <- CCR.overall <- CCR.byoutcome <- fit.mcfadden <- NA
      if (diagnostics.nobs) {
        index.pred <- .np_index_ks_prediction(score.mean)
        confusion.matrix <- .np_index_ks_confusion_matrix(score.y, index.pred)
        CCR.overall <- sum(diag(confusion.matrix))/sum(confusion.matrix)
        CCR.byoutcome <- diag(confusion.matrix)/rowSums(confusion.matrix)
        fit.mcfadden <- confusion.matrix/sum(confusion.matrix)
        fit.mcfadden <- sum(diag(fit.mcfadden)) -
          (sum(fit.mcfadden^2)-sum(diag(fit.mcfadden)^2))
      }
    }

    if (!is.null(design) && gradients) {
      colnames(index.grad) <- bws$xnames
      if (se) colnames(index.gerr) <- bws$xnames
    }
    ev.args <- list(
      bws = bws,
      index = index.eval,
      mean = index.mean,
      ntrain = nrow(txdat),
      trainiseval = no.ex,
      residuals = residuals,
      gradients = gradients,
      se = se,
      se.type = if (se) se.type else NULL
    )
    if (se)
      ev.args$merr <- index.merr
    if (se)
      ev.args$betavcov <- Bvcov
    if (gradients) {
      ev.args$grad <- index.grad
      ev.args$mean.grad <- colMeans(index.grad)
    }
    if (se && gradients) {
      ev.args$gerr <- index.gerr
      if (bootstrap.se)
        ev.args$mean.gerr <- index.mgerr
    }
    if (bws$method == "ichimura") {
      if (residuals)
        ev.args$resid <- tydat - index.tmean
      ev.args$xtra <- c(RSQ, MSE, MAE, MAPE, CORR, SIGN)
    } else if (bws$method == "kleinspady") {
      ev.args$confusion.matrix <- confusion.matrix
      ev.args$CCR.overall <- CCR.overall
      ev.args$CCR.byoutcome <- CCR.byoutcome
      ev.args$fit.mcfadden <- fit.mcfadden
    }
    ev <- do.call(singleindex, ev.args)
    ev <- .np_profile_describe(ev, if (no.ex) "Training index" else "Evaluation index",
                               index.eval)
    # Retain the training quantity when already computed, without another fit.
    ev$training.MSE <- if (identical(bws$method, "ichimura") &&
                          exists("index.tmean", inherits = FALSE))
      MSEfunc(tydat, index.tmean) else NA_real_
    ev$diagnostics.sample <- diagnostics.sample
    ev$diagnostics.nobs <- diagnostics.nobs
    ev$eval.rows.omit <- if (no.ex) integer(0) else which(!keep.eval)
    fit.elapsed <- proc.time()[3] - fit.start
    optim.time <- if (!is.null(bws$total.time) && is.finite(bws$total.time)) as.double(bws$total.time) else NA_real_
    total.time <- fit.elapsed + (if (is.na(optim.time)) 0.0 else optim.time)
    ev$timing <- bws$timing
    ev$total.time <- total.time
    ev$optim.time <- optim.time
    ev$fit.time <- fit.elapsed
    ev$nomad.time <- if (!is.null(bws$nomad.time) && is.finite(bws$nomad.time)) as.double(bws$nomad.time) else NA_real_
    ev$powell.time <- if (!is.null(bws$powell.time) && is.finite(bws$powell.time)) as.double(bws$powell.time) else NA_real_
    .npreg_finish_empty_rows(ev,
      .npreg_merge_empty_rows(empty.state$rows, empty.state$bootstrap),
      omitted = if(no.ex) integer(0) else which(!keep.eval),
      defer = isTRUE(dots[[".np.defer.empty.rows", exact = TRUE]]),
      owner = if (is.null(empty.state$bootstrap)) "npindex" else
        "npindex (including bootstrap draws)",
      row.labels = if(no.ex) NULL else row.names(exdat))
  }
