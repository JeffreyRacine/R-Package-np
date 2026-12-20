# Validate syntax without forcing extra argument promises. Public kernel-sum
# controls and constructor controls retain R's ordinary argument matching.
.np_ksum_validate_dots <- function(dots, public = FALSE, frame = NULL) {
  if (!length(dots)) return(invisible(NULL))
  dots <- as.list(dots)
  if (is.environment(frame)) {
    omitted <- .np_missing_na_dots(dots, frame)
    if (length(omitted)) dots <- dots[-omitted]
  }
  if (public) {
    matched <- match.call(npksum.numeric,
      as.call(c(list(quote(npksum.numeric)), dots)), expand.dots = FALSE)
    dots <- as.list(matched[["..."]])
  }
  internal <- c("return.derivative.kernel.weights", ".np.internal.power12",
    ".np.internal.power12.weighted", ".np.internal.bandwidth.divide.weights",
    ".np.internal.eval.train.index", ".np.internal.fold.geometry",
    ".np.internal.fold.train.index", ".np.internal.tree.outer.blas",
    ".np.internal.entry.guard")
  nms <- names(dots)
  if (!is.null(nms)) dots <- dots[!nms %in% internal]
  if (!length(dots)) return(invisible(NULL))
  matched <- match.call(kbandwidth.numeric,
    as.call(c(list(quote(kbandwidth.numeric), bw = quote(.np.bandwidth)), dots)),
    expand.dots = FALSE)
  unused <- matched[["..."]]
  if (length(unused)) {
    labels <- names(unused)
    if (is.null(labels)) labels <- rep("", length(unused))
    labels[!nzchar(labels)] <- "<unnamed>"
    stop(sprintf("unused npksum argument(s): %s", paste(labels, collapse = ", ")),
         call. = FALSE)
  }
  invisible(NULL)
}

npksum <-
  function(...){
    mc <- match.call(expand.dots = FALSE)
    target <- .np_bw_dispatch_target(dots = mc$..., data_arg_names = "txdat",
                                     eval_env = parent.frame(),
                                     promise.frame = environment())
    UseMethod("npksum", target)
  }

.npRmpi_npksum_should_localize <- function(bws, dots = list()) {
  if (inherits(bws, "kbandwidth"))
    return(identical(bws$type, "adaptive_nn"))

  if (is.list(bws) && !is.null(bws$type))
    return(identical(bws$type, "adaptive_nn"))

  if (is.list(dots) && !is.null(dots$bwtype))
    return(identical(as.character(dots$bwtype)[1L], "adaptive_nn"))

  FALSE
}

npksum.formula <-
  function(formula, data, newdata, subset, na.action, ...){
    .np_ksum_validate_dots(substitute(list(...))[-1L], public = TRUE, frame = environment())
    dots <- list(...)
    .npRmpi_require_active_slave_pool(where = "npksum()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    if (.npRmpi_npksum_should_localize(NULL, list(...)) &&
        !isTRUE(getOption("npRmpi.local.regression.mode", FALSE)))
      return(.npRmpi_with_local_regression(.npRmpi_eval_without_dispatch(match.call(), parent.frame())))
    mf <- match.call(expand.dots = FALSE)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(mf), nomatch = 0)
    mf <- mf[c(1,m)]
    mf[[1]] <- as.name("model.frame")
    mf.args <- .np_formula_frame_promises(as.list(mf[-1L]), environment())
    mf.args$formula <- .np_formula_aligned_terms(
      if (missing(data)) terms(formula) else terms(formula, data = data))
    if (!missing(subset))
      mf.args[c("data", "subset")] <- .np_formula_subset_inputs(
        if (missing(data)) NULL else data, match.call()[["subset"]], parent.frame())
    if (!is.null(dots$weights)) mf.args$.np.auxiliary <- list(weights = dots$weights)
    mf <- do.call(.np_formula_model_frame, mf.args, envir = parent.frame())
    if (!is.null(dots$weights)) dots$weights <- model.weights(mf)
    
    tydat <- model.response(mf)
    txdat <- mf[, .np_formula_term_names(attr(attr(mf, "terms"),"term.labels")), drop = FALSE]

    miss.new <- missing(newdata)
    if (!miss.new){
      tt <- .np_formula_aligned_terms(delete.response(attr(mf,"terms")))
      npValidateNewdataFormula(newdata, tt, include.response = FALSE)
      umf.args <- list(formula = tt, data = newdata)
      umf <- do.call(.np_formula_model_frame, umf.args, envir = parent.frame())
      exdat <- umf[, .np_formula_term_names(attr(attr(umf, "terms"),"term.labels")), drop = FALSE]
    }

    call_args <- list(txdat = txdat)
    if (!is.null(tydat))
      call_args$tydat <- tydat
    if (!miss.new)
      call_args$exdat <- exdat

    tobj <- do.call(npksum, c(call_args, .np_formula_options(dots, "npksum.formula")))

    tobj$formula <- formula
    tobj$na.action <- attr(mf, "na.action")
    tobj$terms <- attr(mf,"terms")
    tobj
  }

npksum.integer <-
  function(...) {
  .np_reject_native_data(substitute(list(...))[-1L])
  .np_reject_native_frame_args(substitute(list(...))[-1L])
 npksum.numeric(...) }

# Transport already-owned dots instead of replaying expressions on workers.
# This is local to npksum; shared dispatcher targets and protocol are unchanged.
.npRmpi_npksum_owned_call <- function(mc, dots) {
  if (length(dots)) {
    mc[["..."]] <- as.pairlist(lapply(dots, function(value) {
      if (is.language(value)) substitute(quote(VALUE), list(VALUE = value)) else value
    }))
  } else if ("..." %in% names(mc)) {
    mc[["..."]] <- NULL
  }
  .npRmpi_autodispatch_expand_dots_call(mc)
}

npksum.numeric <-
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat,
           exdat,
           weights,
           bandwidth.divide, compute.ocg, compute.score, kernel.pow,
           leave.one.out, operator, permutation.operator, return.kernel.weights,
           ...){
  .np_reject_native_data(substitute(list(...))[-1L])
  .np_reject_native_frame_args(substitute(list(...))[-1L])

    .np_ksum_validate_dots(substitute(list(...))[-1L], frame = environment())
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    return.derivative.kernel.weights <- isTRUE(dots$return.derivative.kernel.weights)
    dots$return.derivative.kernel.weights <- NULL
    # Computation controls must survive numeric-bandwidth redispatch, not be
    # consumed as bandwidth-constructor options. Preserve their exact values.
    power.args <- NULL
    if (length(dots)) {
      power.names <- names(dots) %in%
        c(".np.internal.power12", ".np.internal.power12.weighted")
      if (any(power.names)) {
        power.args <- dots[power.names]
        dots <- dots[!power.names]
      }
    }
    .npRmpi_require_active_slave_pool(where = "npksum()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    if (.npRmpi_npksum_should_localize(bws, .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)) &&
        !isTRUE(getOption("npRmpi.local.regression.mode", FALSE)))
      return(.npRmpi_with_local_regression(.npRmpi_eval_without_dispatch(match.call(), parent.frame())))
    if (.npRmpi_autodispatch_active())
      return(.npRmpi_autodispatch_call(
        .npRmpi_npksum_owned_call(match.call(expand.dots = FALSE), .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)),
        parent.frame(), owner.name = "npksum.numeric"))

    txdat <- toFrame(txdat)
    if (!missing(exdat)) {
      exdat_was_df <- is.data.frame(exdat)
      exdat_was_matrix <- is.matrix(exdat)
      exdat <- toFrame(exdat)
      # Preserve historical naming: `npksum.numeric()` used to forward `exdat=exdat`
      # into `npksum.default()`, so one-dimensional evaluation data typically carried
      # the column name "exdat" regardless of the caller's symbol.
      if (!exdat_was_df && !exdat_was_matrix && ncol(exdat) == 1L)
        names(exdat) <- "exdat"
    }

    kbw_args <- list(
      bw = bws,
      xdati = untangle(txdat),
      xnames = names(txdat)
    )
    if (!missing(tydat))
      kbw_args$ydati <- untangle(as.data.frame(tydat))

    kbw_args <- c(kbw_args, dots)
    tbw <- do.call(kbandwidth, kbw_args)

    call_args <- list(txdat = txdat, bws = tbw)
    if (!missing(tydat))
      call_args$tydat <- tydat
    if (!missing(exdat))
      call_args$exdat <- exdat
    if (!missing(weights))
      call_args$weights <- weights
    if (!missing(leave.one.out))
      call_args$leave.one.out <- leave.one.out
    if (!missing(kernel.pow))
      call_args$kernel.pow <- kernel.pow
    if (!missing(bandwidth.divide))
      call_args$bandwidth.divide <- bandwidth.divide
    if (!missing(operator))
      call_args$operator <- operator
    if (!missing(permutation.operator))
      call_args$permutation.operator <- permutation.operator
    if (!missing(compute.score))
      call_args$compute.score <- compute.score
    if (!missing(compute.ocg))
      call_args$compute.ocg <- compute.ocg
    if (!missing(return.kernel.weights))
      call_args$return.kernel.weights <- return.kernel.weights
    if (return.derivative.kernel.weights)
      call_args$return.derivative.kernel.weights <- return.derivative.kernel.weights
    if (length(power.args))
      call_args <- c(call_args, power.args)

    do.call(npksum.default, call_args)
  }
    
npksum.default <- 
  function(bws,
           txdat = stop("training data 'txdat' missing"),
           tydat = NULL,
           exdat = NULL,
           weights = NULL,
           bandwidth.divide = FALSE,
           compute.ocg = FALSE,
           compute.score = FALSE,
           kernel.pow = 1.0,
           leave.one.out = FALSE,
           operator = names(ALL_OPERATORS),
           permutation.operator = names(PERMUTATION_OPERATORS),
           return.kernel.weights = FALSE,
           ...){
  grid.vectors <- list()
  .np_reject_native_data(substitute(list(...))[-1L])
  .np_reject_native_frame_args(substitute(list(...))[-1L])

    .np_ksum_validate_dots(substitute(list(...))[-1L], frame = environment())
    dots <- .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)
    internal.request <- length(names(dots)) > 0L &&
      any(startsWith(names(dots), ".np.internal."))
    internal.power12 <- isTRUE(dots$.np.internal.power12)
    dots$.np.internal.power12 <- NULL
    internal.power12.weighted <-
      isTRUE(dots$.np.internal.power12.weighted)
    dots$.np.internal.power12.weighted <- NULL
    internal.bandwidth.divide.weights <-
      isTRUE(dots$.np.internal.bandwidth.divide.weights)
    dots$.np.internal.bandwidth.divide.weights <- NULL
    internal.eval.train.index <- dots$.np.internal.eval.train.index
    dots$.np.internal.eval.train.index <- NULL
    internal.fold.geometry <- isTRUE(dots$.np.internal.fold.geometry)
    dots$.np.internal.fold.geometry <- NULL
    internal.fold.train.index <- dots$.np.internal.fold.train.index
    dots$.np.internal.fold.train.index <- NULL
    internal.tree.outer.blas <- isTRUE(dots$.np.internal.tree.outer.blas)
    dots$.np.internal.tree.outer.blas <- NULL
    internal.entry.guard <- dots$.np.internal.entry.guard
    dots$.np.internal.entry.guard <- NULL
    return.derivative.kernel.weights <- isTRUE(dots$return.derivative.kernel.weights)
    lc.nn.derivative <- return.derivative.kernel.weights &&
      isTRUE(attr(bws, "np.lc.nn.derivative", exact = TRUE))

    bandwidth.divide <- npValidateScalarLogical(bandwidth.divide, "bandwidth.divide")
    compute.ocg <- npValidateScalarLogical(compute.ocg, "compute.ocg")
    compute.score <- npValidateScalarLogical(compute.score, "compute.score")
    leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")
    return.kernel.weights <-
      npValidateScalarLogical(return.kernel.weights, "return.kernel.weights")

    if (!is.numeric(kernel.pow) || length(kernel.pow) != 1L ||
        is.na(kernel.pow) || !is.finite(kernel.pow) ||
        kernel.pow != floor(kernel.pow) ||
        abs(kernel.pow) > .Machine$integer.max)
      stop("'kernel.pow' must be one finite integer")
    kernel.pow <- as.integer(kernel.pow)

    .npRmpi_require_active_slave_pool(where = "npksum()")
    if (.npRmpi_master_local_entry_needed()) {
      .np.local.entry <- new.env(parent=emptyenv())
      on.exit(.npRmpi_local_entry_end(.np.local.entry), add=TRUE)
      .npRmpi_local_entry_begin(.np.local.entry)
    }
    if (is.numeric(bws)) grid.vectors$exdat <- FALSE
    if (.npRmpi_npksum_should_localize(bws, dots) &&
        !isTRUE(getOption("npRmpi.local.regression.mode", FALSE))) {
      if (is.null(internal.entry.guard)) {
        result <- .npRmpi_with_local_regression(.npRmpi_eval_without_dispatch(match.call(), parent.frame()))
        return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors))
      }
      reentry.call <- match.call()
      reentry.env <- parent.frame()
      result <- .npRmpi_with_local_regression({
        # Preserve the existing invocation and lookup precedence. The guard
        # retains only an error escaping re-entry, before command evaluation
        # can simplify an ordinary condition to its message.
        if (is.symbol(reentry.call[[1L]])) {
          name <- as.character(reentry.call[[1L]])
          target <- get0(name, envir = reentry.env, mode = "function", inherits = TRUE)
          if (is.null(target))
            target <- get0(name, envir = asNamespace("npRmpi"),
                           mode = "function", inherits = FALSE)
          if (!is.null(target)) reentry.call[[1L]] <- target
        }
        retain <- function(expr) tryCatch(force(expr), error = function(e) {
          if (is.null(internal.entry.guard$reentry.error))
            internal.entry.guard$reentry.error <- e
          stop(e)
        })
        .npRmpi_eval_without_dispatch(as.call(list(retain, reentry.call)), reentry.env)
      })
      return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors))
    }
    if (.npRmpi_autodispatch_active()) {
      result <- .npRmpi_autodispatch_call(
        .npRmpi_npksum_owned_call(match.call(expand.dots = FALSE), .np_formula_dispatch_args(NULL, substitute(list(...))[-1L], environment(), omit.subset = FALSE)),
        parent.frame(), owner.name = "npksum.default")
      return(.np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors))
    }

    miss.ty <- missing(tydat)
    miss.ex <- missing(exdat)
    miss.weights <- missing(weights)

    uo.operators <- c("normal","convolution","integral")

    if(missing(operator))
      operator <- match.arg(operator, choices = names(ALL_OPERATORS))
    else
      operator <- match.arg(operator, choices = names(ALL_OPERATORS), several.ok = TRUE)

    permutation.operator <- match.arg(permutation.operator, choices = names(PERMUTATION_OPERATORS) )

    if (internal.power12.weighted && !internal.power12)
      stop("invalid use of the internal weighted dual-power kernel-sum route")

    if (internal.bandwidth.divide.weights &&
        (!return.kernel.weights || !bandwidth.divide))
      stop("invalid use of the internal divided kernel-weight route")

    invalid.power12.response <- if (internal.power12.weighted) {
      is.null(tydat) || !is.null(weights)
    } else {
      !is.null(tydat) || !is.null(weights)
    }

    if (internal.power12 &&
        (invalid.power12.response ||
         !identical(as.double(kernel.pow), 1.0) ||
         compute.ocg || compute.score ||
         permutation.operator != "none" || return.kernel.weights ||
         return.derivative.kernel.weights || any(operator != "normal")))
      stop("invalid use of the internal dual-power kernel-sum route")
    
    txdat = toFrame(txdat)

    if (!miss.ty && is.vector(tydat))
      tydat = as.matrix(tydat)

#    if(class(bws) != "kbandwidth")
    if(!isa(bws,"kbandwidth")) {
      if(is.numeric(bws) || is.integer(bws)) {
        grid.vectors$exdat <- FALSE
        tydat.frame <- if(!miss.ty) toFrame(tydat) else NULL
        bws = kbandwidth.numeric(
          bw = as.numeric(bws),
          nobs = nrow(txdat),
          xdati = untangle(txdat),
          ydati = if(!miss.ty) untangle(tydat.frame) else NULL,
          xnames = names(txdat),
          ynames = if(!miss.ty) names(tydat.frame) else NULL,
          ...)
      } else {
        bws = kbandwidth(bws, ...)
      }
    }

    bws <- .np_ordered_bandwidth_contract(bws)

    if (internal.power12.weighted &&
        (!identical(bws[["type", exact = TRUE]], "fixed") ||
         !is.matrix(tydat) || ncol(tydat) != 1L ||
         !is.numeric(tydat)))
      stop("invalid use of the internal weighted dual-power kernel-sum route")

    if (!miss.ex){
      grid.vectors$exdat <- !identical(grid.vectors$exdat, FALSE) && .np_grid_vector(exdat)
      exdat = toFrame(exdat)

      if (! txdat %~% exdat )
        stop("'txdat' and 'exdat' are not similar data frames!")
    }

    if (length(bws$bw) != length(txdat))
      stop("length of bandwidth vector does not match number of columns of 'txdat'")

    if(length(operator) == 1)
      operator = rep(operator, length(txdat))
    
    if(length(operator) != length(txdat))
      stop("operator not specified for all variables")

    if(compute.score && compute.ocg)
      stop("compute.score and compute.ocg are mutually exclusive, and cannot be enabled simultaneously")
    if(compute.score && permutation.operator != "none")
      stop("compute.score cannot be combined with a permutation operator")
    if(!all(operator[bws$iuno | bws$iord] %in% uo.operators) && !compute.score)
      stop("unordered and ordered variables may only make use of 'normal', 'convolution' and 'integral' operator types")
    
    operator.num <- ALL_OPERATORS[operator]
    poperator.num <- PERMUTATION_OPERATORS[permutation.operator]

    beta.kernel <- identical(bws$ckertype, "beta")
    if (beta.kernel) {
      if (!(bws$type %in% c("fixed", "generalized_nn", "adaptive_nn")))
        stop("beta kernel sums require a recognized bandwidth mode")
      if (!(as.integer(bws$ckerorder) %in% c(2L, 4L, 6L, 8L)))
        stop("beta kernel sums require order 2, 4, 6, or 8")
      if (!(bws$ckerbound %in% c("fixed", "range")) ||
          any(!is.finite(bws$ckerlb[bws$icon])) ||
          any(!is.finite(bws$ckerub[bws$icon])))
        stop("beta kernel sums require finite fixed or empirical-range bounds")
      if (any(!operator %in% c("normal", "convolution", "derivative", "integral")))
        stop("beta kernel sums support operator = \"normal\", \"convolution\", \"derivative\", or \"integral\"")
      if (sum(operator == "derivative") > 1L)
        stop("beta kernel sums support one direct derivative dimension at a time")
      if (compute.score || compute.ocg ||
          !permutation.operator %in% c("none", "derivative"))
        stop("beta kernel sums support only derivative permutation operators")
      if (any(operator == "derivative") && permutation.operator == "derivative")
        stop("direct and permutation beta derivatives cannot be combined")
    }

    if ((any(bws$icon) &&
         !all(vapply(txdat[, bws$icon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
        (any(bws$iord) &&
         !all(vapply(txdat[, bws$iord, drop = FALSE], inherits, logical(1), "ordered"))) ||
        (any(bws$iuno) &&
         !all(vapply(txdat[, bws$iuno, drop = FALSE], inherits, logical(1), "factor"))))
      stop("supplied bandwidths do not match 'txdat' in type")

    if (!miss.ty && (nrow(txdat) != nrow(tydat)))
      stop("number of explanatory data 'txdat' and dependent data 'tydat' do not match")

    if (!miss.ex && leave.one.out)
      stop("you may not specify 'leave.one.out = TRUE' and provide evaluation data")

    if (!miss.weights && !(is.matrix(weights) && nrow(weights) == nrow(txdat)))
      stop("improperly specified weight matrix")
    ## catch and destroy NA's

    keep.rows <- rep_len(TRUE, nrow(txdat))
    rows.omit <- .np_current_rows_omit(txdat)

    if (!miss.ty)
      rows.omit <- union(rows.omit, .np_current_rows_omit(tydat))

    if (!miss.weights)
      rows.omit <- union(rows.omit, .np_current_rows_omit(weights))

    
    if (length(rows.omit) > 0L)
      keep.rows[as.integer(rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Data has no rows without NAs")

    txdat <- .np_data_rows(txdat, keep.rows)

    if (!miss.ty)
      tydat <- tydat[keep.rows,, drop = FALSE]

    if (!miss.weights)
      weights <- weights[keep.rows,, drop = FALSE]

    if (!miss.ex){
      exdat = na.omit(exdat)
      
      if (nrow(exdat)==0)
        stop("Data has no rows without NAs")
    }

    ## end catch and destroy NA's

    tnrow = nrow(txdat)
    enrow = (if (miss.ex) tnrow else nrow(exdat))
    fold.geometry <- internal.fold.geometry &&
      (leave.one.out || !is.null(internal.fold.train.index)) &&
      bws$type %in% c("generalized_nn", "adaptive_nn") && bws$ncon > 0L
    if (!is.null(internal.fold.train.index) &&
        (!fold.geometry || miss.ex || leave.one.out ||
         length(rows.omit) || length(attr(exdat, "na.action")) ||
         !is.integer(internal.fold.train.index) ||
         length(internal.fold.train.index) != enrow ||
         anyNA(internal.fold.train.index) ||
         any(internal.fold.train.index < 1L | internal.fold.train.index > tnrow)))
      stop("invalid internal raw delete-one occurrence map")
    if (fold.geometry && (internal.power12 || compute.ocg || compute.score ||
                          permutation.operator != "none" ||
                          any(operator != "normal") || !kernel.pow %in% c(1, 2)))
      stop("invalid internal raw delete-one kernel-sum request")
    if (!is.null(internal.eval.train.index)) {
      if (miss.ex || leave.one.out || internal.power12 ||
          bws$type != "generalized_nn" || bws$ncon < 1L ||
          length(rows.omit) || length(attr(exdat, "na.action")) ||
          !is.integer(internal.eval.train.index) ||
          length(internal.eval.train.index) != enrow ||
          anyNA(internal.eval.train.index) ||
          any(internal.eval.train.index < 1L | internal.eval.train.index > tnrow))
        stop("invalid use of the internal mapped NN kernel-sum route")
    }
    twncol = (if (miss.weights) 0 else ncol(weights))
    tyncol = (if (miss.ty) 0 else ncol(tydat))

    dim.in = c(twncol, tyncol, enrow)

    ## Missing weight/response roles are multiplicative identities in the
    ## output, although the native input counts above remain zero.
    dim.out = c(max(1L, twncol), max(1L, tyncol), enrow)
    
    length.out = prod(dim.out[which(dim.out > 0)])

    has.permutation <- permutation.operator != "none"
    has.pksum <- has.permutation || compute.score || compute.ocg

    if (has.pksum){
      npvar <- (if (has.permutation) bws$ncon else 0L) +
        (if (compute.score || compute.ocg) bws$nuno + bws$nord else 0L)
      p.length.out <- npvar*length.out
      p.dim.out <- c(dim.out, max(npvar, 0))      
    }
    else
      p.length.out <- 0

    
    ##dim.out = dim.out[dim.out > 1]

    ## re-assign levels in training and evaluation data to ensure correct
    ## conversion to numeric type.
    
    txdat <- adjustLevels(txdat, bws$xdati, allowNewCells = TRUE)
    
    if (!miss.ex)
      exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)

    # A near-integer retained support must not silently change the raw LR
    # integration measure. Check before native allocations/MPI collectives.
    if (bws$okertype == "liracine") {
      for (j in which(bws$iord & operator == "integral"))
        .np_ordered_lr_cumulative_contract(bws$xdati$all.dlev[[j]])
    }

    # Reject singular new elementwise score endpoints before entering any MPI
    # collective. Value operators still admit lambda=0; no bandwidth is moved.
    if (compute.score && bws$okertype %in% c("liracine", "racineliyan")) {
      for (j in which(bws$iord)) {
        if (bws$bw[j] != 0) next
        support <- sort(unique(c(bws$xdati$all.dlev[[j]], dlev(txdat[, j]),
                                if (!miss.ex) dlev(exdat[, j]))))
        gaps <- diff(support)
        # A raw LR cumulative on incumbent lattice support integrates its
        # unit interval, including gaps. New donors may be less than one unit
        # from such an integration point even if retained levels are farther.
        if (bws$okertype == "liracine" && operator[j] == "integral") {
          retained <- bws$xdati$all.dlev[[j]]
          offset <- retained-retained[1L]
          lattice <- round(offset)
          if (all(abs(offset-lattice) <=
                  8*.Machine$double.eps*pmax(1,abs(offset))) &&
              tail(lattice,1L) < .Machine$integer.max) {
            donor <- dlev(txdat[,j])
            nearest <- pmin(tail(retained,1L),pmax(retained[1L],
              retained[1L]+round(donor-retained[1L])))
            gaps <- c(gaps,abs(donor-nearest))
          }
        }
        if (any(gaps > 0 & gaps < 1 - 8*.Machine$double.eps))
          stop("ordered bandwidth score at lambda = 0 is not finite for distances below 1; use an interior bandwidth for scores",
               call. = FALSE)
      }
    }

    if (!miss.ex)
      npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")

    ## grab the evaluation data before it is converted to numeric
    if(miss.ex)
      teval <- txdat
    else
      teval <- exdat

    ## put the unordered, ordered, and continuous data in their own objects
    ## data that is not a factor is continuous.
    
    txdat = toMatrix(txdat)

    tuno = txdat[, bws$iuno, drop = FALSE]
    tcon = txdat[, bws$icon, drop = FALSE]
    tord = txdat[, bws$iord, drop = FALSE]

    if (!miss.ex){
      exdat = toMatrix(exdat)

      euno = exdat[, bws$iuno, drop = FALSE]
      econ = exdat[, bws$icon, drop = FALSE]
      eord = exdat[, bws$iord, drop = FALSE]

    } else {
      euno = data.frame()
      eord = data.frame()
      econ = data.frame()
    }

    nkw <- (if (return.kernel.weights) as.double(tnrow)*enrow else 0)

    need.pkw <- isTRUE(return.derivative.kernel.weights) &&
      return.kernel.weights &&
      has.pksum &&
      (p.length.out > 0L)

    if (internal.power12) {
      return.names <- c("ksum", "ksum.power2")
    } else {
      return.names <- c("ksum", "kernel.weights", "p.ksum")
      if (need.pkw)
        return.names <- c(return.names, "p.kernel.weights")
    }
      
	    myopti = list(
      num_obs_train = tnrow,
      num_obs_eval = enrow,
      num_uno = bws$nuno,
      num_ord = bws$nord,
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
        nliracine = OKER_NLR,
        "racineliyan" = OKER_RLY),
      miss.ex = miss.ex,
      leave.one.out = leave.one.out, 
      bandwidth.divide = bandwidth.divide,
      mcv.numRow = attr(bws$xmcv, "num.row"),
      wncol = dim.in[1],
      yncol = dim.in[2],
      int_do_tree = npDoTreeOrCategoricalCompress(ncon = bws$ncon, ncat = bws$nuno + bws$nord, bws = bws),
      return.kernel.weights = return.kernel.weights,
      permutation.operator = poperator.num,
      compute.score = compute.score,
      compute.ocg = compute.ocg,
      suppress.parallel = isTRUE(getOption("npRmpi.local.regression.mode", FALSE)))
      myopti <- c(myopti, npContinuousKernelDescriptorOptions(bws))
      myopti <- c(myopti, list(
        divide.returned.kernel.weights = internal.bandwidth.divide.weights
      ))
      myopti <- c(myopti, list(
        categorical.compress =
          beta.kernel &&
          bws[["nuno", exact = TRUE]] + bws[["nord", exact = TRUE]] > 0L &&
          npStrictLogicalOption("np.categorical.compress", TRUE),
        tree.outer.blas = internal.tree.outer.blas
      ))

    cker.bounds.c <- npKernelBoundsMarshal(bws$ckerlb[bws$icon], bws$ckerub[bws$icon])
    # Only independently evaluated locations. Keep occurrence maps and
    # leave all internal training, deletion and tree paths with their owners.
    query.map <- .np_profile_query(enrow, bws$ncon, teval,
      eligible = (!miss.ex || (!internal.request && enrow >= 32L &&
        isTRUE(myopti$int_do_tree == DO_TREE_NO))) && !leave.one.out && !fold.geometry &&
        is.null(internal.eval.train.index) && !beta.kernel &&
        .np_profile_query_type(bws[["type", exact = TRUE]], miss.ex || internal.request) && enrow >= 16L &&
        isTRUE(length.out*(1 + internal.power12) + p.length.out +
          as.double(nkw)*(if (need.pkw) 1 + npvar else 1) <= 4194304))
    if (!is.null(query.map)) {
      if (miss.ex) {
        euno <- tuno
        eord <- tord
        econ <- tcon
        myopti$miss.ex <- FALSE
      }
      euno <- euno[query.map$first,,drop=FALSE]
      eord <- eord[query.map$first,,drop=FALSE]
      econ <- econ[query.map$first,,drop=FALSE]
      myopti$num_obs_eval <- query.map$G
      length.out <- length.out / enrow * query.map$G
      p.length.out <- p.length.out / enrow * query.map$G
      nkw <- nkw / enrow * query.map$G
    }
    # Only these reduced lengths cross the int ABI. The ordinary derivative
    # scratch also has int offsets, even when its returned array is discarded.
    if (length.out > .Machine$integer.max || p.length.out > .Machine$integer.max ||
        nkw > .Machine$integer.max ||
        (return.kernel.weights && has.pksum && !beta.kernel &&
         npvar*nkw > .Machine$integer.max)) {
      used <- if (is.null(query.map)) enrow else query.map$G
      sizes <- c(sum=length.out, derivative=p.length.out, weights=nkw)
      if (has.pksum && !beta.kernel)
        sizes <- c(sizes, derivative.weights=npvar*nkw)
      k <- which.max(sizes)
      stop(sprintf(paste0("npksum: %d donors and %d evaluation sites (%d requested) ",
                          "require %.0f elements for the native %s buffer. ",
                          "The integer index limit is %d. Split external evaluation ",
                          "requests into smaller batches or omit unused weights."),
                   tnrow, used, enrow, sizes[k], names(sizes)[k], .Machine$integer.max),
           call.=FALSE)
    }
    if (fold.geometry) myopti$leave.one.out <- FALSE
    myopti <- as.integer(myopti)
    if (lc.nn.derivative) attr(myopti, "np.lc.nn.derivative") <- TRUE
    if (fold.geometry) {
      # Private estimator contract: delete the occurrence before constructing
      # its NN geometry. Public leave.one.out keeps its zero-diagonal meaning.
      attr(myopti, "np.fold.train.index") <-
        (if (is.null(internal.fold.train.index)) seq_len(tnrow)
         else internal.fold.train.index) - 1L
    }
    if (!is.null(internal.eval.train.index))
      attr(myopti, "np.eval.train.index") <- internal.eval.train.index - 1L
    
   asDouble <- function(data){
	   if (is.null(data)){
	 	   result <- as.double(0.0)
	   }
	   else {
		   result <- as.double(data)
	   }
	   return(result)
   }

    if (internal.power12) {
      myout <-
        .np_with_nn_radius_context(.Call("C_np_kernelsum_power12",
              asDouble(tuno), asDouble(tord), asDouble(tcon),
              asDouble(tydat), asDouble(weights),
              asDouble(euno), asDouble(eord), asDouble(econ),
              as.double(c(bws$bw[bws$icon], bws$bw[bws$iuno], bws$bw[bws$iord])),
              as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")),
              as.integer(c(operator.num[bws$icon], operator.num[bws$iuno], operator.num[bws$iord])),
              myopti, as.double(kernel.pow),
              as.integer(length.out),
              as.integer(p.length.out),
              as.integer(nkw),
              as.double(cker.bounds.c$lb),
              as.double(cker.bounds.c$ub),
              PACKAGE="npRmpi"), continuous.names = bws[["xnames", exact = TRUE]][bws[["icon", exact = TRUE]]])[return.names]
    } else {
      eval.native <- if (is.null(internal.entry.guard)) .Call else function(...) {
        # Force every existing R argument before collective readiness. The
        # captured guard retains its original communicator through ANN locality.
        args <- list(...)
        if (!internal.entry.guard$enter(native = TRUE))
          stop(internal.entry.guard$invalid)
        value <- do.call(.Call, args)
        internal.entry.guard$phase <- "returned"
        value
      }
      myout <-
        .np_with_nn_radius_context(eval.native("C_np_kernelsum",
              asDouble(tuno), asDouble(tord), asDouble(tcon),
              asDouble(tydat), asDouble(weights),
              asDouble(euno), asDouble(eord), asDouble(econ),
              as.double(c(bws$bw[bws$icon], bws$bw[bws$iuno], bws$bw[bws$iord])),
              as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")),
              as.integer(c(operator.num[bws$icon], operator.num[bws$iuno], operator.num[bws$iord])),
              myopti, as.double(kernel.pow),
              as.integer(length.out),
              as.integer(p.length.out),
              as.integer(nkw),
              as.double(cker.bounds.c$lb),
              as.double(cker.bounds.c$ub),
              PACKAGE="npRmpi"), continuous.names = bws[["xnames", exact = TRUE]][bws[["icon", exact = TRUE]]])[return.names]
    }

    if (!is.null(query.map))
      myout <- .np_profile_sums(myout, query.map, tnrow, prod(dim.out[1:2]),
                                if (has.pksum) npvar else 0L)

    if (!beta.kernel && twncol > 1L && tyncol > 1L) {
      # Ordinary native sums pack response before weight; the public W'Y
      # contract (and the beta owner) packs weight before response.
      decode.roles <- function(value, blocks = 1L) {
        dim(value) <- c(tyncol, twncol, enrow, blocks)
        as.vector(aperm(value, c(2L, 1L, 3L, 4L)))
      }
      myout[["ksum"]] <- decode.roles(myout[["ksum"]])
      if (has.pksum && p.length.out > 0L)
        myout[["p.ksum"]] <- decode.roles(myout[["p.ksum"]], npvar)
    }

    if (dim.out[1] > 1){
      dim(myout[["ksum"]]) <- dim.out
      if (dim.out[2] < 2)
        dim(myout[["ksum"]]) <- dim(myout[["ksum"]])[-2]
    } else if (max(dim.out) > 1) {
      dim(myout[["ksum"]]) <- dim.out[dim.out > 1]
      if (miss.weights)
        myout[["ksum"]] <- aperm(myout[["ksum"]])
    }

    if (internal.power12) {
      if (dim.out[1] > 1){
        dim(myout[["ksum.power2"]]) <- dim.out
        if (dim.out[2] < 2)
          dim(myout[["ksum.power2"]]) <- dim(myout[["ksum.power2"]])[-2]
      } else if (max(dim.out) > 1) {
        dim(myout[["ksum.power2"]]) <- dim.out[dim.out > 1]
        if (miss.weights)
          myout[["ksum.power2"]] <- aperm(myout[["ksum.power2"]])
      }
    }

    if(return.kernel.weights){
      kw <- matrix(data = myout[["kernel.weights"]], nrow = tnrow, ncol = enrow)
    } else {
      kw <- NULL
    }

    if(need.pkw){
      raw.pkw <- myout[["p.kernel.weights"]]
      if(length(raw.pkw) > 0L){
        if(npvar == 1L){
          p.kw <- matrix(data = raw.pkw, nrow = tnrow, ncol = enrow)
        } else {
          p.kw <- array(data = raw.pkw, dim = c(tnrow, enrow, npvar))
        }
      } else {
        p.kw <- NULL
      }
    } else {
      p.kw <- NULL
    }

    if(has.pksum && (p.length.out > 0)) {
      dim.p <- p.dim.out[which(p.dim.out > 1)]
      if(length(dim.p) == 0) dim.p <- 1

      p.myout <- matrix(data = myout[["p.ksum"]], ncol = npvar)

      ip <- integer(0)

      if(has.permutation && (bws$ncon > 0))
        ip <- which(bws$icon)

      if(compute.ocg || compute.score){
        if(bws$nuno > 0)
          ip <- c(ip,which(bws$iuno))

        if(bws$nord > 0)
          ip <- c(ip,which(bws$iord))
      }

      if(length(ip) != npvar)
        stop("internal kernel-sum permutation dimension mismatch")

      block.order <- order(ip)
      p.myout <- p.myout[, block.order, drop = FALSE]
      if(!is.null(p.kw) && npvar > 1L)
        p.kw <- p.kw[, , block.order, drop = FALSE]

      p.myout <- array(data = as.vector(p.myout), dim = dim.p)
    } else {
      p.myout <- NULL
    }
    result <- npkernelsum(bws = bws,
                          eval = teval,
                          ksum = myout[["ksum"]],
                          kw = kw,
                          p.ksum = p.myout,
                          p.kw = p.kw,
                          ntrain = tnrow, trainiseval = miss.ex)
    if (internal.power12)
      result$ksum.power2 <- myout[["ksum.power2"]]
    if (!internal.request) result <- .np_profile_report(result, query.map, enrow,
      if (miss.ex) "Training" else "Evaluation")
    .np_restore_grid_names(result, match.call(expand.dots = FALSE), parent.frame(), grid.vectors)

  }

.npksum_closed_values <- function(args) {
  if (!is.list(args) || !length(args) || is.null(names(args)) ||
      anyNA(names(args)) || any(!nzchar(names(args))) ||
      anyDuplicated(names(args))) {
    stop("internal closed npksum arguments must be a uniquely named list",
         call. = FALSE)
  }
  for (i in seq_along(args)) {
    if (is.language(args[[i]])) {
      stop("internal closed npksum arguments must contain values, not language objects",
           call. = FALSE)
    }
  }

  # The explicit named call head and concrete argument values survive
  # match.call() unchanged. No caller-local symbol can therefore cross an MPI
  # autodispatch boundary.
  eval(as.call(c(list(as.name("npksum.default")), args)),
       envir = environment())
}

.npksum_power12 <- function(bws,
                            txdat = stop("training data 'txdat' missing"),
                            exdat,
                            ...) {
  call.args <- list(bws = bws, txdat = txdat)
  if (!missing(exdat))
    call.args$exdat <- exdat
  do.call(npksum.default,
          c(call.args, list(...), list(.np.internal.power12 = TRUE)))
}

.npksum_power12_weighted <- function(bws,
                                     txdat = stop("training data 'txdat' missing"),
                                     counts,
                                     exdat,
                                     ...) {
  if (!is.numeric(counts) || length(counts) != NROW(txdat) ||
      any(!is.finite(counts)) || any(counts <= 0))
    stop("'counts' must be a positive finite numeric vector matching 'txdat'")

  call.args <- list(bws = bws, txdat = txdat, tydat = as.numeric(counts))
  if (!missing(exdat))
    call.args$exdat <- exdat
  do.call(
    npksum.default,
    c(call.args, list(...), list(
      .np.internal.power12 = TRUE,
      .np.internal.power12.weighted = TRUE
    ))
  )
}
