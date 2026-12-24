# A local regression contributes its fitted row times its within-window
# residual. Normalized-kernel slopes additionally differentiate that row.
.np_iv_direct_stage <- function(x, at, bw, need.slope = FALSE, K = NULL) {
  x <- as.data.frame(x)
  at <- as.data.frame(at)
  numeric <- vapply(x, is.numeric, logical(1))
  nc <- sum(numeric)
  h <- bw$bandwidth$x
  spec <- npValidatedConditionalRegSpec(bw,where="direct IV projection",ncon.field="ncon")
  degree <- if (nc) spec$degree.engine else 0L
  if (!identical(bw$type, "fixed") || identical(bw$ckerbound, "range")) {
    stop("Direct IV inference needs fixed bandwidths and fixed kernel support bounds.", call. = FALSE)
  }
  if (ncol(x) == 1L && nc == 1L && length(degree) == 1L && degree %in% 0:1 &&
    bw$ckertype == "gaussian" && bw$ckerorder == 2L && bw$ckerbound == "none") {
    return(.np_iv_if_stage(x[[1L]], at[[1L]], h, degree))
  }
  # Public response hats use the native regression kernel convention, also
  # for boundary kernels and categorical instruments.
  L <- as.matrix(npreghat(bw, txdat = x, exdat = at))
  G <- if (need.slope) as.matrix(npreghat(bw, txdat = x, exdat = at, s = 1L))
  rows <- function(g) if (g) G else L
  if (all(degree == 0L)) {
    score <- function(v, g, cases) {
      residual <- rep(v[cases], each = nrow(at)) - drop(L %*% v)
      if (!g) {
        return(L[, cases, drop = FALSE] * residual)
      }
      G[, cases, drop = FALSE] * residual - L[, cases, drop = FALSE] * drop(G %*% v)
    }
  } else {
    if (is.null(K)) {
      controls <- unclass(bw)[c("ckertype", "ckerorder", "ukertype", "okertype", "ckerbound")]
      if (identical(bw$ckerbound, "fixed")) controls <- c(controls, unclass(bw)[c("ckerlb", "ckerub")])
      weights <- do.call(npksum, c(list(bws = h, txdat = x, exdat = at, return.kernel.weights = TRUE), controls))
      K <- t(matrix(weights$kw, nrow(x), nrow(at)))
    }
    X <- W.lp(
      xdat = x, degree = rep_len(degree, nc), basis = spec$basis.engine,
      bernstein.basis = spec$bernstein.basis.engine
    )
    inverse <- lapply(seq_len(nrow(at)), function(j) {
      gram <- crossprod(X, K[j, ] * X)
      if (any(!is.finite(gram)) || rcond(gram) < .Machine$double.eps) {
        stop("Direct IV uncertainty requires a resolved local regression at every requested site.", call. = FALSE)
      }
      solve(gram)
    })
    E <- W.lp(
      xdat = x, exdat = at, degree = rep_len(degree, nc), basis = spec$basis.engine,
      bernstein.basis = spec$bernstein.basis.engine
    )
    for (j in seq_len(nrow(at))) {
      ordinary <- K[j, ] * drop(X %*% (inverse[[j]] %*% E[j, ]))
      if (!.np_iv_if_match(ordinary, L[j, ])) {
        stop("The direct IV stage uses a different numerical projection at a requested site.", call. = FALSE)
      }
    }
    score <- function(v, g, cases) {
      J <- rows(g)[, cases, drop = FALSE]
      for (j in seq_len(nrow(at))) {
        coef <- inverse[[j]] %*% crossprod(X, K[j, ] * v)
        J[j, ] <- J[j, ] * (v[cases] - drop(X[cases, , drop = FALSE] %*% coef))
      }
      J
    }
  }
  list(level = L, rows = rows, score = score)
}

.np_iv_direct_adjoint <- function(z, at, h, dots) {
  n <- length(z)
  delta <- outer(at, z, "-") / h
  pdf <- stats::dnorm(delta) / h
  cdf <- stats::pnorm(delta)
  f <- rowMeans(pdf)
  F <- rowMeans(cdf)
  if (any(f == .Machine$double.eps)) {
    stop("The direct IV marginal density is on the numerical floor at a requested site.", call. = FALSE)
  }
  denominator <- NZD(f)
  controls <- .np_iv_deriv_adjoint_dots(dots)
  defaults <- .np_iv_default_marginal(controls)
  K <- if (defaults) {
    cdf
  } else {
    x <- data.frame(z = z)
    e <- data.frame(z = at)
    q <- do.call(npksum, c(list(
      txdat = x, exdat = e, bws = h, operator = "integral",
      return.kernel.weights = TRUE, bandwidth.divide = TRUE, .np.internal.bandwidth.divide.weights = TRUE,
      ukertype = "liracine", okertype = "liracine"
    ), controls))
    t(matrix(q$kw, n, length(at)))
  }
  A <- (F - K) / (n * denominator)
  if (!defaults) CF <- (cdf - F) / (n * denominator)
  # At the density floor only the numerator moves. Include the
  # normalized-mean contribution before differentiating the denominator.
  weight <- pdf / (n * denominator)
  floored <- f < .Machine$double.eps
  if (any(floored)) weight[floored, ] <- 1 / n
  rm(delta, pdf, cdf, K)
  score <- function(v, cases) {
    a <- drop(A %*% v)
    full <- identical(cases, seq_len(n))
    rows <- if (full) A else A[, cases, drop = FALSE]
    direct <- if (defaults) {
      sweep(rows, 2L, v[cases] - mean(v), "*")
    } else {
      CF[, cases, drop = FALSE] * mean(v) + sweep(rows, 2L, v[cases], "*")
    }
    direct - (if (full) weight else weight[, cases, drop = FALSE]) * a
  }
  list(rows = A, score = score)
}

# Build each frozen smoothing stage and the primal states once. A case
# block differentiates that same returned path without a bandwidth search.
.np_iv_default_marginal <- function(controls) {
  all(names(controls) %in% c("ckertype", "ckerorder", "ckerbound", "bwtype")) &&
    (is.null(controls$ckertype) || controls$ckertype == "gaussian") &&
    (is.null(controls$ckerorder) || controls$ckerorder == 2L) &&
    (is.null(controls$ckerbound) || controls$ckerbound == "none")
}

# Freeze stage arguments when creating the action. Full target rows remain
# within the native tile or the original kernel owner's row block.
.np_iv_direct_action <- function(x, at, bw, slope=FALSE) {
  x <- as.data.frame(x)
  at <- as.data.frame(at)
  spec <- npValidatedConditionalRegSpec(bw,where="direct IV scores",ncon.field="ncon")
  d <- spec$degree.engine
  scalar <- ncol(x)==1L && is.numeric(x[[1L]]) && length(d)==1L &&
    d %in% 0:1 && identical(bw$type,"fixed") && bw$ckertype=="gaussian" &&
    bw$ckerorder==2L && bw$ckerbound=="none"
  build <- function(i) .np_iv_direct_stage(x,at[i,,drop=FALSE],bw,slope)
  .np_iv_stream(nrow(x),nrow(at),build,x[[1L]],at[[1L]],bw$bandwidth$x,if (scalar) d)
}

.np_iv_direct_marginal <- function(z, at, h, dots) {
  build <- function(i) {
    a <- .np_iv_direct_adjoint(z,at[i],h,dots)
    list(rows=function(g) a$rows,score=function(v,g,cases) a$score(v,cases))
  }
  .np_iv_stream(length(z),length(at),build,z,at,h,
                if (.np_iv_default_marginal(.np_iv_deriv_adjoint_dots(dots))) 2L)
}

.np_iv_direct_path <- function(s, at, need.slope = TRUE, training.rows=NULL) {
  y <- as.numeric(s$response)
  z <- as.data.frame(s$design$z)[[1L]]
  w <- as.data.frame(s$design$w)
  n <- length(y)
  at <- as.numeric(at)
  same <- identical(as.numeric(z), at)
  ctl <- s$controls
  fixed <- !is.null(ctl$starting.values)
  separate <- !ctl$smooth.residuals
  nested <- !fixed && identical(ctl$start.from, "EEywz")
  sites <- if (same || fixed) z else c(z, at)
  tr <- seq_len(n)
  ev <- if (same) tr else if (fixed) match(at, z) else n + seq_along(at)
  if (fixed && !is.null(training.rows)) ev <- training.rows
  h <- s$path
  if (nested || separate) S <- .np_iv_direct_action(w,w,h$E.y.w)
  if (!fixed) {
    Z <- .np_iv_direct_action(data.frame(z),data.frame(z=sites),h$E.y.z,TRUE)
  } else if (need.slope && anyNA(ev)) {
    stop("A supplied direct IV slope requires the original training sites.", call. = FALSE)
  }
  A <- .np_iv_direct_marginal(z,sites,h$marginal,s$dots)
  W <- .np_iv_direct_action(w,w,h$residual.w)
  integrate <- .np_iv_integrator(z)
  geometry <- .np_quadrature_prepare(z)
  integrate.cases <- if (all(geometry$keep)) {
    dx <- as.numeric(geometry$dx)
    function(J,shift) .Call(C_np_iv_integrate,J,geometry$order,dx,shift)
  } else function(J,shift) sweep(integrate(J[tr,,drop=FALSE]),2L,shift,"+")
  integrate.at <- if (same) integrate else .np_iv_grid_integrator(z,at)
  level <- function(slope) as.numeric(integrate(matrix(slope[tr],ncol=1L))) + mean(y)
  # A zero-column primal pass is sufficient for reverse mode. Forward
  # passes need only the current state and one block of case directions.
  propagate <- function(cases, save=FALSE) {
    if (nested || separate) initial <- S(y,cases=cases)
    source <- if (nested) initial[[1L]] else y
    if (fixed) {
      slope <- as.numeric(ctl$starting.values)
      J <- matrix(0,n,length(cases))
    } else {
      start <- Z(source,1L,cases,if (nested) initial[[2L]])
      slope <- start[[1L]]
      J <- start[[2L]]
    }
    if (save) states <- vector("list",h$num.iterations)
    for (j in seq_len(h$num.iterations)) {
      phi <- level(slope)
      anchor <- (y-phi)/n
      v <- if (separate) phi else y-phi
      if (length(cases))
        Jphi <- integrate.cases(J,anchor[cases])
      part <- W(v,cases=cases,J=if (length(cases)) Jphi,sign=if (separate) 1 else -1)
      r <- if (separate) initial[[1L]]-part[[1L]] else part[[1L]]
      Jr <- if (separate) initial[[2L]]-part[[2L]] else part[[2L]]
      if (save) states[[j]] <- list(v=v,r=r,anchor=anchor)
      update <- A(r,cases=cases,J=Jr)
      slope <- slope + ctl$constant*update[[1L]]
      J <- J + ctl$constant*update[[2L]]
    }
    phi <- level(slope)
    anchor <- (y-phi)/n
    evaluated <- if (same) phi else as.numeric(integrate.at(matrix(slope[tr],ncol=1L)))+mean(y)
    if (save)
      return(list(states=states,anchor=anchor,evaluated=evaluated,slope=slope,source=source))
    training <- J[tr,,drop=FALSE]
    Jlevel <- if (length(cases)) integrate.cases(training,anchor[cases]) else training
    Je <- if (same) Jlevel else if (!length(cases)) matrix(0,length(at),0L) else
      sweep(integrate.at(training),2L,anchor[cases],"+")
    list(level=list(value=evaluated,scores=Je),
         slope=if (!anyNA(ev)) list(value=slope[ev],scores=J[ev,,drop=FALSE]),
         training.level=list(value=phi,scores=Jlevel),
         training.slope=list(value=slope[tr],scores=training))
  }
  forward <- function(cases) {
    if (length(cases) <= 512L) return(propagate(cases))
    # Only explicit callers of the internal score API assemble every column.
    out <- NULL
    for (i in .np_iv_chunks(seq_along(cases))) {
      a <- propagate(cases[i])
      if (is.null(out)) out <- lapply(a,function(v)
        if (!is.null(v)) list(value=v$value,scores=matrix(0,length(v$value),length(cases))))
      for (name in names(a)) if (!is.null(a[[name]])) out[[name]]$scores[,i] <- a[[name]]$scores
    }
    out
  }
  reverse <- function(gradient) {
    if (gradient && anyNA(ev)) stop("A supplied direct IV slope requires the original training sites.", call. = FALSE)
    state <- propagate(integer(),TRUE)
    m <- length(at)
    scores <- matrix(0,m,n)
    for (i in .np_iv_chunks(seq_len(m),128L)) {
      b <- length(i)
      unit <- matrix(0,m,b)
      unit[cbind(i,seq_along(i))] <- 1
      load <- if (gradient) matrix(0,b,n) else t(integrate.at(unit,transpose=TRUE))
      J <- if (gradient) matrix(0,b,n) else matrix(state$anchor,b,n,byrow=TRUE)
      weight.y <- matrix(0,b,n)
      target <- function(load) {
        if (length(sites)>n) load <- cbind(load,matrix(0,b,length(sites)-n))
        if (gradient) {
          idx <- cbind(seq_len(b),ev[i])
          load[idx] <- load[idx]+1
        }
        load
      }
      for (step in rev(state$states)) {
        a <- A(step$r,left=target(load))
        r <- ctl$constant*a[[1L]]
        part <- W(step$v,left=r)
        J <- J + ctl$constant*a[[2L]] + (if (separate) -part[[2L]] else part[[2L]])
        if (separate) weight.y <- weight.y+r
        weight <- -part[[1L]]
        J <- J+outer(rowSums(weight),step$anchor)
        load <- load+t(integrate(t(weight),transpose=TRUE))
      }
      if (!fixed) {
        first <- Z(state$source,1L,left=target(load))
        J <- J+first[[2L]]
        if (nested) weight.y <- weight.y+first[[1L]]
      }
      if (nested || separate) J <- J + S(y,left=weight.y)[[2L]]
      scores[i,] <- J
    }
    list(value=if (gradient) state$slope[ev] else state$evaluated, scores=scores)
  }
  list(forward=forward,reverse=reverse)
}

.np_iv_direct_scores <- function(s, at, cases = seq_along(s$response), need.slope = TRUE, training.rows=NULL) {
  .np_iv_direct_path(s, at, need.slope, training.rows)$forward(cases)
}

.np_iv_direct_variance <- function(s, fit, cases) {
  at <- if (is.null(s$grid$zeval)) as.data.frame(s$design$z)[[1L]] else as.data.frame(s$grid$zeval)[[1L]]
  path <- .np_iv_direct_path(s, at)
  # Retain one bounded block of case directions per rank.
  width <- 512L
  blocks <- if (length(cases)) split(cases, (seq_along(cases) - 1L) %/% width) else list(integer())
  total <- NULL
  for (block in blocks) {
    raw <- path$forward(block)
    targets <- list(phi = raw$training.level, phi.prime = raw$training.slope)
    if (!is.null(s$grid$zeval)) {
      targets$phi.prime.eval <- raw$slope
      targets$phi.eval <- raw$level
    }
    variances <- lapply(names(targets), function(name) {
      target <- targets[[name]]
      if (name != "phi.eval" && !.np_iv_if_match(target$value, fit[[name]])) {
        stop("Direct IV influence calculation could not reproduce the fitted ", name, call. = FALSE)
      }
      value <- rowSums(target$scores^2)
      if (any(!is.finite(value))) stop("Direct IV case contributions are nonfinite.", call. = FALSE)
      value
    })
    names(variances) <- names(targets)
    total <- if (is.null(total)) variances else Map(`+`, total, variances)
  }
  list(variance = total, evaluated.level = if (!is.null(s$grid$zeval)) raw$level$value)
}

.np_iv_direct_fit_se <- function(fit) {
  s <- .np_iv_tuning(fit, "npregivderiv")
  out <- .np_iv_direct_fit_variance(s, fit)
  if (!is.null(out$evaluated.level)) fit$phi.eval <- out$evaluated.level
  for (name in names(out$variance)) {
    value <- sqrt(out$variance[[name]])
    attributes(value) <- attributes(fit[[name]])
    fit[[paste0(name, ".se")]] <- value
  }
  fit$se <- TRUE
  fit
}

se.npregivderiv <- function(x) {
  value <- x[["phi.se"]]
  if (is.null(value)) {
    stop("Direct IV standard errors were not computed. Refit with npregivderiv(npregivderivbw(fit), se = TRUE).", call. = FALSE)
  }
  .np_iv_restore_omit(x, value)
}

.np_iv_direct_fit_variance <- function(s, fit) {
  together <- .npRmpi_autodispatch_in_context() || .npRmpi_manual_bcast_in_context() ||
    .npRmpi_autodispatch_called_from_bcast()
  cases <- seq_along(s$response)
  if (!together) {
    return(.np_iv_direct_variance(s, fit, cases))
  }
  comm <- 1L
  rank <- mpi.comm.rank(comm)
  size <- mpi.comm.size(comm)
  owned <- cases[(cases - 1L) %% size == rank]
  local <- tryCatch(.np_plot_with_local_compiled_eval(.np_iv_direct_variance(s, fit, owned)), error = identity)
  failed <- mpi.allreduce(if (inherits(local, "error")) rank else size, type = 1L, op = "min", comm = comm)
  if (failed < size) {
    message <- if (rank == failed) conditionMessage(local)
    received <- mpi.bcast.Robj(message, rank = failed, comm = comm)
    stop(if (rank == failed) message else received, call. = FALSE)
  }
  local$variance <- lapply(local$variance, function(v) mpi.allreduce(v, type = 2L, op = "sum", comm = comm))
  local
}

.np_iv_direct_plot_chunk <- function(task, s, at, slope, expected, by.site, training, training.rows=NULL) {
  previous <- options(npRmpi.autodispatch.context = TRUE)
  on.exit(options(previous), add = TRUE)
  .np_plot_with_local_compiled_eval({
    index <- seq.int(task$start, length.out = task$bsz)
    if (!is.null(s[["selection"]])) {
      z <- as.data.frame(s$design$z)[[1L]]
      target <- if (by.site) at[index] else if (training) z else at
      cases <- if (by.site) seq_along(z) else index
      rows <- if (by.site) training.rows[index] else training.rows
      b <- .np_iv_ad_plot_cases(s,target,slope,training,rows,cases)
      ord <- if (training) order(z) else seq_along(target)
      goal <- if (by.site) expected[index] else expected
      if (!.np_iv_if_match(b$value[ord],goal))
        stop("Direct IV case weights could not reproduce the plotted values")
      if (by.site) b$scores else t(b$scores[ord,,drop=FALSE])
    } else if (by.site) {
      path <- .np_iv_direct_path(s, at[index], need.slope = slope, training.rows=training.rows[index])
      result <- path$reverse(slope)
      if (!.np_iv_if_match(result$value, expected[index])) {
        stop("Direct IV influence calculation could not reproduce this displayed target.", call. = FALSE)
      }
      result$scores
    } else {
      z <- as.data.frame(s$design$z)[[1L]]
      raw <- .np_iv_direct_scores(s, if (training) z else at, index, need.slope = slope, training.rows=training.rows)
      value <- if (slope) raw$slope else raw$level
      ord <- if (training) order(z) else seq_along(at)
      if (!.np_iv_if_match(value$value[ord], expected)) {
        stop("Direct IV influence calculation could not reproduce this displayed target.", call. = FALSE)
      }
      t(value$scores[ord, , drop = FALSE])
    }
  })
}

.np_iv_direct_plot_scores <- function(s, spec) {
  n <- length(s$response)
  at <- spec$curve.args$x
  by.site <- isTRUE(spec$evaluated) && length(at) <= n / 4
  work <- if (by.site) length(at) else n
  workers <- .npRmpi_bootstrap_worker_count(comm = 1L)
  chunk <- max(1L, as.integer(ceiling(work / (workers + 1L))))
  if (!by.site) chunk <- min(chunk, max(1L, as.integer(262144L / n)))
  label <- "Evaluating direct IV case contributions"
  .npRmpi_bootstrap_fanout_enabled(n = n, B = work, chunk.size = chunk, what = label)
  tasks <- .npRmpi_bootstrap_chunk_tasks(work, chunk, with.seeds = FALSE)
  # A one-site panel still sends a random transport tag. Its scores
  # are deterministic. Restore the caller's RNG even on a failed task.
  if (length(tasks)==1L) {
    rng <- .np_rng_scope_capture(uniform.only=TRUE)
    on.exit(.np_rng_scope_restore(rng),add=TRUE)
  }
  M <- .npRmpi_bootstrap_run_fanout(tasks, .np_iv_direct_plot_chunk,
    ncol.out = if (by.site) n else length(at),
    what = label, progress.label = label, profile.where = "mpi.applyLB:direct-iv-case-scores",
    s = s, at = at, slope = spec$gradients, expected = spec$curve.args$y, by.site = by.site, training = !isTRUE(spec$evaluated), training.rows=spec[["training.rows"]],
    progress.unit = if (by.site) "site" else "case"
  )
  list(value = spec$curve.args$y, scores = if (by.site) M else t(M))
}

.np_iv_direct_band_spec <- function(x, gradients, overlay, rug, graphics, neval) {
  spec <- .np_iv_plot_spec(x, "npregivderiv", gradients, overlay, rug, graphics)
  if (is.null(neval)) {
    return(spec)
  }
  n <- .np_iv_validate_integer(neval, "neval", 1L)
  s <- .np_iv_tuning(x, "npregivderiv")
  z <- as.data.frame(s$design$z)[[1L]]
  at <- if (n == 1L) stats::median(z) else seq(min(z), max(z), length.out = n)
  spec$evaluated <- TRUE
  spec$curve.args$x <- at
  spec$curve.args$y <- as.numeric(npregivderivhat(s,
    zeval = at, s = as.integer(spec$gradients),
    y = s$response, output = "apply"
  ))
  spec
}
