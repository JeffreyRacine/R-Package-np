# Complete-case derivatives at fixed smoothing and regularization settings.
# Column i is the derivative with respect to the multiplicity of case i at
# unit multiplicities. Row cross-products give the empirical HC0 covariance.
.np_iv_if_stage <- function(x, at, h, degree) {
  if (length(h) != 1L || !is.finite(h) || h <= 0)
    stop("IV inference requires a positive finite stage bandwidth", call. = FALSE)
  dx <- outer(at, x, function(a, b) b - a)
  kernel <- exp(-0.5 * (dx / h)^2)
  mass <- rowSums(kernel)
  if (any(!is.finite(mass) | mass <= .Machine$double.xmin))
    stop("IV inference encountered a site without resolved kernel mass", call. = FALSE)
  weight <- kernel / mass
  mean.dx <- rowSums(weight * dx)
  centered <- dx - mean.dx
  if (degree == 0L) {
    level <- weight
    slope <- weight * centered / h^2
  } else {
    variance <- rowSums(weight * centered^2)
    if (any(!is.finite(variance) | variance <= .Machine$double.eps * rowSums(weight * dx^2)))
      stop("IV inference cannot resolve the local linear fit at every requested site", call. = FALSE)
    slope <- weight * centered / variance
    level <- weight - mean.dx * slope
  }
  .np_iv_if_scalar_rows(level, slope, x, at, degree)
}

.np_iv_if_scalar_rows <- function(level, slope, x, at, degree) {
  force(level); force(slope); force(x); force(at); force(degree)
  score <- function(v, gradient = FALSE, cases = seq_along(v)) {
    fitted <- drop(level %*% v)
    residual <- rep(v[cases], each = length(at)) - fitted
    if (degree == 1L) {
      difference <- outer(at, x[cases], function(a, b) b - a)
      residual <- residual - difference * drop(slope %*% v)
    }
    # Full donor order is common in serial fits and small-panel pullbacks.
    # Subset only when the caller actually requested different columns.
    full <- identical(cases, seq_along(v))
    if (!gradient) return((if (full) level else level[, cases, drop=FALSE]) * residual)
    ans <- (if (full) slope else slope[, cases, drop=FALSE]) * residual
    if (degree == 0L)
      ans <- ans - (if (full) level else level[, cases, drop=FALSE]) * drop(slope %*% v)
    ans
  }
  rows <- function(derivative) if (derivative) slope else level
  list(level = level, rows = rows, score = score)
}

.np_iv_if_tikh <- function(s, train, eval, shared=NULL) {
  h <- s$path
  y <- as.numeric(s$response)
  if (is.null(shared)) {
    S <- train("w", h$bw.E.y.w)
    W <- train("w", h$bw.E.phi.w)
    Z <- train("z", h$bw.E.E.phi.w.z)
    solved <- .np_iv_if_factor(W$level,Z$level,S$level %*% y,h$alpha.iter)
    a <- solved$a
    phi <- drop(Z$level %*% a)
    shared <- list(factor=solved$factor, a=a, phi=phi, W=W$level,
      instrument=S$score(y) - W$score(phi), structural=Z$score(a))
    rm(S, W, Z, solved)
  }
  factor <- shared$factor
  a <- shared$a
  evaluate <- function(at, gradient, training = FALSE, left = NULL, training.rows = NULL) {
    G <- eval(at, h$bw.E.E.phi.w.z)
    target <- G$rows(gradient)
    direct <- G$score(a, gradient)
    if (!is.null(left)) {
      target <- left %*% target
      direct <- left %*% direct
    }
    adjoint <- qr.qy(factor, backsolve(factor$qr, t(target)[factor$pivot, , drop = FALSE], transpose = TRUE))
    scores <- direct + crossprod(adjoint, shared$instrument) -
      (crossprod(adjoint, shared$W) %*% shared$structural)
    list(value = drop(target %*% a), scores = scores)
  }
  attr(evaluate, "shared") <- shared
  attr(evaluate, "training") <- shared$phi
  evaluate
}

.np_iv_if_landweber <- function(s, train, eval, shared=NULL) {
  h <- s$path
  y <- as.numeric(s$response)
  cstep <- s$controls$constant
  nested <- identical(s$controls$start.from, "EEywz")
  smooth <- s$controls$smooth.residuals
  given <- s$controls$starting.values
  fixed <- !is.null(given)
  initial <- train("w", h$bw.E.y.w)
  eyw <- initial(y)[[1L]]
  source <- if (nested) eyw else y
  start <- if (!fixed) train("z", h$bw.E.y.z)
  N <- h$norm.index
  if (is.null(shared)) {
    state <- if (fixed) as.numeric(given) else start(source)[[1L]]
    stages <- vector("list", N)
    for (j in seq_len(N)) {
      W <- train("w", h$bw.resid.w[j, ])
      Z <- train("z", h$bw.resid.fitted.w.z[j, ])
      input <- if (smooth) y - state else state
      residual <- if (smooth) W(input)[[1L]] else eyw - W(input)[[1L]]
      stages[[j]] <- list(input=input, residual=residual)
      state <- state + cstep * Z(residual)[[1L]]
    }
    shared <- list(stages=stages, state=state)
  }
  stages <- shared$stages
  # Pull each requested functional back through the training states. This
  # avoids pushing n right-hand sides through every update for a small grid.
  evaluate <- function(at, gradient, training = FALSE, left = NULL, training.rows = NULL) {
    m <- if (is.null(left)) NROW(at) else nrow(left)
    if (m > 128L) {
      scores <- matrix(0,m,length(y))
      value <- numeric(m)
      for (i in .np_iv_chunks(seq_len(m),128L)) {
        part <- if (is.null(left)) {
          index <- if (is.null(training.rows)) i else training.rows[i]
          evaluate(as.data.frame(at)[i,,drop=FALSE],gradient,training,training.rows=index)
        } else evaluate(at,gradient,training,left[i,,drop=FALSE],training.rows)
        scores[i,] <- part$scores
        value[i] <- part$value
      }
      return(list(value=value,scores=scores))
    }
    target <- function(bw,v)
      .np_iv_pull(eval(at,bw),v,gradient,NROW(at),left)
    adj <- initial.adj <- matrix(0,m,length(y))
    if (fixed && training && !gradient) {
      level <- if (is.null(training.rows)) as.numeric(given) else as.numeric(given)[training.rows]
      value <- if (is.null(left)) level else drop(left %*% level)
      scores <- adj
    } else {
      v <- if (fixed) as.numeric(given) else source
      init <- target(h$bw.E.y.z,v)
      value <- drop(init[[1L]] %*% v)
      scores <- init[[2L]]
      if (!fixed && nested) initial.adj <- init[[1L]]
    }
    for (j in rev(seq_len(N))) {
      stage <- stages[[j]]
      bw <- h$bw.resid.fitted.w.z[j,]
      Z <- train("z",bw)
      W <- train("w",h$bw.resid.w[j,])
      G <- target(bw,stage$residual)
      value <- value + cstep*drop(G[[1L]] %*% stage$residual)
      zpart <- Z(stage$residual,left=adj)
      scores <- scores + cstep*(G[[2L]] + zpart[[2L]])
      a <- cstep*(zpart[[1L]] + G[[1L]])
      wpart <- W(stage$input,left=a)
      scores <- scores + (if (smooth) 1 else -1)*wpart[[2L]]
      if (!smooth) initial.adj <- initial.adj+a
      adj <- adj-wpart[[1L]]
    }
    if (!fixed) {
      init <- start(source,left=adj)
      scores <- scores + init[[2L]]
      if (nested) initial.adj <- initial.adj+init[[1L]]
    }
    if (nested || !smooth) scores <- scores + initial(y,left=initial.adj)[[2L]]
    list(value=value,scores=scores)
  }
  attr(evaluate, "shared") <- shared
  attr(evaluate, "training") <- shared$state
  evaluate
}

.np_iv_if_prepare <- function(s, fit=NULL, cases=NULL, factorize=NULL, shared=NULL, system=NULL, owner=NULL, stages.only=FALSE) {
  z <- as.data.frame(s$design$z)
  w <- as.data.frame(s$design$w)
  if (!is.null(s$design$x)) {
    z <- data.frame(z, s$design$x)
    w <- data.frame(w, s$design$x)
  }
  p <- s$smoothing$degree
  d <- s$dots
  if (!is.null(d$bwtype) && !identical(d$bwtype, "fixed"))
    stop("IV influence calculations require fixed bandwidths", call. = FALSE)
  if (identical(d[["ckerbound"]], "range"))
    stop("IV standard errors require fixed kernel support bounds; the fitted range is sample-dependent", call. = FALSE)
  if (identical(s$method, "Tikhonov") && is.null(d[["ukertype"]]) &&
      any(vapply(c(as.list(z), as.list(w)), function(v) is.factor(v) && !is.ordered(v), logical(1))))
    stop("IV standard errors for categorical Tikhonov smoothing require a resolved stage kernel convention", call. = FALSE)
  # Use the closed form for the usual scalar second-order Gaussian smoother.
  # Other smoothers obtain weights from the same kernel and basis owners as the fit.
  simple <- p %in% 0:1 && !length(setdiff(names(d), c("bwmethod","debug","bw.init","ckertype","ckerorder","bwtype"))) &&
    (is.null(d$ckertype) || identical(d$ckertype, "gaussian")) &&
    (is.null(d$ckerorder) || isTRUE(d$ckerorder == 2L))
  matrix.free <- .np_iv_mf_selected(s)
  if (is.null(owner) && .np_iv_ranked(s)) owner <- .np_iv_rank_owner(p)
  stage <- function(x, at, h) {
    at <- as.data.frame(at)
    if (!is.null(owner)) {
      ranked <- function(points) .np_iv_rank_score_stage(x,points,h,p,owner)
      if (!matrix.free) return(ranked(at))
      return(.np_iv_rank_stream(nrow(x),at,ranked))
    }
    scalar <- simple && ncol(x)==1L && is.numeric(x[[1L]])
    if (matrix.free || s$method == "Landweber-Fridman") {
      build <- function(i) {
        if (scalar) return(.np_iv_if_stage(x[[1L]],at[[1L]][i],h,p))
        .np_iv_if_poly_stage(x,at[i,,drop=FALSE],h,p,d)
      }
      return(.np_iv_stream(nrow(x), nrow(at), build, x[[1L]], at[[1L]], h,
                           if (scalar) p))
    }
    if (scalar)
      return(.np_iv_if_stage(x[[1L]], at[[1L]], h, p))
    .np_iv_if_poly_stage(x, at, h, p, d)
  }
  x <- list(z = z, w = w)
  cache <- new.env(parent = emptyenv())
  train <- function(role, h) {
    if (matrix.free || s$method == "Landweber-Fridman")
      return(stage(x[[role]], x[[role]], h))
    key <- paste(c(role, sprintf("%a", h)), collapse = "/")
    if (!is.null(fit)) {
      old <- cache[[role]]
      if (!is.null(old) && old != key) rm(list=old,envir=cache)
      cache[[role]] <- key
    }
    if (!exists(key, cache, inherits = FALSE))
      cache[[key]] <- stage(x[[role]], x[[role]], h)
    cache[[key]]
  }
  eval <- function(at, h) stage(z, at, h)
  if (stages.only) return(list(train=train, evaluate=eval))
  if (identical(s$method,"Tikhonov")) {
    group <- if (is.null(shared)) .np_iv_profile_primal(s) else
      if (!is.null(shared$profiles)) shared
    if (!is.null(group)) return(.np_iv_profile_influence(s,group,
      if (is.null(cases)) seq_along(s$response) else cases,fit))
  }
  if (matrix.free) {
    if (!is.null(fit)) {
      if (is.null(shared)) shared <- .np_iv_mf_primal(s, train, system)
      return(.np_iv_if_forward(s,train,eval,fit,cases,factorize,shared))
    }
    return(.np_iv_mf_evaluator(s,train,eval,shared))
  }
  if (!is.null(fit)) return(.np_iv_if_forward(s, train, eval, fit, cases, factorize))
  if (identical(s$method, "Tikhonov")) {
    # Its evaluator closes over the prepared system and never revisits
    # the original training stages. Landweber revisits them in reverse.
    evaluator <- .np_iv_if_tikh(s, train, eval, shared)
    rm(list = ls(cache, all.names = TRUE), envir = cache)
    return(evaluator)
  }
  .np_iv_if_landweber(s, train, eval, shared)
}

# Differentiate the 2SLS fit to the structural residuals at the observed
# dictionary and coordinate settings. The first-stage projection also moves.
.np_iv_if_correct <- function(s, at, gradient, pilot, raw, calculate, training) {
  Z <- .np_iv_plot_columns(s$design$z, s$design$x)
  W <- .np_iv_plot_columns(s$design$w, s$design$x)
  P <- .np_iv_plot_dictionary(Z, pilot$z)
  Q <- .np_iv_plot_dictionary(W, pilot$w)
  E <- .np_iv_plot_dictionary(as.data.frame(at), pilot$z, as.integer(gradient))
  first <- qr(Q)
  if (first$rank < ncol(Q)) stop("IV correction instrument dictionary lacks rank", call. = FALSE)
  H <- qr.fitted(first, P)
  projected <- qr(H)
  if (projected$rank < ncol(P)) stop("IV moments do not identify the correction dictionary", call. = FALSE)
  r <- as.numeric(s$response) - as.numeric(training)
  beta <- qr.coef(projected, r)
  residual <- drop(r - P %*% beta)
  J <- calculate(Z, FALSE, training = TRUE, left = t(H))
  if (!.np_iv_if_match(J$value, crossprod(H,training)))
    stop("IV inference could not reproduce the training curve in its residual moments", call. = FALSE)
  moment <- t(H * residual + (P - H) * qr.fitted(first, residual)) - J$scores
  # H'H = H'P. Reuse the triangular factor of H for the two solves.
  R <- qr.R(projected)
  pivot <- projected$pivot
  coef.scores <- matrix(0, nrow(moment), ncol(moment))
  coef.scores[pivot, ] <- backsolve(R, forwardsolve(t(R), moment[pivot, , drop = FALSE]))
  list(value = drop(raw$value + E %*% beta), scores = raw$scores + E %*% coef.scores)
}

# A degree-zero Landweber fit can retain a slope from its last update while
# returning the level at an earlier update. Equal values on one response do
# not establish equality of the two influence maps.
.np_iv_if_last_slope <- function(s, fit) {
  identical(s$method, "Landweber-Fridman") && isTRUE(s$smoothing$degree == 0L) &&
    isTRUE(fit[["norm.index"]] < length(fit[["norm.stop"]])) &&
    !identical(fit[["iv.record"]][["reported.slope.index"]], fit[["norm.index"]])
}

.np_iv_if_match <- function(value, reference) {
  length(value) == length(reference) && all(is.finite(value)) &&
    all(is.finite(reference)) && all(abs(value - as.numeric(reference)) <= 1e-7 * (1 + abs(reference)))
}

.np_iv_fit_se <- function(fit, system=NULL, owner=NULL) {
  s <- .np_iv_tuning(fit, "npregiv")
  variance <- .np_iv_if_fit_variance(s, fit, system, owner)
  for (name in names(variance)) {
    if (!anyNA(variance[[name]])) fit[[paste0(name, ".se")]] <- sqrt(variance[[name]])
  }
  fit$se <- TRUE
  fit
}

se.npregiv <- function(x) {
  value <- x[["phi.se"]]
  if (is.null(value))
    stop("IV standard errors were not computed. Refit with npregiv(npregivbw(fit), se = TRUE).", call. = FALSE)
  .np_iv_restore_omit(x, value)
}

.np_iv_if_poly_stage <- function(x, at, h, degree, controls) {
  numeric <- vapply(x, is.numeric, logical(1))
  ncon <- sum(numeric)
  p <- if (ncon) max(degree) else 0L
  options <- .np_iv_kernel_dots(controls)
  if (is.null(options$ukertype)) options$ukertype <- "liracine"
  if (is.null(options$okertype)) options$okertype <- "liracine"
  kernel <- function(operator) {
    args <- c(list(txdat=x, exdat=at, bws=h, return.kernel.weights=TRUE), options)
    if (!missing(operator)) args$operator <- operator
    t(matrix(do.call(npksum, args)$kw, nrow(x), nrow(at)))
  }
  K <- kernel()
  mass <- rowSums(K)
  if (any(!is.finite(mass) | mass <= .Machine$double.eps * rowSums(abs(K))))
    stop("IV inference cannot resolve the local kernel mass", call. = FALSE)
  if (!p) {
    L <- K / mass
    rows <- function(g) {
      if (!g) return(L)
      j <- which(numeric)[g]
      op <- rep("normal", ncol(x))
      op[j] <- "derivative"
      D <- kernel(op)/h[j]
      D/mass - L * (rowSums(D)/mass)
    }
    score <- function(v, g=FALSE, cases=seq_along(v)) {
      residual <- rep(v[cases], each=nrow(at)) - drop(L %*% v)
      if (!g) return(L[,cases,drop=FALSE] * residual)
      d <- rows(g)
      d[,cases,drop=FALSE] * residual - L[,cases,drop=FALSE] * drop(d %*% v)
    }
    return(list(level=L, rows=rows, score=score))
  }
  degree.vec <- if (length(degree)==1L) rep.int(p,ncon) else degree
  if (length(degree.vec)!=ncon) stop("Invalid IV case-score degree count")
  X <- .np_iv_level_design(controls,xdat=x,degree=degree.vec)
  inv <- lapply(seq_len(nrow(at)), function(j) {
    gram <- crossprod(X,K[j,] * X)
    if (any(!is.finite(gram)) || rcond(gram) < .Machine$double.eps)
      stop("IV influence requires a resolved, unregularized local polynomial projection", call.=FALSE)
    chol2inv(chol(gram))
  })
  rows <- function(g) {
    derivative <- if(g) .np_iv_partial_orders(ncon, if(g < 0L) 2L else 1L)[,abs(g)]
    E <- .np_iv_level_design(controls,xdat=x,exdat=at,degree=degree.vec,gradient.vec=derivative)
    ans <- K
    for(j in seq_len(nrow(at))) ans[j,] <- K[j,] * drop(X %*% (inv[[j]] %*% E[j,]))
    ans
  }
  level <- rows(FALSE)
  score <- function(v, g=FALSE, cases=seq_along(v)) {
    target <- (if(g) rows(g) else level)[,cases,drop=FALSE]
    for(j in seq_len(nrow(at))) {
      beta <- inv[[j]] %*% crossprod(X,K[j,]*v)
      target[j,] <- target[j,] * (v[cases] - drop(X[cases,,drop=FALSE] %*% beta))
    }
    target
  }
  list(level=level, rows=rows, score=score, X=X, weights=K, inverse=inv)
}
