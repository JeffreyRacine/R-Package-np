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
  score <- function(v, gradient = FALSE) {
    fitted <- drop(level %*% v)
    residual <- rep(v, each = length(at)) - fitted
    if (degree == 1L) residual <- residual - dx * drop(slope %*% v)
    if (!gradient) return(level * residual)
    ans <- slope * residual
    if (degree == 0L) ans <- ans - level * drop(slope %*% v)
    ans
  }
  rows <- function(derivative) if (derivative) slope else level
  list(level = level, rows = rows, score = score)
}

.np_iv_if_tikh <- function(s, train, eval) {
  h <- s$path
  y <- as.numeric(s$response)
  S <- train("w", h$bw.E.y.w)
  W <- train("w", h$bw.E.phi.w)
  Z <- train("z", h$bw.E.E.phi.w.z)
  A <- W$level %*% Z$level
  diag(A) <- diag(A) + h$alpha.iter
  condition <- rcond(A)
  if (!is.finite(condition) || condition < .Machine$double.eps)
    stop("IV inference cannot resolve the fitted Tikhonov system", call. = FALSE)
  factor <- qr(A, LAPACK = TRUE)
  a <- drop(qr.coef(factor, S$level %*% y))
  phi <- drop(Z$level %*% a)
  instrument <- S$score(y) - W$score(phi)
  structural <- Z$score(a)
  upper <- qr.R(factor)
  function(at, gradient, training = FALSE, left = NULL) {
    G <- eval(at, h$bw.E.E.phi.w.z)
    target <- G$rows(gradient)
    direct <- G$score(a, gradient)
    if (!is.null(left)) {
      target <- left %*% target
      direct <- left %*% direct
    }
    adjoint <- qr.qy(factor, forwardsolve(t(upper), t(target)[factor$pivot, , drop = FALSE]))
    scores <- direct + crossprod(adjoint, instrument) -
      (crossprod(adjoint, W$level) %*% structural)
    list(value = drop(target %*% a), scores = scores)
  }
}

.np_iv_if_landweber <- function(s, train, eval) {
  h <- s$path
  y <- as.numeric(s$response)
  cstep <- s$controls$constant
  nested <- identical(s$controls$start.from, "EEywz")
  smooth <- s$controls$smooth.residuals
  given <- s$controls$starting.values
  fixed <- !is.null(given)
  initial <- train("w", h$bw.E.y.w)
  eyw <- drop(initial$level %*% y)
  source <- if (nested) eyw else y
  start <- if (!fixed) train("z", h$bw.E.y.z)
  state <- if (fixed) as.numeric(given) else drop(start$level %*% source)
  N <- h$norm.index
  stages <- vector("list", N)
  for (j in seq_len(N)) {
    W <- train("w", h$bw.resid.w[j, ])
    Z <- train("z", h$bw.resid.fitted.w.z[j, ])
    input <- if (smooth) y - state else state
    residual <- if (smooth) drop(W$level %*% input) else eyw - drop(W$level %*% input)
    stages[[j]] <- list(W = W, Z = Z, input = input, residual = residual)
    state <- state + cstep * drop(Z$level %*% residual)
  }
  # Pull each requested functional back through the training states. This
  # avoids pushing n right-hand sides through every update for a small grid.
  function(at, gradient, training = FALSE, left = NULL) {
    project <- function(x) if (is.null(left)) x else left %*% x
    m <- if (is.null(left)) NROW(at) else nrow(left)
    target <- function(stage) project(stage$rows(gradient))
    adj <- initial.adj <- matrix(0, m, length(y))
    if (fixed && training && !gradient) {
      value <- drop(project(as.numeric(given)))
      scores <- adj
    } else {
      start.eval <- eval(at, h$bw.E.y.z)
      v <- if (fixed) as.numeric(given) else source
      value <- drop(target(start.eval) %*% v)
      scores <- project(start.eval$score(v, gradient))
      if (!fixed && nested) initial.adj <- target(start.eval)
    }
    for (j in rev(seq_len(N))) {
      stage <- stages[[j]]
      G <- eval(at, h$bw.resid.fitted.w.z[j, ])
      value <- value + cstep * drop(target(G) %*% stage$residual)
      scores <- scores + cstep * (project(G$score(stage$residual, gradient)) +
          adj %*% stage$Z$score(stage$residual))
      a <- cstep * (adj %*% stage$Z$level + target(G))
      sign <- if (smooth) 1 else -1
      scores <- scores + sign * (a %*% stage$W$score(stage$input))
      if (!smooth) initial.adj <- initial.adj + a
      adj <- adj - a %*% stage$W$level
    }
    if (!fixed) {
      scores <- scores + adj %*% start$score(source)
      if (nested) initial.adj <- initial.adj + adj %*% start$level
    }
    if (nested || !smooth) scores <- scores + initial.adj %*% initial$score(y)
    list(value = value, scores = scores)
  }
}

.np_iv_if_prepare <- function(s) {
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
  if (identical(s$method, "Tikhonov") &&
      any(vapply(c(as.list(z),as.list(w)), is.factor, logical(1))))
    stop("IV standard errors for categorical Tikhonov smoothing require a resolved stage kernel convention", call. = FALSE)
  # Use the closed form for the usual scalar second-order Gaussian smoother.
  # Other smoothers obtain weights from the same kernel and basis owners as the fit.
  simple <- p %in% 0:1 && !length(setdiff(names(d), c("bwmethod","debug","bw.init","ckertype","ckerorder","bwtype"))) &&
    (is.null(d$ckertype) || identical(d$ckertype, "gaussian")) &&
    (is.null(d$ckerorder) || isTRUE(d$ckerorder == 2L))
  stage <- function(x, at, h) {
    at <- as.data.frame(at)
    if (simple && ncol(x)==1L && is.numeric(x[[1L]]))
      return(.np_iv_if_stage(x[[1L]], at[[1L]], h, p))
    .np_iv_if_poly_stage(x, at, h, p, d)
  }
  x <- list(z = z, w = w)
  cache <- new.env(parent = emptyenv())
  train <- function(role, h) {
    key <- paste(c(role, sprintf("%a", h)), collapse = "/")
    if (!exists(key, cache, inherits = FALSE))
      cache[[key]] <- stage(x[[role]], x[[role]], h)
    cache[[key]]
  }
  eval <- function(at, h) stage(z, at, h)
  if (identical(s$method, "Tikhonov")) .np_iv_if_tikh(s, train, eval)
  else .np_iv_if_landweber(s, train, eval)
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

.np_iv_if_match <- function(value, reference) {
  length(value) == length(reference) && all(is.finite(value)) &&
    all(is.finite(reference)) && all(abs(value - as.numeric(reference)) <= 1e-7 * (1 + abs(reference)))
}

.np_iv_fit_se <- function(fit) {
  s <- .np_iv_tuning(fit, "npregiv")
  calculate <- .np_iv_if_prepare(s)
  # Treat row coordinates as fixed evaluation points. An explicitly supplied
  # initial level belongs to its own training row, even at tied coordinates.
  collect <- function(at, gradient, training, ref) {
    if (is.null(ref)) return(NULL)
    a <- calculate(at, gradient, training = training)
    if (!.np_iv_if_match(a$value, ref)) {
      if (gradient) return(NULL)
      stop("IV influence calculation could not reproduce the fitted level", call. = FALSE)
    }
    se <- sqrt(rowSums(a$scores^2))
    if (any(!is.finite(se))) stop("IV case contributions are nonfinite", call. = FALSE)
    attributes(se) <- attributes(ref)
    se
  }
  targets <- function(z, x, training, level, gradient) {
    at <- as.data.frame(z)
    if (!is.null(x)) at <- data.frame(at,x)
    ncon <- sum(vapply(at,is.numeric,logical(1)))
    se <- collect(at, FALSE, training, level)
    slope <- NULL
    if (!is.null(gradient) && ncon) {
      parts <- lapply(seq_len(ncol(as.matrix(gradient))), function(j)
        collect(at, j, training, as.matrix(gradient)[,j]))
      if (all(lengths(parts) == nrow(at))) {
        slope <- do.call(cbind,parts)
        dimnames(slope) <- dimnames(as.matrix(gradient))
      }
    }
    list(level = se, slope = slope)
  }
  v <- targets(s$design$z,s$design$x,TRUE,fit[["phi"]],fit[["phi.deriv.1"]])
  fit$phi.se <- v$level
  fit$phi.deriv.1.se <- v$slope
  if (!is.null(s$grid$zeval) || !is.null(s$grid$xeval)) {
    at <- if(is.null(s$grid$zeval)) s$design$z else s$grid$zeval
    ex <- if(is.null(s$grid$xeval)) s$design$x else s$grid$xeval
    v <- targets(at,ex,FALSE,fit[["phi.eval"]],fit[["phi.deriv.eval.1"]])
    fit$phi.eval.se <- v$level
    fit$phi.deriv.eval.1.se <- v$slope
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
  p <- if (ncon) degree else 0L
  options <- controls[setdiff(names(controls), c("bwmethod", "debug", "bw.init"))]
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
    score <- function(v, g=FALSE) {
      residual <- rep(v, each=nrow(at)) - drop(L %*% v)
      if (!g) return(L * residual)
      d <- rows(g)
      d * residual - L * drop(d %*% v)
    }
    return(list(level=L, rows=rows, score=score))
  }
  degree.vec <- rep.int(p, ncon)
  X <- W.lp(xdat=x, degree=degree.vec)
  inv <- lapply(seq_len(nrow(at)), function(j) {
    gram <- crossprod(X,K[j,] * X)
    if (rcond(gram) < .Machine$double.eps || any(!is.finite(gram)))
      stop("IV influence requires a resolved, unregularized local polynomial projection", call.=FALSE)
    chol2inv(chol(gram))
  })
  rows <- function(g) {
    derivative <- if(g) .np_iv_partial_orders(ncon,1L)[,g]
    E <- W.lp(xdat=x,exdat=at,degree=degree.vec,gradient.vec=derivative)
    ans <- K
    for(j in seq_len(nrow(at))) ans[j,] <- K[j,] * drop(X %*% (inv[[j]] %*% E[j,]))
    ans
  }
  level <- rows(FALSE)
  score <- function(v, g=FALSE) {
    target <- if(g) rows(g) else level
    for(j in seq_len(nrow(at))) {
      beta <- inv[[j]] %*% crossprod(X,K[j,]*v)
      target[j,] <- target[j,] * (v - drop(X %*% beta))
    }
    target
  }
  list(level=level, rows=rows, score=score)
}
