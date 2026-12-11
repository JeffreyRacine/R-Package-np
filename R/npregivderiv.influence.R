# A local regression contributes its fitted row times its within-window
# residual. Normalized-kernel slopes additionally differentiate that row.
.np_iv_direct_stage <- function(x, at, bw, need.slope = FALSE) {
  x <- as.data.frame(x)
  at <- as.data.frame(at)
  numeric <- vapply(x, is.numeric, logical(1))
  nc <- sum(numeric)
  h <- bw$bandwidth$x
  degree <- switch(bw$regtype,
    lc = 0L,
    ll = 1L,
    lp = bw$degree
  )
  if (!nc) degree <- 0L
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
    controls <- unclass(bw)[c("ckertype", "ckerorder", "ukertype", "okertype", "ckerbound")]
    if (identical(bw$ckerbound, "fixed")) controls <- c(controls, unclass(bw)[c("ckerlb", "ckerub")])
    weights <- do.call(npksum, c(list(bws = h, txdat = x, exdat = at, return.kernel.weights = TRUE), controls))
    K <- t(matrix(weights$kw, nrow(x), nrow(at)))
    X <- W.lp(
      xdat = x, degree = rep_len(degree, nc), basis = if (bw$regtype == "ll") "glp" else bw$basis,
      bernstein.basis = isTRUE(bw$bernstein.basis)
    )
    inverse <- lapply(seq_len(nrow(at)), function(j) {
      gram <- crossprod(X, K[j, ] * X)
      if (any(!is.finite(gram)) || rcond(gram) < .Machine$double.eps) {
        stop("Direct IV uncertainty requires a resolved local regression at every requested site.", call. = FALSE)
      }
      solve(gram)
    })
    E <- W.lp(
      xdat = x, exdat = at, degree = rep_len(degree, nc), basis = if (bw$regtype == "ll") "glp" else bw$basis,
      bernstein.basis = isTRUE(bw$bernstein.basis)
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
  defaults <- all(names(controls) %in% c("ckertype", "ckerorder", "ckerbound", "bwtype")) &&
    (is.null(controls$ckertype) || controls$ckertype == "gaussian") &&
    (is.null(controls$ckerorder) || controls$ckerorder == 2L) &&
    (is.null(controls$ckerbound) || controls$ckerbound == "none")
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
    rows <- A[, cases, drop = FALSE]
    direct <- if (defaults) {
      sweep(rows, 2L, v[cases] - mean(v), "*")
    } else {
      CF[, cases, drop = FALSE] * mean(v) + sweep(rows, 2L, v[cases], "*")
    }
    direct - weight[, cases, drop = FALSE] * a
  }
  list(rows = A, score = score)
}

# Build each frozen smoothing stage and the primal states once. A case
# block differentiates that same returned path without a bandwidth search.
.np_iv_direct_path <- function(s, at, need.slope = TRUE) {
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
  h <- s$path
  if (nested || separate) {
    S <- .np_iv_direct_stage(w, w, h$E.y.w)
    eyw <- drop(S$level %*% y)
  }
  if (!fixed) {
    Z <- .np_iv_direct_stage(data.frame(z), data.frame(z = sites), h$E.y.z, TRUE)
    source <- if (nested) eyw else y
    G <- Z$rows(TRUE)
    slope <- drop(G %*% source)
  } else {
    if (need.slope && anyNA(ev)) stop("A supplied direct IV slope requires the original training sites.", call. = FALSE)
    slope <- as.numeric(ctl$starting.values)
  }
  A <- .np_iv_direct_adjoint(z, sites, h$marginal, s$dots)
  W <- .np_iv_direct_stage(w, w, h$residual.w)
  integrate <- .np_iv_integrator(z)
  integrate.at <- if (same) integrate else .np_iv_grid_integrator(z, at)
  level <- function() as.numeric(integrate(matrix(slope[tr], ncol = 1L))) + mean(y)
  states <- vector("list", h$num.iterations)
  for (j in seq_along(states)) {
    phi <- level()
    v <- if (separate) phi else y - phi
    r <- drop(W$level %*% v)
    if (separate) r <- eyw - r
    states[[j]] <- list(v = v, r = r, anchor = (y - phi) / n)
    slope <- slope + ctl$constant * drop(A$rows %*% r)
  }
  phi <- level()
  anchor <- (y - phi) / n
  evaluated <- if (same) phi else as.numeric(integrate.at(matrix(slope[tr], ncol = 1L))) + mean(y)
  forward <- function(cases) {
    if (nested || separate) Jy <- S$score(y, FALSE, cases)
    J <- if (fixed) matrix(0, n, length(cases)) else Z$score(source, TRUE, cases)
    if (nested) J <- J + G %*% Jy
    for (state in states) {
      Jphi <- sweep(integrate(J[tr, , drop = FALSE]), 2L, state$anchor[cases], "+")
      Jr <- W$score(state$v, FALSE, cases)
      if (separate) Jr <- Jy - Jr
      Jr <- Jr - W$level %*% Jphi
      J <- J + ctl$constant * (A$score(state$r, cases) + A$rows %*% Jr)
    }
    Jlevel <- sweep(integrate(J[tr, , drop = FALSE]), 2L, anchor[cases], "+")
    Je <- if (same) Jlevel else sweep(integrate.at(J[tr, , drop = FALSE]), 2L, anchor[cases], "+")
    list(
      level = list(value = evaluated, scores = Je),
      slope = if (!anyNA(ev)) list(value = slope[ev], scores = J[ev, , drop = FALSE]),
      training.level = list(value = phi, scores = Jlevel),
      training.slope = list(value = slope[tr], scores = J[tr, , drop = FALSE])
    )
  }
  # A small evaluation grid needs only a few adjoint rows. Carry its
  # coefficients backwards through the training integral and residuals.
  reverse <- function(gradient) {
    m <- length(at)
    if (gradient && anyNA(ev)) stop("A supplied direct IV slope requires the original training sites.", call. = FALSE)
    load <- if (gradient) matrix(0, m, n) else t(integrate.at(diag(m), transpose = TRUE))
    J <- if (gradient) matrix(0, m, n) else matrix(anchor, m, n, byrow = TRUE)
    weight.y <- matrix(0, m, n)
    for (i in rev(seq_along(states))) {
      state <- states[[i]]
      a <- A$score(state$r, tr)
      r <- load %*% A$rows[tr, , drop = FALSE]
      contribution <- load %*% a[tr, , drop = FALSE]
      if (gradient) {
        r <- r + A$rows[ev, , drop = FALSE]
        contribution <- contribution + a[ev, , drop = FALSE]
      }
      r <- ctl$constant * r
      residual <- r %*% W$score(state$v, FALSE, tr)
      J <- J + ctl$constant * contribution + (if (separate) -residual else residual)
      if (separate) weight.y <- weight.y + r
      level.weight <- -r %*% W$level
      J <- J + outer(rowSums(level.weight), state$anchor)
      load <- load + t(integrate(t(level.weight), transpose = TRUE))
    }
    if (!fixed) {
      js <- Z$score(source, TRUE, tr)
      J <- J + load %*% js[tr, , drop = FALSE]
      if (gradient) J <- J + js[ev, , drop = FALSE]
      if (nested) {
        weight.y <- weight.y + load %*% G[tr, , drop = FALSE]
        if (gradient) weight.y <- weight.y + G[ev, , drop = FALSE]
      }
    }
    if (nested || separate) J <- J + weight.y %*% S$score(y, FALSE, tr)
    list(value = if (gradient) slope[ev] else evaluated, scores = J)
  }
  list(forward = forward, reverse = reverse)
}

.np_iv_direct_variance <- function(s, fit, cases) {
  at <- if (is.null(s$grid$zeval)) as.data.frame(s$design$z)[[1L]] else as.data.frame(s$grid$zeval)[[1L]]
  path <- .np_iv_direct_path(s, at)
  # Limit the temporary training-by-case score matrices, while reusing
  # all primal states and smoother setup across the blocks.
  width <- max(1L, as.integer(262144L / length(s$response)))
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
  .np_iv_direct_variance(s, fit, seq_along(s$response))
}

.np_iv_direct_plot_scores <- function(s, spec) {
  slope <- spec$gradients
  at <- spec$curve.args$x
  training <- !isTRUE(spec$evaluated)
  z <- as.data.frame(s$design$z)[[1L]]
  p <- .np_iv_direct_path(s, if (training) z else at, need.slope = slope)
  if (!training && length(at) <= length(z) / 4) {
    return(p$reverse(slope))
  }
  # The saved covariance process needs the grid-by-case matrix, but
  # training intermediates only need a bounded number of case columns.
  width <- max(1L, as.integer(262144L / length(z)))
  index <- seq_along(z)
  blocks <- split(index, (index - 1L) %/% width)
  J <- matrix(0, length(at), length(z))
  ord <- if (training) order(z) else seq_along(at)
  for (cases in blocks) {
    raw <- p$forward(cases)
    value <- if (slope) raw$slope else raw$level
    J[, cases] <- value$scores[ord, , drop = FALSE]
  }
  list(value = value$value[ord], scores = J)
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
