# Fixed Gaussian scalar local-linear projections. All columns in a call
# share locations but have distinct case counts and response vectors.
.np_iv_plot_batch_stage <- function(x, at, counts, h, tikh = NULL, indices = NULL, need.slope = FALSE) {
  n <- length(x)
  if (length(h) != 1L || !is.finite(h) || h <= 0) {
    return(NULL)
  }
  train <- data.frame(x = x)
  eval <- data.frame(x = at)
  kbw <- kbandwidth(bw = h, xdati = untangle(train), xnames = names(train))
  sum.rows <- function(rhs) {
    matrix(.np_local_operator_ksum(kbw, train, eval, "normal", rhs,
      where = "IV batched local-linear projection"
    )$ksum, nrow(eval))
  }
  location <- mean(x)
  scale <- stats::sd(x)
  if (!is.finite(scale) || scale == 0) {
    return(NULL)
  }
  u <- (x - location) / scale
  at.u <- (at - location) / scale
  lanes <- seq_len(ncol(counts))
  grams <- sum.rows(cbind(counts, counts * u, counts * (u * u)))
  s0 <- grams[, lanes, drop = FALSE]
  s1 <- grams[, length(lanes) + lanes, drop = FALSE]
  s2 <- grams[, 2L * length(lanes) + lanes, drop = FALSE]
  det <- s0 * s2 - s1 * s1
  unsafe <- !is.finite(det) | det <= sqrt(.Machine$double.eps) * (s0 + s2)^2
  required <- counts > 0
  if (nrow(eval) > n) required <- rbind(required, matrix(TRUE, nrow(eval) - n, ncol(counts)))
  valid <- colSums(unsafe & required) == 0
  repairs <- vector("list", length(lanes))
  if (!is.null(tikh) && any(!valid)) {
    omit <- nrow(indices) == 1L && all(indices < 0L)
    for (j in which(!valid)) {
      bad <- which(unsafe[, j] & required[, j])
      if (length(bad) > 4L || length(bad) * as.double(n) > 65536) next
      ix <- if (omit) seq_len(n)[indices[1L, j]] else indices[, j]
      sample <- train[ix, , drop = FALSE]
      points <- eval[bad, , drop = FALSE]
      # The literal fitted-row owner resolves isolated donor/ridge cases.
      # Preserve sampled order, including duplicate cases and row names.
      weights <- function(v) {
        if (tikh) {
          .np_iv_tikh_rows(deriv = v, mydata.train = sample, mydata.eval = points, bws = h, p = 1L)
        } else {
          .np_iv_glp_stage(sample, points, h, 1L, v, 1L, list(), NULL, dense = TRUE, certify.response = TRUE)
        }
      }
      r <- tryCatch(list(ix = ix, bad = bad, level = weights(0L), slope = if (need.slope) weights(1L)), error = function(e) NULL)
      if (is.null(r)) next
      repairs[[j]] <- r
      valid[j] <- TRUE
    }
  }
  # Unused zero-mass coordinates never contribute to a projection. Lanes
  # requiring an unstable row are recomputed using the ordinary IV owner.
  det[unsafe] <- 1
  a <- (s2 - at.u * s1) / det
  b <- (at.u * s0 - s1) / det
  c <- -s1 / (scale * det)
  e <- s0 / (scale * det)
  repaired <- which(lengths(repairs) > 0L)
  project <- function(response, which = "level") {
    weight <- counts * response
    sums <- sum.rows(cbind(weight, weight * u))
    first <- sums[, lanes, drop = FALSE]
    second <- sums[, length(lanes) + lanes, drop = FALSE]
    output <- function(type) {
      value <- if (type == "level") a * first + b * second else c * first + e * second
      for (j in repaired) {
        r <- repairs[[j]]
        v <- if (is.null(dim(response))) response[r$ix] else response[r$ix, j]
        value[r$bad, j] <- drop(r[[type]] %*% v)
      }
      value
    }
    if (which == "both") list(level = output("level"), slope = output("slope")) else output(which)
  }
  attr(project, "valid") <- valid
  project
}
# Counts define the inner product induced by the actual resampled rows.
# The repeated donor values have identical Krylov iterates. A lane that
# fails its original residual tolerance returns to the ordinary solver.
.np_iv_plot_batch_solve <- function(operator, rhs, counts, eligible, accuracy = 32 * .Machine$double.eps^.8) {
  n <- nrow(rhs)
  lanes <- ncol(rhs)
  x <- matrix(0, n, lanes)
  tol <- accuracy * pmax(1, sqrt(colSums(counts * rhs^2)))
  width <- min(40L, colSums(counts))
  # More demanding systems use the existing fully restarted per-case path.
  for (cycle in seq_len(2L)) {
    residual <- rhs - operator(x)
    lengths <- sqrt(colSums(counts * residual^2))
    active <- which(eligible & is.finite(lengths) & lengths > tol)
    if (!length(active)) break
    basis <- lapply(seq_len(lanes), function(j) matrix(0, n, width + 1L))
    hessenberg <- lapply(seq_len(lanes), function(j) matrix(0, width + 1L, width))
    for (j in active) basis[[j]][, 1L] <- residual[, j] / lengths[j]
    for (step in seq_len(width)) {
      .np_iv_hat_pulse()
      input <- matrix(0, n, lanes)
      for (j in active) input[, j] <- basis[[j]][, step]
      result <- operator(input)
      next.lanes <- integer()
      cols <- seq_len(step)
      rows <- seq_len(step + 1L)
      for (j in active) {
        v <- result[, j]
        B <- basis[[j]][, cols, drop = FALSE]
        c1 <- crossprod(B, counts[, j] * v)
        v <- v - drop(B %*% c1)
        c2 <- crossprod(B, counts[, j] * v)
        v <- v - drop(B %*% c2)
        norm <- sqrt(sum(counts[, j] * v^2))
        hessenberg[[j]][rows, step] <- c(c1 + c2, norm)
        sub <- hessenberg[[j]][rows, cols, drop = FALSE]
        b <- c(lengths[j], numeric(step))
        qr.h <- qr(sub)
        if (qr.h$rank < step || !is.finite(norm)) {
          eligible[j] <- FALSE
          next
        }
        delta <- qr.coef(qr.h, b)
        if (sqrt(sum((b - sub %*% delta)^2)) <= tol[j] ||
          step == width || norm < .Machine$double.eps) {
          x[, j] <- x[, j] + drop(B %*% delta)
        } else {
          basis[[j]][, step + 1L] <- v / norm
          next.lanes <- c(next.lanes, j)
        }
      }
      active <- next.lanes
      if (!length(active)) break
    }
  }
  err <- sqrt(colSums(counts * (rhs - operator(x))^2))
  list(value = x, valid = eligible & is.finite(err) & err <= tol)
}
.np_iv_plot_batch_tikh <- function(s, z, w, q, counts, gradient, indices) {
  n <- length(z)
  ev <- seq.int(n + 1L, length(q))
  path <- s$path
  W <- .np_iv_plot_batch_stage(w, w, counts, path$bw.E.phi.w, TRUE, indices)
  Z <- .np_iv_plot_batch_stage(z, q, counts, path$bw.E.E.phi.w.z, TRUE, indices, gradient)
  R <- .np_iv_plot_batch_stage(w, w, counts, path$bw.E.y.w, FALSE, indices)
  if (is.null(W) || is.null(Z) || is.null(R)) {
    return(NULL)
  }
  valid <- attr(W, "valid") & attr(Z, "valid") & attr(R, "valid")
  if (!any(valid)) {
    return(NULL)
  }
  trained <- seq_len(n)
  A <- function(v) path$alpha.iter * v + W(Z(v)[trained, , drop = FALSE])
  solution <- .np_iv_plot_batch_solve(A, R(as.numeric(s$response)), counts, valid)
  if (!any(solution$valid)) {
    return(NULL)
  }
  output <- Z(solution$value, if (gradient) "both" else "level")
  value <- if (gradient) output$slope[ev, , drop = FALSE] else output[ev, , drop = FALSE]
  fit <- if (gradient) output$level else output
  list(train = fit[trained, , drop = FALSE], value = value, valid = solution$valid)
}

# Refit the realized polynomial on a count panel. Training ranges define
# the fitted basis in each draw, even for common evaluation sites. Cache
# only a bounded panel for a repeatedly used instrument operator.
.np_iv_plot_projection <- function(x, at, counts, bw, cases, slope = FALSE, reuse = FALSE) {
  n <- length(x)
  lanes <- seq_along(cases)
  spec <- npValidatedConditionalRegSpec(bw, where = "IV projection", ncon.field = "ncon")
  degree <- spec$degree.engine
  if (!identical(spec$regtype.engine, "lp") || length(degree) != 1L ||
      degree < 1L || degree >= n) return(NULL)
  storage.mode(counts) <- "double"
  train <- data.frame(x = x)
  eval <- data.frame(x = at)
  design <- function(i) {
    sample <- train[i, , drop = FALSE]
    basis <- function(points, g = NULL)
      W.lp(xdat = sample, exdat = points, degree = degree, gradient.vec = g,
           basis = spec$basis.engine, bernstein.basis = spec$bernstein.basis.engine)
    list(X = basis(train), E = basis(eval, if (slope) 1L))
  }
  # Raw columns need no training range. Other coordinates use the
  # actual donor bounds, never those of the unsampled population.
  fits <- if (spec$bernstein.basis.engine) lapply(cases, design) else
    rep(list(design(cases[[1L]])), length(lanes))
  X <- lapply(fits, "[[", "X")
  groups <- matrix(FALSE, length(at), length(lanes))
  for (j in lanes) {
    id <- .np_regression_global_groups(bw, x[cases[[j]]], at)
    if (length(id)) groups[, j] <- id > 0L
  }
  width <- max(1, floor(1048576 / (as.double(n) * max(16L, length(lanes)))))
  panels <- .np_iv_chunks(seq_along(at), width)
  compact <- reuse && length(panels) > 1L
  rows <- function(i) {
    K <- .np_kernel_weights_direct(bw, train, eval[i, , drop = FALSE], fitted.units = TRUE)
    E <- lapply(fits, function(b) b$E[i, , drop = FALSE])
    .Call(C_np_iv_projection, X, E, K, counts, groups[i, , drop = FALSE], i, compact)
  }
  valid <- rep(TRUE, length(lanes))
  saved <- NULL
  if (compact) {
    # Only the polynomial coefficients are persistent. Reuse the kernel
    # summation owner to apply them to each new block of responses.
    terms <- seq_len(degree + 1L)
    coeff <- lapply(terms, function(k) matrix(0, length(at), length(lanes)))
    for (i in panels) {
      H <- rows(i)
      valid <- valid & lengths(H) > 0L
      for (j in which(valid))
        for (k in terms) coeff[[k]][i, j] <- H[[j]][k, ]
    }
    kbw <- kbandwidth(bw)
    pooled <- any(groups)
    columns <- lapply(terms, function(k)
      counts * vapply(X, function(v) v[, k], numeric(n)))
    project <- function(response) {
      rhs <- do.call(cbind, lapply(columns, function(B) B * response))
      sums <- matrix(.np_local_operator_ksum(kbw, train, eval, "normal", rhs,
        where = "IV repeated polynomial projection")$ksum, length(at))
      if (pooled) {
        totals <- colSums(rhs)
        for (j in which(colSums(groups) > 0L))
          for (k in j + (terms - 1L) * length(lanes)) sums[groups[, j], k] <- totals[k]
      }
      value <- matrix(0, length(at), length(lanes))
      for (k in terms) {
        index <- lanes + (k - 1L) * length(lanes)
        value <- value + coeff[[k]] * sums[, index, drop = FALSE]
      }
      value
    }
    return(list(apply = project, valid = function() valid))
  }
  if (reuse) {
    saved <- rows(panels[[1L]])
    valid <- lengths(saved) > 0L
  }
  project <- function(response) {
    value <- matrix(0, length(at), length(lanes))
    for (i in panels) {
      H <- if (is.null(saved)) rows(i) else saved
      for (j in which(valid)) {
        if (is.null(H[[j]])) {
          valid[j] <<- FALSE
        } else {
          y <- if (is.matrix(response)) response[, j] else response
          value[i, j] <- drop(crossprod(H[[j]], y))
        }
      }
    }
    value
  }
  list(apply = project, valid = function() valid)
}

.np_iv_plot_batch_derivative <- function(s, z, w, at, counts, indices, gradient) {
  path <- s$path
  stages <- path[c("E.y.z", "E.y.w", "residual.w")]
  eligible <- function(bw) {
    inherits(bw, "rbandwidth") &&
      identical(bw[["ckertype"]], "gaussian") && identical(bw[["ckerbound"]], "none") &&
      isTRUE(bw[["ckerorder"]] == 2L) && identical(bw[["type"]], "fixed") &&
      identical(bw[["scaling"]], FALSE)
  }
  if (!is.null(s[["regression.stages"]]) || !is.null(s[["stage.bounds"]]) ||
      !all(vapply(stages, eligible, logical(1L)))) {
    return(NULL)
  }
  n <- length(z)
  train <- seq_len(n)
  eval <- n + seq_along(at)
  locations <- if (gradient) c(z, at) else z
  adaptive <- !is.null(s[["selection"]])
  omit <- nrow(indices) == 1L && all(indices < 0L)
  cases <- lapply(seq_len(ncol(counts)), function(j) {
    if (omit) train[indices[1L, j]] else indices[, j]
  })
  nested <- identical(s$controls$start.from, "EEywz")
  y <- as.numeric(s$response)
  valid <- rep(TRUE, ncol(counts))
  if (nested || !s$controls$smooth.residuals) {
    W <- .np_iv_plot_projection(w, w, counts, path$E.y.w, cases)
    if (is.null(W)) return(NULL)
    initial <- W$apply(y)
    valid <- W$valid()
  }
  Z <- .np_iv_plot_projection(z, locations, counts, path$E.y.z, cases, slope = TRUE)
  if (is.null(Z)) return(NULL)
  slope <- Z$apply(if (nested) initial else y)
  valid <- valid & Z$valid()
  if (!any(valid)) return(NULL)
  A <- .np_iv_plot_projection(w, w, counts, path$residual.w, cases, reuse = TRUE)
  if (is.null(A)) return(NULL)
  residual <- A$apply
  valid <- valid & A$valid()
  if (!any(valid)) return(NULL)
  source <- data.frame(z = z)
  destination <- data.frame(z = locations)
  marginal <- kbandwidth(path$marginal, xdati = untangle(source), xnames = names(source))
  sum.rows <- function(rhs, op) {
    matrix(.np_local_operator_ksum(marginal, source, destination, op, rhs,
      where = "IV replicated derivative adjoint"
    )$ksum, nrow(destination))
  }
  n.rows <- colSums(counts)
  density <- sweep(sum.rows(counts, "normal"), 2L, n.rows, "/")
  cdf <- sweep(sum.rows(counts, "integral"), 2L, n.rows, "/")
  # The ordered integration grid stays fixed over every update.
  integrators <- vector("list", length(cases))
  for (j in which(valid)) {
    i <- cases[[j]]
    integrators[[j]] <- .np_iv_plot_integrator(z[i], y[i], z)
  }
  integrate <- function(at,state=slope) {
    mat <- matrix(0, length(at), ncol(counts))
    for (j in which(valid)) {
      i <- cases[[j]]
      mat[, j] <- if (identical(at, z)) integrators[[j]](state[i, j]) else
        .np_iv_plot_integrated(z[i], state[i, j], y[i], at)
    }
    mat
  }
  if (adaptive && s$method=="tikhonov") {
    adjoint <- function(v) {
      weight <- counts*v
      integral <- sweep(sum.rows(weight,"integral"),2L,n.rows,"/")
      (sweep(cdf,2L,colSums(weight)/n.rows,"*")-integral)/NZD(density)
    }
    result <- .np_iv_ad_batch_direct(s,counts,integrate,adjoint,residual,initial,slope,valid,
                                   z,y,at,gradient,eval)
    if (!is.null(result)) result$valid <- result$valid & A$valid()
    return(result)
  }
  steps <- if (adaptive) s$selection$value else path$num.iterations
  for (iter in seq_len(steps)) {
    .np_iv_hat_pulse()
    level <- integrate(z)
    r <- if (s$controls$smooth.residuals) residual(y - level) else initial - residual(level)
    weight <- counts * r
    mean.r <- colSums(weight) / n.rows
    integral <- sweep(sum.rows(weight, "integral"), 2L, n.rows, "/")
    slope <- slope + s$controls$constant * (sweep(cdf, 2L, mean.r, "*") - integral) / NZD(density)
  }
  list(train = integrate(z), value = if (gradient) slope[eval, , drop = FALSE] else integrate(at), valid = valid & A$valid())
}
.np_iv_plot_batch <- function(s, at, gradient, pilot, indices) {
  direct <- identical(s$family, "npregivderiv")
  adaptive <- !is.null(s[["selection"]])
  tikh <- identical(s$method, "Tikhonov") || (adaptive && s$method=="tikhonov")
  if ((!adaptive && !direct && !tikh && !identical(s$method, "Landweber-Fridman")) ||
    !is.null(s$design$x) || NCOL(s$design$z) != 1L ||
    (!direct && (length(s$smoothing$degree) != 1L || s$smoothing$degree != 1L)) ||
    NCOL(s$design$w) != 1L ||
    (length(s$dots) && (!direct || is.null(names(s$dots)) ||
      any(!names(s$dots) %in% c("basis", "bernstein.basis")))) ||
    !is.null(s$controls$starting.values)) {
    return(NULL)
  }
  z <- as.data.frame(s$design$z)[[1L]]
  w <- as.data.frame(s$design$w)[[1L]]
  if (!is.numeric(z) || !is.numeric(w)) {
    return(NULL)
  }
  y <- as.numeric(s$response)
  n <- length(y)
  step <- pilot[["slope_step"]]
  if (!is.null(step)) {
    slope.at <- at
    at <- c(at - step, at + step)
    gradient <- FALSE
  }
  q <- c(z, at)
  ev <- n + seq_along(at)
  lanes <- seq_len(ncol(indices))
  omit <- nrow(indices) == 1L && all(indices < 0L)
  counts <- if (omit) {
    m <- matrix(1, n, length(lanes))
    m[cbind(-indices[1L, ], lanes)] <- 0
    m
  } else {
    vapply(lanes, function(j) tabulate(indices[, j], nbins = n), integer(n))
  }
  train <- seq_len(n)
  if (tikh || direct) {
    batch <- if (direct) {
      .np_iv_plot_batch_derivative(s, z, w, at, counts, indices, gradient)
    } else {
      if (adaptive) .np_iv_ad_batch_level(s,z,w,q,counts,gradient,indices) else
        .np_iv_plot_batch_tikh(s, z, w, q, counts, gradient, indices)
    }
    if (is.null(batch)) {
      return(NULL)
    }
    value <- batch$value
    state <- batch$train
    valid <- batch$valid
  } else {
    path <- s$path
    ctl <- s$controls
    # Use the fitted GLP rows for an isolated, certifiable local system.
    initial <- .np_iv_plot_batch_stage(z, q, counts, path$bw.E.y.z, FALSE, indices, gradient)
    if (is.null(initial)) {
      return(NULL)
    }
    valid <- attr(initial, "valid")
    nested <- identical(ctl$start.from, "EEywz")
    if (nested || !ctl$smooth.residuals) {
      first <- .np_iv_plot_batch_stage(w, w, counts, path$bw.E.y.w, FALSE, indices)
      if (is.null(first)) {
        return(NULL)
      }
      valid <- valid & attr(first, "valid")
      initial.y <- first(y)
    }
    input <- if (nested) initial.y else y
    if (gradient) {
      f <- initial(input, "both")
      state <- f$level
      der <- f$slope[ev, , drop = FALSE]
    } else {
      state <- initial(input)
    }
    train <- seq_len(n)
    steps <- if (adaptive) s$selection$value else path$norm.index
    for (iteration in seq_len(steps)) {
      .np_iv_hat_pulse()
      k <- if (adaptive) 1L else iteration
      h.w <- path$bw.resid.w[k, ]
      h.z <- path$bw.resid.fitted.w.z[k, ]
      if (iteration == 1L || !identical(h.w, last.w))
        smooth <- .np_iv_plot_batch_stage(w, w, counts, h.w, FALSE, indices)
      if (iteration == 1L || !identical(h.z, last.z))
        update <- .np_iv_plot_batch_stage(z, q, counts, h.z, FALSE, indices, gradient)
      if (is.null(smooth) || is.null(update)) {
        return(NULL)
      }
      valid <- valid & attr(smooth, "valid") & attr(update, "valid")
      if (!any(valid)) {
        return(NULL)
      }
      last.w <- h.w
      last.z <- h.z
      fit <- state[train, , drop = FALSE]
      residual <- if (ctl$smooth.residuals) smooth(y - fit) else initial.y - smooth(fit)
      if (gradient) {
        out <- update(residual, "both")
        der <- der + ctl$constant * out$slope[ev, , drop = FALSE]
        state <- state + ctl$constant * out$level
      } else {
        state <- state + ctl$constant * update(residual)
      }
    }
    value <- if (gradient) der else state[ev, , drop = FALSE]
  }
  if (!is.null(step)) {
    at <- slope.at
    i <- seq_along(at)
    value <- (value[i + length(i), , drop=FALSE] - value[i, , drop=FALSE]) / (2 * step)
    gradient <- TRUE
  }
  if (!is.null(pilot)) {
    P <- .np_iv_plot_dictionary(data.frame(z), pilot$z)
    Q <- .np_iv_plot_dictionary(data.frame(w), pilot$w)
    E <- .np_iv_plot_dictionary(data.frame(z = at), pilot$z, as.integer(gradient))
    for (j in which(valid)) {
      ix <- if (omit) train[indices[1L, j]] else indices[, j]
      wq <- qr(Q[ix, , drop = FALSE])
      if (wq$rank < ncol(Q)) {
        valid[j] <- FALSE
        next
      }
      zq <- qr(qr.fitted(wq, P[ix, , drop = FALSE]))
      if (zq$rank < ncol(P)) {
        valid[j] <- FALSE
        next
      }
      value[, j] <- value[, j] + drop(E %*% qr.coef(zq, y[ix] - state[ix, j]))
    }
  }
  valid <- valid & colSums(!is.finite(value)) == 0L
  list(value = t(value), valid = valid)
}
