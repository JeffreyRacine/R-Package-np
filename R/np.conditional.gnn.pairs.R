# Rows correspond to response targets. Radial scaling and the beta Jacobian
# are included in each donor contribution before conditioning.
.np_conditional_gnn_pdf_rows <- function(kernel, y, grid, radius, span) {
  if (any(!is.finite(radius)) || any(radius <= 0))
    stop("conditional generalized-neighbour density requires positive physical response radii", call. = FALSE)
  if (identical(kernel, "beta")) {
    precision <- (1/radius)^2
    if (any(!is.finite(precision)) || any(precision <= 0))
      stop("unrepresentable generalized-neighbour beta density concentration", call. = FALSE)
    return(matrix(dbeta(rep(y, each=length(grid)), 1+grid*precision,
                         1+(1-grid)*precision), nrow=length(grid))/span)
  }
  dist <- outer(grid, y, "-")
  if (identical(kernel, "uniform")) return((abs(dist) < radius)*(.5/radius))
  u <- dist/radius
  if (identical(kernel, "gaussian")) return(dnorm(u)/radius)
  pmax(0*u, 1 - u^2/5)*(.75/sqrt(5)/radius)
}

# The balloon radii belong to evaluation coordinates and are reselected in
# each literal paired resample. Both response targets use the same conditioning weights.
.np_conditional_gnn_donors <- function(plan, counts) {
  keep <- counts > 0L
  radius <- function(v, sorted, g, k) {
    .np_marginal_nn_radius(rep.int(v[sorted], counts[sorted]), g, k)
  }
  rx <- radius(plan$x, plan$ox, plan$gx, plan$rank[1L])
  if (!is.null(plan$conditioning.distance.scale)) {
    rx <- rx*plan$conditioning.distance.scale
    if (any(!is.finite(sqrt(2)*rx)))
      stop("unrepresentable extended conditioning radius at the ordered pilot bandwidth",call.=FALSE)
  }
  ry <- radius(plan$y, plan$oy, plan$gy, plan$rank[2L])
  if (!is.null(plan[["response.distance.scale"]])) {
    ry <- ry * plan$response.distance.scale
    if (any(!is.finite(sqrt(2) * ry)))
      stop("unrepresentable extended response radius at the ordered pilot bandwidth", call. = FALSE)
  }
  if (any(!is.finite(c(rx, ry))) || any(rx <= 0) || any(ry < 0) || (!plan$cdf && any(ry == 0)))
    stop("conditional generalized-neighbour pairs has an undefined radius", call. = FALSE)
  donors <- list(rx = rx, ry = ry, x = plan$x[keep], y = plan$y[keep], counts = counts[keep])
  if (!is.null(plan[["x2"]])) {
    donors$x2 <- plan$x2[keep]
    donors$rx2 <- radius(plan$x2, plan$ox2, plan$gx2, plan$rank2)
    if (!is.null(plan[["second.distance.scale"]])) {
      donors$rx2 <- donors$rx2 * plan$second.distance.scale
      if (any(!is.finite(sqrt(2) * donors$rx2)))
        stop("unrepresentable second conditioning radius at the pilot bandwidth", call. = FALSE)
    }
    if (any(!is.finite(donors$rx2)) || any(donors$rx2 <= 0))
      stop("conditional generalized-neighbour pairs has an undefined second predictor radius", call. = FALSE)
  }
  donors
}

.np_conditional_gnn_layer <- function(plan, donors, scale, weights = FALSE, rows = FALSE) {
  radius <- scale * donors$rx
  if (identical(plan$conditioning.kernel, "beta")) {
    kernel.values <- .np_conditional_beta_predictor_weights(donors$x, plan$gx, radius, FALSE)
  } else {
    delta <- outer(donors$x, plan$gx, "-")
    if (identical(plan$conditioning.kernel, "uniform"))
      kernel.values <- sweep(abs(delta), 2L, radius, "<") * .5
    else {
      u <- sweep(delta, 2L, radius, "/")
      kernel.values <- if (identical(plan$conditioning.kernel, "epanechnikov"))
        (.75/sqrt(5))*pmax(1 - u^2/5, 0) else dnorm(u)
    }
  }
  if (!is.null(donors[["rx2"]])) {
    r2 <- scale * donors$rx2
    if (any(!is.finite(r2)) || any(r2 <= 0))
      stop("unrepresentable generalized second predictor radius", call. = FALSE)
    if (identical(plan$conditioning.kernel, "beta")) {
      kernel.values <- kernel.values *
        .np_conditional_beta_predictor_weights(donors$x2, plan$gx2, r2, FALSE)
    } else {
      delta <- outer(donors$x2, plan$gx2, "-")
      if (identical(plan$conditioning.kernel, "gaussian"))
        kernel.values <- kernel.values * dnorm(sweep(delta, 2L, r2, "/"))
      else
        kernel.values <- kernel.values * .np_conditional_compact_predictor_values(delta, r2, plan$conditioning.kernel, TRUE)
    }
  }
  w <- donors$counts * kernel.values
  mass <- colSums(w)
  if (any(!is.finite(mass)) || any(mass <= 0))
    stop("conditional generalized-neighbour pairs has unresolved conditioning mass", call. = FALSE)
  w <- sweep(w, 2L, mass, "/")
  h <- scale * donors$ry
  zero <- h == 0
  h[zero] <- 1
  if (plan$cdf) {
    delta <- outer(plan$gy, donors$y, "-")
    y <- if (is.null(plan$survival) || !is.null(plan$response.bounds) || !is.null(plan$response$tail.pivot)) .np_udist_nn_kernel_rows(plan$response, donors$y, delta, h, FALSE)
    else t(.np_conditional_signed_cdf(t(delta/h),plan$kernel,plan$survival))
  } else if (!is.null(plan$response.bounds)) {
    response <- list(grid=plan$gy,kernel=plan$kernel,bounds=plan$response.bounds,ann=FALSE)
    y <- .np_udens_radial_nn_weights(response,donors$y,outer(plan$gy,donors$y,"-"),h)
  } else {
    y <- .np_conditional_gnn_pdf_rows(plan$kernel, donors$y, plan$gy, h, plan$physical.span)
  }
  if (any(zero)) {
    tied <- delta[zero, , drop = FALSE]
    y[zero, ] <- (tied > 0) + .5 * (tied == 0)
    if (length(plan$survival)) {
      upper <- intersect(which(zero),plan$survival)
      y[upper, ] <- y[upper, , drop=FALSE]-1
    }
  }
  value <- unname(crossprod(w, t(y))[plan$index])
  if (any(!is.finite(value)))
    stop("nonfinite conditional generalized-neighbour pairs target", call. = FALSE)
  if (rows) return(list(w=w,y=y,val=value))
  if (weights) list(w = w, val = value) else value
}

.np_conditional_indicator_prepare <- function(plan, response.radius = NULL, predictor.radii = NULL) {
  two <- !is.null(predictor.radii)
  intercept <- if (two) c(1, 0, 0) else c(1, 0)
  rank <- if (two) exp(mean(log(c(plan$rank[1L], plan$rank2)))) else plan$rank[1L]
  k <- min(length(plan$x), max(length(intercept) + 2L, ceiling(rank^0.8)))
  lapply(seq_along(plan$gx), function(j) {
    # Include both sides of an exact cutoff-distance tie. Input row order
    # cannot decide which outcome contributes.
    offset <- plan$x - plan$gx[j]
    if (two) {
      offset <- cbind(offset / predictor.radii[j, 1L], (plan$x2 - plan$gx2[j]) / predictor.radii[j, 2L])
      distance <- sqrt(rowSums(offset^2))
    } else {
      distance <- abs(offset)
    }
    radius <- sort.int(distance, partial = k)[k]
    ids <- which(distance <= radius)
    if (!is.finite(radius) || radius <= 0)
      stop("unresolved local indicator neighbourhood", call. = FALSE)
    local.offset <- if (two) offset[ids, , drop = FALSE] else offset[ids]
    design <- cbind(1, local.offset / radius)
    fit <- qr(design)
    if (fit$rank != length(intercept))
      stop("singular local conditional-indicator design", call. = FALSE)
    ortho <- qr.Q(fit)
    leverage <- rowSums(ortho^2)
    if (any(leverage >= 1))
      stop("unresolved local conditional-indicator leverage", call. = FALSE)
    weight <- drop(ortho %*% forwardsolve(t(qr.R(fit)), intercept[fit$pivot]))
    rows <- which(plan$index[, 1L] == j)
    iy <- plan$index[rows, 2L]
    target <- plan$gy[iy]
    cdf <- is.null(response.radius)
    if (cdf) {
      y <- outer(plan$y[ids], target, "<=") * 1
      constant <- colSums(y) %in% c(0L, length(ids))
    } else {
      response <- function(h) t(.np_conditional_gnn_pdf_rows(plan$kernel, plan$y[ids],
                                                             target, h, plan$physical.span))
      uncorrected <- response(response.radius[iy])
      y <- 2 * uncorrected - response(response.radius[iy] * sqrt(2))
      constant <- vapply(seq_len(ncol(y)), function(v) all(y[,v] == y[1L,v]), logical(1))
    }
    level <- drop(crossprod(weight, y))
    residual <- y - ortho %*% crossprod(ortho, y)
    if (any(constant)) {
      residual[, constant] <- 0
      level[constant] <- y[1L, constant]
    }
    factor <- t(residual * (weight / (1 - leverage)))
    sd <- sqrt(rowSums(factor^2))
    if (any(!is.finite(c(level, sd, weight))))
      stop("nonfinite local conditional-indicator fit", call. = FALSE)
    active <- sd > 0 & !(rows %in% plan$edge.index)
    standar <- sweep(factor[active, , drop = FALSE], 1L, sd[active], "/")
    gap <- abs(level-colMeans(y))
    if (!cdf) gap <- pmax(gap, abs(level-drop(crossprod(weight, uncorrected))))
    list(rows = rows, ids = ids, level = level, gap = gap,
         se = sd, weight.squares = sum(weight^2), standardized = standar)
  })
}

.np_conditional_gnn_block <- function(task, plan) {
  values <- matrix(0, task$bsz, nrow(plan$index))
  for (j in seq_len(task$bsz)) {
    d <- .np_conditional_gnn_donors(plan, task$value[, j])
    values[j, ] <- 2 * .np_conditional_gnn_layer(plan, d, 1) -
      .np_conditional_gnn_layer(plan, d, sqrt(2))
    if (length(plan$edge.index)) values[j, plan$edge.index] <- plan$edge.value
  }
  cbind(values,.np_conditional_indicator_peak(task,plan))
}

.np_conditional_indicator_peak <- function(task,plan) {
  peak <- numeric(task$bsz)
  for (part in plan$indicator) {
    if (!nrow(part$standardized)) next
    roots <- part$standardized %*% (task$value[part$ids, , drop = FALSE] - 1L)
    peak <- pmax(peak, apply(abs(roots), 2L, max))
  }
  peak
}

.np_conditional_indicator_hull <- function(ends, plan, critical, alpha, bounded.margin=TRUE) {
  for (part in plan$indicator) {
    rows <- part$rows
    use <- !(rows %in% plan$edge.index)
    if (!any(use)) next
    i <- rows[use]
    margin <- qnorm(1 - alpha/2) * part$se[use]
    if (plan$cdf && bounded.margin) margin <- pmax(margin, sqrt(log(2/alpha) * part$weight.squares/2))
    for (scope in names(ends)) {
      half <- if (scope == "pointwise") margin else pmax(margin, critical * part$se[use])
      low <- pmax(0, part$level[use] - part$gap[use] - half)
      high <- part$level[use] + part$gap[use] + half
      if (plan$cdf) high <- pmin(1, high)
      ends[[scope]][i, 1L, 1L] <- pmin(ends[[scope]][i, 1L, 1L], low)
      ends[[scope]][i, 2L, 1L] <- pmax(ends[[scope]][i, 2L, 1L], high)
    }
  }
  ends
}
