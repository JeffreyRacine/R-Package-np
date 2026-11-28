# At a one-sided conditioning neighbourhood, use a signed local intercept.
# Each density window is selected on a different fold from its indicator fit.
.np_conditional_nn_tail_reference <- function(x, y, gx, gy, ix, iy, bounds,
                                              empirical, cdf, alpha, size, offsets = NULL) {
  point <- joint <- matrix(c(Inf, -Inf), length(ix), 2L, byrow = TRUE)
  k <- min(length(x), max(12L, ceiling(length(x)^(2/3))))
  intercept <- function(design) {
    fit <- qr(design)
    if (fit$rank != ncol(design))
      stop("singular local conditioning-tail reference", call. = FALSE)
    target <- c(1, rep.int(0, fit$rank-1L))
    drop(qr.Q(fit) %*% forwardsolve(t(qr.R(fit)), target[fit$pivot]))
  }

  for (j in seq_along(gx)) {
    dx <- x-gx[j]
    distance <- abs(dx)
    radius <- sort.int(distance, partial = k)[k]
    use <- which(distance <= radius)
    if (is.null(offsets)) {
      if (min(sum(dx[use]<0), sum(dx[use]>0)) >= length(use)/4) next
    } else {
      local <- offsets[use,,drop=FALSE]
      if (all(pmin(colSums(local<0),colSums(local>0)) >= length(use)/4)) next
    }
    if (!is.finite(radius) || radius <= 0)
      stop("unresolved local conditioning-tail radius", call. = FALSE)
    use <- use[order(x[use])]
    rows <- which(ix == j)
    targets <- gy[iy[rows]]
    odd <- if (is.null(offsets)) seq_along(use) %% 2L == 1L else
      match(distance[use],sort(unique(distance[use]))) %% 2L == 1L
    splits <- if (cdf) list(rep(TRUE, length(use))) else list(odd, !odd)
    for (estimate in splits) {
      ids <- use[estimate]
      if (is.null(offsets)) {
        u <- dx[ids]/radius
        first <- cbind(1,u)
        design <- cbind(1,u,u*u)
      } else {
        u <- offsets[ids,,drop=FALSE]/sqrt(radius)
        first <- cbind(1,u)
        design <- cbind(first,u[,1L]^2,u[,1L]*u[,2L],u[,2L]^2)
      }
      w <- intercept(design)
      linear <- intercept(first)
      if (cdf) {
        indicators <- 1*outer(y[ids], targets, "<=")
        volume <- max.volume <- rep.int(1, length(targets))
      } else {
        selection <- y[use[!estimate]]
        rank <- max(3L, ceiling(length(selection)^(2/3)))
        if (rank > length(selection))
          stop("too few independent donors for a local response window", call. = FALSE)
        widths <- vapply(targets, function(t) sort.int(abs(selection-t), partial = rank)[rank], 0)
        volume <- pmin(bounds[2L], targets+widths)-pmax(bounds[1L], targets-widths)
        max.volume <- if (empirical) 2*widths else volume
        if (any(!is.finite(volume)) || any(volume <= 0) || any(!is.finite(max.volume)))
          stop("unresolved independent local response window", call. = FALSE)
        indicators <- 1*sweep(abs(outer(y[ids], targets, "-")), 2L, widths, "<=")
      }
      fit <- drop(crossprod(w, indicators))
      shift <- fit-drop(crossprod(linear, indicators))
      interval <- function(level) {
        half <- sqrt(sum(w*w)*log(2/level)/2)
        cbind(pmin(1, pmax(0, fit+pmin(shift, 0)-half))/max.volume,
              pmax(0, pmin(1, fit+pmax(shift, 0)+half))/volume)
      }
      limits <- interval(alpha)
      point[rows, 1L] <- pmin(point[rows, 1L], limits[, 1L])
      point[rows, 2L] <- pmax(point[rows, 2L], limits[, 2L])
      limits <- interval(alpha/size)
      joint[rows, 1L] <- pmin(joint[rows, 1L], limits[, 1L])
      joint[rows, 2L] <- pmax(joint[rows, 2L], limits[, 2L])
    }
  }
  list(point = point, joint = joint)
}
