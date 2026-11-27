# A joint lower orthant with one continuous nearest-neighbour radius and one
# ordered Li-Racine kernel. The latter integrates over the integer lattice.
.np_udist_mixed_nn_prepare <- function(bws, x, calibration = "pairs-percentile") {
  numeric.col <- vapply(x, is.numeric, logical(1))
  if (ncol(x) != 2L || sum(numeric.col) != 1L || !is.ordered(x[[which(!numeric.col)]]) ||
      !identical(bws$okertype, "liracine") || !isTRUE(bws$ckerorder == 2L) ||
      !bws$ckertype %in% c("gaussian", "epanechnikov", "uniform", "beta"))
    stop("mixed nearest-neighbour CDF pairs require one continuous coordinate and one ordered Li-Racine coordinate", call. = FALSE)
  group <- x[[which(!numeric.col)]]
  values <- x[[which(numeric.col)]]
  support <- bws$xdati$all.dlev[[which(!numeric.col)]]
  if (nrow(x) < 3L || anyNA(group) || any(!is.finite(values)) || anyDuplicated(values) ||
      length(support) != nlevels(group) || length(support) < 2L ||
      any(!is.finite(support)) || any(diff(support) != 1) ||
      any(tabulate(as.integer(group), nlevels(group)) == 0L))
    stop("mixed nearest-neighbour CDF pairs require untied continuous observations and occupied unit-spaced ordered levels", call. = FALSE)
  beta <- identical(bws$ckertype, "beta")
  limits <- c(bws$ckerlb[numeric.col], bws$ckerub[numeric.col])
  if (length(limits) != 2L || anyNA(limits) || limits[1L] >= limits[2L] ||
      (if (beta) !identical(bws$ckerbound, "fixed") || !is.finite(diff(limits)) ||
        any(values <= limits[1L] | values >= limits[2L]) else !identical(bws$ckerbound, "none")))
    stop("mixed nearest-neighbour CDF pairs require whole-line radial or declared finite beta support", call. = FALSE)
  h <- .np_physical_bandwidth(bws)
  lambda <- unname(h[!numeric.col])
  if (!is.finite(lambda) || lambda < 0 || lambda >= 1 ||
      1 - lambda <= max(npDiscUpperRelTol(), 16*.Machine$double.eps))
    stop("near-pooling ordered smoothing is unqualified for mixed nearest-neighbour CDF pairs", call. = FALSE)
  ann <- identical(bws$type, "adaptive_nn")
  n <- nrow(x)
  rank <- .Call("C_np_plot_ann_rank_decode", as.double(h[numeric.col]), as.integer(n),
                PACKAGE = getNamespaceName(environment(.np_physical_bandwidth)))
  if (rank$extended || rank$distance.scale != 1 || rank$lookup < 1L || rank$lookup+ann > n)
    stop("mixed nearest-neighbour CDF pairs require an unscaled fitted rank", call. = FALSE)
  list(joint.nn.cdf=TRUE, mixed.nn.cdf=TRUE, x=x, n=n, ann=ann,
       rank=as.integer(rank$lookup+ann), lambda=lambda, kernel=bws$ckertype,
       numeric.coordinate=numeric.col, lower=limits[1L], upper=limits[2L],
       known=beta, plot.law="inid", plot.calibration=calibration)
}

.np_udist_mixed_nn_ordered <- function(target, levels, lambda, upper) {
  difference <- outer(target, levels, "-")
  left <- difference < 0
  ans <- matrix(0, length(target), length(levels))
  ans[left] <- lambda^(-difference[left])/(1+lambda)
  ans[!left] <- 1 - lambda^(difference[!left]+1)/(1+lambda)
  if (any(upper)) {
    d <- difference[upper,,drop=FALSE]
    # Compute minus the survival directly at upper thresholds.
    ans[upper,] <- ifelse(d >= 0, -lambda^pmax(0,d+1)/(1+lambda),
                          lambda^pmax(0,-d)/(1+lambda)-1)
  }
  ans
}

.np_udist_mixed_nn_plan <- function(state, grid) {
  j <- which(state$numeric.coordinate)
  x <- state$x[[j]]
  target <- unique(grid[[j]])
  group <- state$x[[3L-j]]
  levels <- seq_len(nlevels(group))
  thresholds <- unique(as.integer(grid[[3L-j]]))
  upper <- thresholds > (length(levels)+1)/2
  ordinal <- lapply(c(1,.5,.25), function(scale)
    .np_udist_mixed_nn_ordered(thresholds, levels, scale*state$lambda, upper))
  map <- match(grid[[j]],target)
  group.map <- match(as.integer(grid[[3L-j]]),thresholds)
  axis <- list(x=x, grid=target, order=order(x), map=map, ann=state$ann,
               rank=state$rank, bounds=c(state$lower,state$upper), bounded=TRUE,
               kernel=state$kernel, tail.pivot=median(x))
  list(mixed.nn.cdf=TRUE, grid=grid, axis=list(axis), ordinal=ordinal,
       group=as.integer(group), group.map=group.map,
       upper=cbind(target[map]>axis$tail.pivot,upper[group.map]))
}

.np_udist_mixed_nn_value <- function(plan, counts, scale=1, corrected=TRUE) {
  axis <- plan$axis[[1L]]
  active <- which(counts>0L)
  sorted.rows <- axis$order[counts[axis$order]>0L]
  sorted <- rep.int(axis$x[sorted.rows], counts[sorted.rows])
  values <- axis$x[active]
  radius <- .np_marginal_nn_radius(sorted, if (axis$ann) values else axis$grid, axis$rank)
  if (any(!is.finite(radius)) || any(radius<=0))
    stop("zero or undefined literal mixed nearest-neighbour CDF radius", call. = FALSE)
  delta <- outer(axis$grid, values, "-")
  weights <- counts[active]/length(sorted)
  layer <- function(i, h) {
    x <- .np_udist_nn_kernel_rows(axis,values,delta,h,FALSE)[axis$map,,drop=FALSE]
    z <- plan$ordinal[[i]][plan$group.map,plan$group[active],drop=FALSE]
    drop((x*z + plan$upper[,1L]*z + plan$upper[,2L]*x) %*% weights)
  }
  if (!corrected) return(layer(1L,radius))
  if (scale == 1) return(2*layer(2L,radius/sqrt(2))-layer(1L,radius))
  if (scale == 1/sqrt(2))
    return(2*layer(3L,radius/2)-layer(2L,radius/sqrt(2)))
  stop("unrecognized mixed CDF correction scale", call. = FALSE)
}
