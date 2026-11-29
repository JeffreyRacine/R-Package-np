# The ordered Li-Racine kernel integrates over the integer lattice.
.np_udist_two_cont_ordered_profile <- function(bws, x, gaussian) {
  if (!isTRUE(bws$ckerorder == 2L) || !bws$type %in% c("adaptive_nn", "generalized_nn") ||
      sum(vapply(x, is.numeric, logical(1))) != 2L ||
      sum(vapply(x, is.ordered, logical(1))) != 1L) return(FALSE)
  if (identical(bws$ckertype, "beta"))
    return(gaussian && bws$ckerbound %in% c("fixed", "range"))
  identical(bws$ckerbound, "none") && bws$ckertype %in% c("gaussian", "epanechnikov", "uniform") &&
    (gaussian || identical(bws$type, "adaptive_nn") || identical(bws$ckertype, "uniform"))
}

.np_udist_mixed_nn_prepare <- function(bws, x, calibration = "pairs-percentile", density = FALSE, gaussian = FALSE) {
  numeric.col <- vapply(x, is.numeric, logical(1))
  three <- density && ncol(x)==3L &&
    isTRUE(calibration %in% c("pairs-percentile","symmetric-sd","asymmetric-sd")) &&
    .np_udens_nn_factor_profile(bws, x, calibration)
  three.cdf <- !density && ncol(x) == 3L &&
    calibration %in% c("pairs-percentile", "symmetric-sd", "asymmetric-sd") &&
    .np_udist_two_cont_ordered_profile(bws, x, gaussian)
  if ((!three && !three.cdf && ncol(x)!=2L) || sum(!numeric.col)!=1L || !is.factor(x[[which(!numeric.col)]]) ||
      (if (is.ordered(x[[which(!numeric.col)]])) !identical(bws$okertype, "liracine")
       else !density || !identical(bws$ukertype, "aitchisonaitken")) || !isTRUE(bws$ckerorder == 2L) ||
      !bws$ckertype %in% c("gaussian", "epanechnikov", "uniform", "beta"))
    stop(if (density) "mixed nearest-neighbour density pairs require one continuous and one AA or ordered Li-Racine coordinate"
         else "mixed nearest-neighbour CDF pairs require one continuous coordinate and one ordered Li-Racine coordinate", call. = FALSE)
  group <- x[[which(!numeric.col)]]
  continuous <- x[numeric.col]
  support <- bws$xdati$all.dlev[[which(!numeric.col)]]
  if (nrow(x) < 3L || anyNA(group) || any(vapply(continuous, function(v)
      any(!is.finite(v)) || anyDuplicated(v)>0L, logical(1))) ||
      length(support) != nlevels(group) || length(support) < 2L ||
      any(!is.finite(support)) || (is.ordered(group) && any(diff(support) != 1)) ||
      any(tabulate(as.integer(group), nlevels(group)) == 0L))
    stop(if (density) "mixed nearest-neighbour density requires untied observations, occupied categories and unit-spaced ordered levels"
         else "mixed nearest-neighbour CDF pairs require untied continuous observations and occupied unit-spaced ordered levels", call. = FALSE)
  beta <- identical(bws$ckertype, "beta")
  fitted.beta <- (three || three.cdf) && beta && identical(bws$ckerbound, "range")
  lower <- bws$ckerlb[numeric.col]
  upper <- bws$ckerub[numeric.col]
  if (length(lower)!=length(continuous) || length(upper)!=length(continuous) ||
      anyNA(c(lower,upper)) || any(lower>=upper) ||
      (if (beta) (!identical(bws$ckerbound, "fixed") && !fitted.beta) || any(!is.finite(upper-lower)) ||
        any(vapply(seq_along(continuous), function(j)
          any(continuous[[j]] <= lower[j] | continuous[[j]] >= upper[j]), logical(1))) else !identical(bws$ckerbound,"none")))
    stop("mixed nearest-neighbour ", if (density) "density" else "CDF",
         " pairs require whole-line radial or declared finite beta support", call. = FALSE)
  h <- .np_physical_bandwidth(bws)
  lambda <- unname(h[!numeric.col])
  ceiling <- if (is.ordered(group)) 1 else 1-1/nlevels(group)
  if (!is.finite(lambda) || lambda < 0 || lambda >= ceiling ||
      (ceiling-lambda)/ceiling <= max(npDiscUpperRelTol(), 16*.Machine$double.eps))
    stop(if (density) "near-pooling categorical smoothing is unqualified for mixed nearest-neighbour density pairs"
         else "near-pooling ordered smoothing is unqualified for mixed nearest-neighbour CDF pairs", call. = FALSE)
  ann <- identical(bws$type, "adaptive_nn")
  n <- nrow(x)
  pkg <- getNamespaceName(environment(.np_physical_bandwidth))
  ranks <- vapply(h[numeric.col],function(value) {
    rank <- .Call("C_np_plot_ann_rank_decode",as.double(value),as.integer(n),PACKAGE=pkg)
    if (rank$extended || rank$distance.scale!=1 || rank$lookup<1L || rank$lookup+ann>n)
      stop("mixed nearest-neighbour ",if (density) "density" else "CDF"," pairs require an unscaled fitted rank",call.=FALSE)
    as.integer(rank$lookup+ann)
  },integer(1),USE.NAMES=FALSE)
  list(joint.nn.cdf=!density, mixed.nn.cdf=!density, mixed.nn.density=density, x=x, n=n, ann=ann,
       rank=ranks, lambda=lambda, kernel=bws$ckertype,
       numeric.coordinate=numeric.col, lower=lower, upper=upper,
       known=beta && !fitted.beta, plot.law=if (gaussian) "gaussian" else "inid", plot.calibration=calibration)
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
  category <- which(!state$numeric.coordinate)
  group <- state$x[[category]]
  levels <- seq_len(nlevels(group))
  thresholds <- unique(as.integer(grid[[category]]))
  upper <- thresholds > (length(levels)+1)/2
  density <- isTRUE(state[["mixed.nn.density",exact=TRUE]])
  if (density) {
    distance <- abs(outer(thresholds,levels,"-"))
    ordinal <- lapply(state$lambda*c(1,.5,.25),function(lambda) {
      if (is.ordered(group)) (1-lambda)/(1+lambda)*lambda^distance
      else ifelse(distance==0,1-lambda,lambda/(length(levels)-1L))
    })
  } else {
    ordinal <- lapply(c(1,.5,.25), function(scale)
      .np_udist_mixed_nn_ordered(thresholds, levels, scale*state$lambda, upper))
  }
  group.map <- match(as.integer(grid[[category]]),thresholds)
  if (length(j)==2L) {
    # Both radii use the complete resampled population, including the other levels.
    continuous <- state
    continuous$x <- state$x[j]
    plan <- .np_udist_joint_nn_plan(continuous,grid[j])
    plan$grid <- grid
    plan$ordinal <- ordinal
    plan$group <- as.integer(group)
    plan$group.map <- group.map
    if (!density) plan$upper <- cbind(plan$upper, upper[group.map])
    return(plan)
  }
  x <- state$x[[j]]
  target <- unique(grid[[j]])
  map <- match(grid[[j]],target)
  axis <- list(x=x, grid=target, order=order(x), map=map, ann=state$ann,
               rank=state$rank, bounds=c(state$lower,state$upper), bounded=TRUE,
               kernel=state$kernel, tail.pivot=median(x))
  if (density)
    return(list(joint.density=TRUE,mixed.nn.density=TRUE,grid=grid,axis=list(axis),
                ordinal=ordinal,group=as.integer(group),group.map=group.map))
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
  density <- isTRUE(plan[["mixed.nn.density",exact=TRUE]])
  if (any(!is.finite(radius)) || any(radius<=0))
    stop("zero or undefined literal mixed nearest-neighbour ", if (density) "density" else "CDF", " radius", call. = FALSE)
  delta <- outer(axis$grid, values, "-")
  weights <- counts[active]/length(sorted)
  layer <- function(i, h) {
    z <- plan$ordinal[[i]][plan$group.map,plan$group[active],drop=FALSE]
    if (density) {
      x <- .np_udens_joint_nn_rows(axis,values,delta,h)[axis$map,,drop=FALSE]
      return(drop((x*z) %*% weights))
    }
    x <- .np_udist_nn_kernel_rows(axis,values,delta,h,FALSE)[axis$map,,drop=FALSE]
    drop((x*z + plan$upper[,1L]*z + plan$upper[,2L]*x) %*% weights)
  }
  if (!corrected) return(layer(1L,radius))
  if (scale == 1) return(2*layer(2L,radius/sqrt(2))-layer(1L,radius))
  if (scale == 1/sqrt(2))
    return(2*layer(3L,radius/2)-layer(2L,radius/sqrt(2)))
  stop("unrecognized mixed CDF correction scale", call. = FALSE)
}

# Reuse the one-dimensional deletion windows. At a fixed ordered cutoff each
# scale has its own ordered donor row. Keep the observation order for the
# shared Gaussian multipliers across cutoffs.
.np_udist_mixed_nn_jackknife <- function(plan) {
  axis <- plan$axis[[1L]]
  density <- isTRUE(plan[["mixed.nn.density",exact=TRUE]])
  order <- axis$order
  axis$sorted <- axis$x[order]
  axis$rank <- axis$rank - as.integer(axis$ann)
  factor <- matrix(0, nrow(plan$grid), length(order))
  for (j in unique(plan$group.map)) {
    at <- which(plan$group.map == j)
    index <- unique(axis$map[at])
    part <- axis
    part$grid <- axis$grid[index]
    upper.x <- as.numeric(part$grid > part$tail.pivot)
    if (!density) upper.y <- plan$upper[at[1L],2L]
    donor <- function(p, x, delta, h, corrected) {
      layer <- function(scale, width) {
        ordered <- plan$ordinal[[scale]][j,plan$group[order]]
        if (density)
          return(sweep(.np_udens_joint_nn_rows(p,x,delta,width),2L,ordered,"*"))
        continuous <- .np_udist_nn_kernel_rows(p,x,delta,width,FALSE)
        sweep(continuous,2L,ordered,"*") + outer(upper.x,ordered) + upper.y*continuous
      }
      2*layer(2L,h/sqrt(2)) - layer(1L,h)
    }
    block <- .np_marginal_nn_jackknife(part,donor,if (density) "mixed density" else "mixed CDF")
    factor[at,] <- block[match(axis$map[at],index),,drop=FALSE]
  }
  factor
}

.np_udist_mixed_nn_gaussian <- function(plan, main, pilot, se, roots, counts, n,
                                        local, guard, alpha, size) {
  active <- se > 0
  raw <- standardized <- 0
  if (ncol(roots)) {
    raw <- unname(quantile(apply(abs(roots),2L,max),1-alpha,type=1L))
    if (any(active)) {
      pivot <- abs(roots[active,,drop=FALSE])/se[active]
      standardized <- unname(quantile(apply(pivot,2L,max),1-alpha,type=1L))
    }
  }
  gap <- abs(main-pilot)
  point <- pmax(qnorm(1-alpha/2)*se+gap, main-local[,1L], local[,2L]-main)
  # For each ordered cutoff the lower orthant is a scalar empirical CDF
  # with mass at positive infinity. Charge every fitted level, including
  # levels outside a displayed slice, when protecting the thresholds.
  levels <- ncol(plan$ordinal[[1L]])
  distance <- sqrt(log(2*levels/alpha)/(2*n))
  offset <- as.numeric(plan$upper[,1L] & plan$upper[,2L])
  lower <- pmax(0,counts/n-distance)-offset
  upper <- pmin(1,counts/n+distance)-offset
  .np_udist_nn_gaussian_envelope(main,se,point,gap,raw,standardized,guard,lower,upper,alpha,size)
}

.np_udist_nn_gaussian_envelope <- function(main,se,point,gap,raw,standardized,guard,lower,upper,alpha,size) {
  joint <- pmax(point,raw+gap,standardized*se+gap,main-guard[,1L],guard[,2L]-main,
                main-lower,upper-main)
  bonf <- pmax(joint,qnorm(1-alpha/(2*size))*se+gap)
  lim <- function(width) cbind(main-width,main+width)
  list(point=lim(point),joint=lim(joint),bonf=lim(bonf),critical=standardized)
}
