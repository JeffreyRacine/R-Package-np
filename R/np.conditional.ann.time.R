.np_conditional_nn_time <- function(plan, grid, h, B, alpha, band, selection, donor, layer, family, boundary.bytes=0) {
  n <- length(plan$x)
  m <- nrow(grid)
  size <- nrow(unique(grid))
  tail <- alpha/(2*size)
  joint <- band!="pointwise"
  # Keep the working time-block reference within the same per-process budget.
  k <- min(n,max(14L,ceiling(n^(2/3))))
  generalized <- identical(family,"generalized-pairs")
  if (generalized) k <- n
  extra <- boundary.bytes + 8*(16*as.double(m)+8*n+6*as.double(k)*min(64L,m))
  work <- .np_conditional_ann_workspace(n,m,length(plan$gx),length(plan$gy),B,alpha,size,extra)
  if (plan$cdf) plan$survival <- which(plan$gy>median(plan$y))
  shift <- as.double(plan$index[,2L] %in% plan$survival)
  original <- donor(plan,rep.int(1L,n))
  main <- layer(plan,original,1)
  center <- 2*main-layer(plan,original,sqrt(2))
  pilot <- 2*layer(plan,original,1/sqrt(2))-main
  draw <- .np_block_counts_drawer(n,B,selection$length,selection$law)
  sample <- .np_conditional_ann_sample(plan,center,B,work,family=family,draw=draw)
  if (any(!is.finite(c(sample$cuts,sample$se,sample$maxima))))
    stop("nonfinite temporal nearest-neighbour pairs process",call.=FALSE)
  radius <- unname(quantile(sample$maxima,1-alpha,type=1L))
  low <- pmin(center,pilot)
  high <- pmax(center,pilot)
  ref <- .np_conditional_nn_time_reference(plan,grid,selection,alpha,tail,joint,generalized)
  local <- ref$point
  full <- ref$joint
  combine <- function(left,right,reference) {
    cbind(pmin(shift+(low+left),reference[,1L]),pmax(shift+(high+right),reference[,2L]))
  }
  point <- combine(pmin(0,sample$cuts[2L,]-center),pmax(0,sample$cuts[3L,]-center),local)
  out <- list(pointwise=point)
  if (joint) {
    sim <- combine(-radius,radius,full)
    sim <- cbind(pmin(sim[,1L],point[,1L]),pmax(sim[,2L],point[,2L]))
    bon <- combine(pmin(0,sample$cuts[1L,]-center),pmax(0,sample$cuts[4L,]-center),full)
    out$simultaneous <- sim
    out$bonferroni <- cbind(pmin(bon[,1L],sim[,1L]),pmax(bon[,2L],sim[,2L]))
  }
  center <- shift+center
  if (plan$cdf) out <- lapply(out,function(v)
    cbind(pmax(pmin(0,center),v[,1L]),pmin(pmax(1,center),v[,2L])))
  list(center=center,original=shift+main,se=sample$se,bands=out,critical=radius,
       critical.units=if(plan$cdf)"CDF"else"density", B=B,alpha=alpha,law=selection$law,
       grid=grid,physical.bandwidth=h,correction="block-reference",block.selection=selection,
       calibration="pairs-percentile",estimated.numerical.bytes=work$bytes,
       conditioning="fitted neighbour counts held fixed, radii recomputed on each ordered pairs resample",
       scope=if (generalized) "experimental finite-panel weak-dependence conditional generalized-neighbour bands"
             else "experimental finite-panel weak-dependence conditional adaptive-neighbour bands",
       endpoint.construction=if (generalized) "paired time-block percentiles, bandwidth sensitivity and local block-count intervals with conditioning-edge and response-window references"
             else "paired time-block percentiles, bandwidth sensitivity and local block-count intervals",
       resolution.limited=band %in% c("all","bonferroni") && B*tail<1)
}

.np_conditional_signed_cdf <- function(u,kernel,upper) {
  u[,upper] <- -u[,upper,drop=FALSE]
  if (identical(kernel,"gaussian")) Y <- pnorm(u)
  else if (identical(kernel,"uniform")) {
    Y <- u
    Y[] <- pmin(1,pmax(0,(1+u)/2))
  } else {
    v <- pmin(1,pmax(-1,as.vector(u)/sqrt(5)))
    Y <- matrix((1+v)^2*(2-v)/4,nrow(u),ncol(u))
  }
  Y[,upper] <- -Y[,upper,drop=FALSE]
  Y
}

.np_conditional_time_profile_reference <- function(plan, grid, selection, alpha, tail,
                                                   joint, generalized, widths = NULL) {
  beta.density <- is.null(widths) && !plan$cdf && identical(plan[["kernel"]], "beta")
  response.bounds <- if (beta.density) c(0, 1)
  if (beta.density) grid$y <- plan$gy[plan$index[, 2L]]
  n <- length(plan$x)
  count <- min(n, max(14L, ceiling(n^(2/3))))
  if (generalized) {
    fitted.count <- round(sqrt(as.double(plan$rank[1L]) * plan$rank2))
    count <- unique(c(count, min(n, max(4L, fitted.count))))
  }
  first.scale <- plan[["conditioning.distance.scale"]]
  second.scale <- plan[["second.distance.scale"]]
  point <- full <- matrix(NA_real_, nrow(grid), 2L)
  for (target in unique(plan$index[, 1L])) {
    rows <- which(plan$index[, 1L] == target)
    dx <- abs(plan$x - plan$gx[target])
    dz <- abs(plan$x2 - plan$gx2[target])
    if (is.null(widths)) {
      hx <- sort.int(dx, partial = plan$rank[1L])[plan$rank[1L]]
      hz <- sort.int(dz, partial = plan$rank2)[plan$rank2]
      if (!is.null(first.scale)) hx <- hx * first.scale
      if (!is.null(second.scale)) hz <- hz * second.scale
    } else {
      hx <- widths[1L]
      hz <- widths[2L]
    }
    if (!all(is.finite(c(hx, hz))) || min(hx, hz) <= 0)
      stop("conditional time-block reference has an unresolved predictor radius", call. = FALSE)
    distance <- sqrt((dx / hx)^2 + (dz / hz)^2)
    if (any(!is.finite(distance)))
      stop("conditional time-block reference distances are not representable", call. = FALSE)
    # Bound the local response-window workspace for long vertical profiles.
    for (first in seq.int(1L, length(rows), by = 16L)) {
      at <- rows[seq.int(first, min(first + 15L, length(rows)))]
      for (k in count) {
        v <- .np_conditional_time_local(distance, plan$y, 0, grid$y[at],
          rep.int(1L, length(at)), seq_along(at), plan$cdf, alpha, tail,
          selection$length, joint, neighbours = k, include.face = !plan$cdf,
          bounds = response.bounds, empirical = beta.density && isTRUE(plan$empirical.response))
        if (k == count[1L]) {
          point[at, ] <- v$point
          if (joint) full[at, ] <- v$full
        } else {
          point[at, 1L] <- pmin(point[at, 1L], v$point[, 1L])
          point[at, 2L] <- pmax(point[at, 2L], v$point[, 2L])
          if (joint) {
            full[at, 1L] <- pmin(full[at, 1L], v$full[, 1L])
            full[at, 2L] <- pmax(full[at, 2L], v$full[, 2L])
          }
        }
      }
    }
  }
  if (beta.density) {
    point <- point / plan$physical.span
    if (joint) full <- full / plan$physical.span
  }
  list(point = point, joint = full)
}

.np_conditional_nn_time_reference <- function(plan, grid, selection, alpha, tail, joint, generalized) {
  if (!is.null(plan[["x2"]]))
    return(.np_conditional_time_profile_reference(plan, grid, selection, alpha, tail, joint, generalized))
  # Beta donors use the unit support. Compare the local and edge references
  # with the same normalized targets while preserving the returned physical grid.
  if (identical(plan$conditioning.kernel,"beta"))
    grid$x <- plan$gx[plan$index[,1L]]
  beta.density <- !plan$cdf && identical(plan$kernel,"beta")
  bounds <- plan$response.bounds
  if (beta.density) {
    grid$y <- plan$gy[plan$index[,2L]]
    bounds <- c(0,1)
  }
  n <- length(plan$x)
  m <- nrow(grid)
  local <- full <- matrix(0,m,2L)
  short.density <- !plan$cdf && !is.null(plan[["conditioning.distance.scale",exact=TRUE]]) &&
    plan$conditioning.kernel %in% c("epanechnikov","uniform")
  if (generalized || short.density) {
    x.range <- range(plan$x)
    add <- function(rows,neighbours) {
      x <- grid$x[rows]; y <- grid$y[rows]
      gx <- unique(x); gy <- unique(y)
      .np_conditional_time_local(plan$x,plan$y,gx,gy,match(x,gx),match(y,gy),
        plan$cdf,alpha,tail,selection$length,joint,neighbours,include.face=TRUE,
        bounds=bounds,empirical=isTRUE(plan$empirical.response))
    }
    hull <- function(a,b) cbind(pmin(a[,1L],b[,1L]),pmax(a[,2L],b[,2L]))
  }
  for (first in seq.int(1L,m,by=64L)) {
    i <- seq.int(first,min(m,first+63L))
    gx <- unique(grid$x[i]); gy <- unique(grid$y[i])
    v <- .np_conditional_time_local(plan$x,plan$y,gx,gy,match(grid$x[i],gx),match(grid$y[i],gy),
                                    plan$cdf,alpha,tail,selection$length,joint,
                                    bounds=bounds,empirical=isTRUE(plan$empirical.response))
    local[i,] <- v$point
    if (joint) full[i,] <- v$full
    if (generalized) {
      v <- add(i,min(n,max(4L,plan$rank[1L])))
      local[i,] <- hull(local[i,,drop=FALSE],v$point)
      if (joint) full[i,] <- hull(full[i,,drop=FALSE],v$full)
    }
    if (generalized || short.density) {
      near <- if (short.density) i else i[grid$x[i]<=x.range[1L] | grid$x[i]>=x.range[2L]]
      if (length(near)) {
        v <- add(near,max(4L,ceiling(sqrt(plan$rank[1L]))))
        local[near,] <- hull(local[near,,drop=FALSE],v$point)
        if (joint) full[near,] <- hull(full[near,,drop=FALSE],v$full)
      }
    }
  }
  if (beta.density) {
    local <- local/plan$physical.span
    if (joint) full <- full/plan$physical.span
  }
  list(point=local,joint=full)
}

# Known continuous support faces have exact CDF values. Exclude them before
# choosing the multiplicity correction or drawing any block counts.
.np_conditional_bounded_time_cdf <- function(plan, grid, h, B, alpha, band, selection,
                                              donor, layer, family, paired.sd, asymmetric,
                                              response.bounds=plan$response.bounds, reference.bytes=0) {
  plan$time.pivot <- median(plan$y)
  generalized <- identical(family,"generalized-pairs")
  if (generalized) plan$response$tail.pivot <- plan$time.pivot
  evaluate <- function(active, g, boundary.bytes) {
    boundary.bytes <- boundary.bytes + reference.bytes
    p <- if (length(active) == nrow(grid)) plan else .np_conditional_range_tile(plan,active,generalized)
    if (paired.sd || (identical(plan$kernel,"beta") && identical(plan$conditioning.kernel,"beta")))
      .np_conditional_nn_time_sd(p,g,h,B,alpha,band,selection,donor,layer,family,
                                 asymmetric,boundary.bytes,percentile=!paired.sd)
    else .np_conditional_nn_time(p,g,h,B,alpha,band,selection,donor,layer,family,boundary.bytes)
  }
  calibration <- if (asymmetric) "asymmetric-sd" else if (paired.sd) "symmetric-sd" else "pairs-percentile"
  .np_conditional_time_cdf_faces(grid,response.bounds,plan$empirical.response,h,alpha,
                                 band,selection,calibration,evaluate)
}

.np_conditional_time_cdf_faces <- function(grid,response.bounds,empirical,h,alpha,band,
                                            selection,calibration,evaluate) {
  faces <- !empirical & grid$y %in% response.bounds
  boundary.bytes <- if (any(faces)) 8*32*as.double(nrow(grid)) else 0
  if (boundary.bytes > 256*1024^2)
    stop("conditional bounded time-block panel exceeds the 256 MiB workspace",call.=FALSE)
  active <- which(!faces)
  edge <- as.double(grid$y == response.bounds[2L])
  if (length(active)) {
    g <- if (any(faces)) grid[active,,drop=FALSE] else grid
    z <- evaluate(active,g,boundary.bytes)
    if (any(faces)) {
      for (field in c("original","center","se")) {
        full <- if (field == "se") numeric(nrow(grid)) else edge
        full[active] <- z[[field]]
        z[[field]] <- full
      }
      z$bands <- lapply(z$bands,function(bounds) {
        full <- cbind(edge,edge)
        full[active,] <- bounds
        colnames(full) <- colnames(bounds)
        full
      })
      z$grid <- grid
    }
  } else {
    scopes <- if (band == "pointwise") "pointwise" else c("pointwise","simultaneous","bonferroni")
    bounds <- cbind(lower=edge,upper=edge)
    bands <- rep(list(bounds),length(scopes))
    names(bands) <- scopes
    z <- list(center=edge,original=edge,se=numeric(nrow(grid)),bands=bands,
      B=0L,alpha=alpha,law=selection$law,correction="block-reference",grid=grid,
      physical.bandwidth=h,block.selection=selection,critical=0,critical.units="deterministic CDF",
      calibration=calibration,
      scope="known continuous response support endpoints",endpoint.construction="exact CDF at known support endpoints",
      estimated.numerical.bytes=boundary.bytes,resolution.limited=FALSE)
  }
  z$structural.endpoints <- which(faces)
  z
}
