# Deleting a donor changes a selected kth query radius to either the original
# radius or the (k+1)th. The two coordinates can change independently.
.np_conditional_gnn_delete_layers <- function(plan, donors) {
  if (!is.null(plan[["x2"]]))
    return(.np_conditional_gnn_delete_layers_two(plan, donors))
  cutoff <- donors
  if (!is.null(plan[["delete.request"]])) {
    radii <- .np_conditional_delete_radii(plan, donors, FALSE)
    donors <- radii$current
    next.donors <- radii$following
    cutoff <- radii$cutoff
  } else {
    next.donors <- donors
    next.donors$rx <- .np_marginal_nn_radius(sort(plan$x),plan$gx,plan$rank[1L]+1L)
    next.donors$ry <- .np_marginal_nn_radius(sort(plan$y),plan$gy,plan$rank[2L]+1L)
  }
  make <- function(scale) {
    lapply(seq_len(4L),function(v) {
      d <- donors
      if (v %in% c(2L,4L)) d$rx <- next.donors$rx
      if (v %in% c(3L,4L)) d$ry <- next.donors$ry
      .np_conditional_gnn_layer(plan,d,scale,rows=TRUE)
    })
  }
  list(main=make(1),wide=make(sqrt(2)),
       change.x=sweep(abs(outer(plan$x,plan$gx,"-")),2L,cutoff$rx,"<="),
       change.y=sweep(abs(outer(plan$y,plan$gy,"-")),2L,cutoff$ry,"<="))
}

# Four conditioning-weight matrices and two response matrices per scale.
# The factor owner uses group = 1 + change.x + 2*change.y. Its original
# first-predictor and response bits keep their places; the second predictor
# contributes four to the conditioning state.
.np_conditional_gnn_delete_layers_two <- function(plan, donors) {
  cutoff <- donors
  if (!is.null(plan[["delete.request"]])) {
    radii <- .np_conditional_delete_radii(plan, donors, FALSE)
    donors <- radii$current
    next.x <- radii$following$rx
    next.z <- radii$following$rx2
    next.y <- radii$following$ry
    cutoff <- radii$cutoff
  } else {
    next.x <- .np_marginal_nn_radius(plan$x[plan$ox], plan$gx, plan$rank[1L] + 1L)
    next.z <- .np_marginal_nn_radius(plan$x2[plan$ox2], plan$gx2, plan$rank2 + 1L)
    next.y <- .np_marginal_nn_radius(plan$y[plan$oy], plan$gy, plan$rank[2L] + 1L)
  }
  make <- function(scale) {
    changed <- donors
    changed$ry <- next.y
    response.next <- .np_conditional_gnn_layer(plan, changed, scale, rows = TRUE)$y
    original <- .np_conditional_gnn_layer(plan, donors, scale, rows = TRUE)
    layers <- vector("list", 8L)
    for (slot in c(1L, 2L, 5L, 6L)) {
      row <- original
      if (slot != 1L) {
        changed <- donors
        if (slot %in% c(2L, 6L)) changed$rx <- next.x
        if (slot >= 5L) changed$rx2 <- next.z
        row <- .np_conditional_gnn_layer(plan, changed, scale, weights = TRUE)
        row$y <- original$y
      }
      layers[[slot]] <- row
      layers[[slot + 2L]] <- list(w = row$w, y = response.next,
        val = unname(crossprod(row$w, t(response.next))[plan$index]))
    }
    layers
  }
  within.radius <- function(data, target, radius)
    sweep(abs(outer(data, target, "-")), 2L, radius, "<=")
  change.x <- within.radius(plan$x, plan$gx, cutoff$rx) +
    4L * within.radius(plan$x2, plan$gx2, cutoff$rx2)
  list(main = make(1), wide = make(sqrt(2)), change.x = change.x,
       change.y = within.radius(plan$y, plan$gy, cutoff$ry))
}

.np_conditional_gnn_delete_factor <- function(plan, cache, targets) {
  n <- length(plan$x)
  leave <- matrix(0,length(targets),n)
  evaluate <- function(layer, donors, ix, iy, row) {
    w <- layer$w[,ix]; response <- layer$y[iy,]; v <- layer$val[row]
    take <- w[donors]
    ans <- numeric(length(donors))
    regular <- take <= .5
    ans[regular] <- v + (take[regular]/(1-take[regular]))*(v-response[donors[regular]])
    # For a dominant omitted weight, sum the remaining terms directly. This
    # uses exactly the same normalized weights and fitted response rows.
    for (j in which(take>.5)) {
      remaining <- w[-donors[j]]
      mass <- sum(remaining)
      if (!is.finite(mass) || mass<=0)
        stop("delete-one conditional fit has zero remaining conditioning mass",call.=FALSE)
      ans[j] <- sum((remaining/mass)*response[-donors[j]])
    }
    ans
  }
  for (j in seq_along(targets)) {
    row <- targets[j]; ix <- plan$index[row,1L]; iy <- plan$index[row,2L]
    group <- 1L+cache$change.x[,ix]+2L*cache$change.y[,iy]
    for (v in unique(group)) {
      donors <- which(group==v)
      leave[j,donors] <- 2*evaluate(cache$main[[v]],donors,ix,iy,row)-
        evaluate(cache$wide[[v]],donors,ix,iy,row)
    }
  }
  if (any(!is.finite(leave))) stop("nonfinite conditional delete-one fit",call.=FALSE)
  -sqrt((n-1)/n)*(leave-rowMeans(leave))
}

.np_conditional_gnn_gaussian <- function(plan,d,grid,h,mu,pilot,original,score,B,alpha,band) {
  n <- length(plan$x);m <- length(mu); nx <- length(plan$gx);ny <- length(plan$gy)
  active <- setdiff(seq_len(m),plan$edge.index)
  size <- nrow(unique(grid[active,,drop=FALSE]))
  simulate <- length(active)>0L && band!="pointwise"
  # Eight pairs of radius settings plus the localized HC3 factors. Only the
  # current grid tile and its bootstrap vectors are retained at each step.
  fixed <- 8*(36*as.double(n)*(nx+ny)+20*m+12*as.double(B)+8*n*min(B,128L)+
    4*sum(vapply(plan$indicator,function(part) as.double(length(part$standardized)),0)))
  if (!is.null(plan[["x2"]])) {
    # Additional conditioning states at both scales, working matrices for
    # the second coordinate, cross-products, and paired target lookups.
    fixed <- fixed + 8*(16*as.double(n)*nx + 4*as.double(nx)*ny + 16*as.double(m))
  }
  if (!is.null(plan[["second.mass.bytes"]])) fixed <- fixed + plan[["second.mass.bytes"]]
  if (!is.null(plan[["delete.request"]])) fixed <- fixed + 8*16*as.double(n)
  per.target <- 8*(12*as.double(n)+if(simulate) 12*as.double(B) else 0)
  tile <- as.integer(min(128L,m,floor((256*1024^2-fixed)/per.target)))
  if (is.na(tile) || tile<1L)
    stop("conditional neighbour jackknife exceeds the 256 MiB numerical workspace",call.=FALSE)
  se <- numeric(m)
  raw <- student <- auxiliary <- numeric(if(simulate) B else 1L)
  adaptive <- isTRUE(plan$adaptive.delete)
  factor <- if (adaptive) .np_conditional_ann_delete_factor else .np_conditional_gnn_delete_factor
  if (length(active)) cache <- if (adaptive) .np_conditional_ann_delete_layers(plan,d) else .np_conditional_gnn_delete_layers(plan,d)
  if (simulate) {
    seed <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
    .np_bias_replay_check("gaussian",1L,length(active)>tile,retained=FALSE,seed=seed)
    end <- NULL
  }
  if (length(active)) for (first in seq.int(1L,length(active),by=tile)) {
    ids <- active[seq.int(first,min(length(active),first+tile-1L))]
    F <- factor(plan,cache,ids)
    se[ids] <- sqrt(rowSums(F^2)); auxiliary.rows <- matrix(0,length(ids),n)
    for (part in plan$indicator) {
      loc <- match(ids,part$rows)
      present <- which(!is.na(loc))
      if (!length(present)) next
      j <- loc[present]
      rows <- which(part$se>0 & !(part$rows %in% plan$edge.index))
      pos <- match(j,rows);ok <- which(!is.na(pos))
      if (length(ok)) auxiliary.rows[present[ok],part$ids] <- part$standardized[pos[ok],,drop=FALSE]
    }
    if (simulate) {
      stream <- .np_bias_stream(seed,.np_bias_process_draws(rbind(F,auxiliary.rows),B,"gaussian",1L))
      if (!is.null(end) && !identical(end,stream$end)) stop("conditional Gaussian draw replay diverged",call.=FALSE)
      end <- stream$end
      J <- stream$value[seq_along(ids),,drop=FALSE]
      A <- stream$value[length(ids)+seq_along(ids),,drop=FALSE]
      raw <- pmax(raw,apply(abs(J),2L,max))
      live <- which(se[ids]>0)
      if (length(live)) student <- pmax(student,apply(abs(J[live,,drop=FALSE]/se[ids[live]]),2L,max))
      auxiliary <- pmax(auxiliary,apply(abs(A),2L,max))
    }
  }
  if (simulate) assign(".Random.seed",end,envir=.GlobalEnv)
  crit <- vapply(list(raw=raw,standard=student,local=auxiliary),quantile,0,
                 probs=1-alpha,type=1L,names=FALSE)
  bands <- .np_conditional_gnn_symmetric_limits(plan,mu,pilot,score,se,crit,
    qnorm(1-alpha/2)*se,qnorm(1-alpha/(2*max(1L,size)))*se,alpha)
  list(center=mu, original=original,se=se,bands=bands,critical=unname(crit["standard"]),
       critical.raw=unname(crit["raw"]),critical.units="standard deviations",alpha=alpha,
       B=if (simulate) B else 0L,physical.bandwidth=h,grid=grid,law="gaussian",
       correction="nearest-jackknife",calibration="symmetric-sd",
       conditioning="fitted ranks held fixed, physical radii recomputed for every deletion",
       endpoint.construction=if (isTRUE(plan[["studentized.outer"]]))
         "complete delete-one Gaussian process, studentized finite-grid maximum, donor score and local HC3 envelope" else if (!adaptive && !plan$cdf && plan$kernel %in% c("gaussian","epanechnikov"))
         "complete delete-one Gaussian process, donor score, local HC3 and response-spacing envelopes" else
         "complete delete-one Gaussian process, raw and studentized finite-grid maxima, donor score and local HC3 envelope",
       scope=paste("experimental",if(adaptive)"adaptive-neighbour" else "generalized-neighbour",
                   if(plan$cdf)"conditional CDF" else "conditional density","on the returned grid"),
       structural.endpoints=as.integer(plan$edge.index),resolution.limited=FALSE,
       estimated.numerical.bytes=fixed+tile*per.target)
}

# Calibration at a fixed requested neighbour count uses n-1 training rows in
# each deletion. The deleted donor changes the unscaled kth radius to either
# its original or its next order statistic. Apply the distance multiplier
# only to the kernel weights, after finding each unscaled membership cutoff.
.np_conditional_delete_radii <- function(plan, donors, adaptive) {
  size <- length(plan$x) - 1L
  rank <- .Call("C_np_plot_ann_rank_decode", as.double(plan$delete.request), size,
                PACKAGE = getNamespaceName(environment(.np_physical_bandwidth)))
  values <- list(rx=plan$x, ry=plan$y)
  targets <- list(rx=plan$gx, ry=plan$gy)
  if (!is.null(plan[["x2"]])) {
    values <- list(rx=plan$x, rx2=plan$x2, ry=plan$y)
    targets <- list(rx=plan$gx, rx2=plan$gx2, ry=plan$gy)
  }
  if (adaptive) targets <- values
  current <- following <- donors
  cutoff <- vector("list", length(values))
  names(cutoff) <- names(values)
  for (j in seq_along(values)) {
    column <- names(values)[j]
    sorted <- sort(values[[j]])
    k <- rank$lookup[j] + as.integer(adaptive)
    raw <- .np_marginal_nn_radius(sorted, targets[[j]], k)
    advanced <- .np_marginal_nn_radius(sorted, targets[[j]], k + 1L)
    cutoff[[column]] <- raw
    current[[column]] <- raw * rank$distance.scale[j]
    following[[column]] <- advanced * rank$distance.scale[j]
    zero.allowed <- identical(column, "ry") && isTRUE(plan$cdf)
    if (any(!is.finite(sqrt(2) * following[[column]])) || any(current[[column]] < 0) ||
        (!zero.allowed && any(current[[column]] == 0)))
      stop("conditional delete-one kernel radius is undefined or unrepresentable", call. = FALSE)
  }
  list(current=current, following=following, cutoff=cutoff)
}
