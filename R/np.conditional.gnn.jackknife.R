# Deleting a donor changes a selected kth query radius to either the original
# radius or the (k+1)th. The two coordinates can change independently.
.np_conditional_gnn_delete_layers <- function(plan, donors) {
  next.donors <- donors
  next.donors$rx <- .np_marginal_nn_radius(sort(plan$x),plan$gx,plan$rank[1L]+1L)
  next.donors$ry <- .np_marginal_nn_radius(sort(plan$y),plan$gy,plan$rank[2L]+1L)
  make <- function(scale) {
    lapply(seq_len(4L),function(v) {
      d <- donors
      if (v %in% c(2L,4L)) d$rx <- next.donors$rx
      if (v %in% c(3L,4L)) d$ry <- next.donors$ry
      .np_conditional_gnn_layer(plan,d,scale,rows=TRUE)
    })
  }
  list(main=make(1),wide=make(sqrt(2)),
       change.x=sweep(abs(outer(plan$x,plan$gx,"-")),2L,donors$rx,"<="),
       change.y=sweep(abs(outer(plan$y,plan$gy,"-")),2L,donors$ry,"<="))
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
  per.target <- 8*(12*as.double(n)+if(simulate) 12*as.double(B) else 0)
  tile <- as.integer(min(128L,m,floor((256*1024^2-fixed)/per.target)))
  if (is.na(tile) || tile<1L)
    stop("conditional neighbour jackknife exceeds the 256 MiB numerical workspace",call.=FALSE)
  se <- numeric(m);local.sd <- local.gap <- local.mean <- numeric(m)
  raw <- student <- auxiliary <- numeric(if(simulate) B else 1L)
  if (length(active)) cache <- .np_conditional_gnn_delete_layers(plan,d)
  if (simulate) {
    seed <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
    .np_bias_replay_check("gaussian",1L,length(active)>tile,retained=FALSE,seed=seed)
    end <- NULL
  }
  if (length(active)) for (first in seq.int(1L,length(active),by=tile)) {
    ids <- active[seq.int(first,min(length(active),first+tile-1L))]
    F <- .np_conditional_gnn_delete_factor(plan,cache,ids)
    se[ids] <- sqrt(rowSums(F^2)); auxiliary.rows <- matrix(0,length(ids),n)
    for (part in plan$indicator) {
      loc <- match(ids,part$rows)
      present <- which(!is.na(loc))
      if (!length(present)) next
      j <- loc[present]; at <- ids[present]
      local.mean[at] <- part$level[j];local.sd[at] <- part$se[j];local.gap[at] <- part$gap[j]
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
  z <- qnorm(1-alpha/2); gap <- abs(mu-pilot)
  distance <- function(half) {
    low <- pmax(0,local.mean-local.gap-half)
    high <- local.mean+local.gap+half
    if (plan$cdf) high <- pmin(1,high)
    pmax(mu-low,high-mu)
  }
  pt <- pmax(z*se+gap,distance(z*local.sd),mu-score[,1L],score[,2L]-mu)
  if (!plan$cdf && plan$kernel %in% c("gaussian","epanechnikov")) {
    # The local response mass divided by its physical window length
    # estimates an average density. Its discrepancy is a working safeguard
    # for smooth radial responses, not an exact point-density interval.
    for (part in plan$indicator) {
      k <- length(part$ids)
      q <- as.integer(min(k-1L,max(3L,round(k*plan$rank[2L]/n))))
      target <- plan$gy[plan$index[part$rows,2L]]
      radius <- .np_marginal_nn_radius(sort(plan$y[part$ids]),target,q)
      width <- 2*radius*plan$physical.span
      if (any(!is.finite(width)) || any(width<=0))
        stop("undefined conditional density reference spacing",call.=FALSE)
      mass <- .np_orthant_count_limits(q,k,alpha/2)
      ids <- part$rows
      pt[ids] <- pmax(pt[ids],mu[ids]-mass[1L]/width+part$gap,
                       mass[2L]/width-mu[ids]+part$gap)
    }
  }
  jt <- pmax(pt,pmax(crit["raw"],crit["standard"]*se)+gap,
              distance(pmax(z,crit["local"])*local.sd))
  bf <- pmax(jt,qnorm(1-alpha/(2*max(1L,size)))*se+gap)
  bands <- lapply(list(pointwise=pt,simultaneous=jt,bonferroni=bf),function(w) {
    w[plan$edge.index] <- 0
    cbind(lower=mu-w,upper=mu+w)
  })
  list(center=mu, original=original,se=se,bands=bands,critical=unname(crit["standard"]),
       critical.raw=unname(crit["raw"]),critical.units="standard deviations",alpha=alpha,
       B=if (simulate) B else 0L,physical.bandwidth=h,grid=grid,law="gaussian",
       correction="nearest-jackknife",calibration="symmetric-sd",
       conditioning="fitted ranks held fixed, physical radii recomputed for every deletion",
       endpoint.construction=if (!plan$cdf && plan$kernel %in% c("gaussian","epanechnikov"))
         "complete delete-one Gaussian process, donor score, local HC3 and response-spacing envelopes" else
         "complete delete-one Gaussian process, raw and studentized finite-grid maxima, donor score and local HC3 envelope",
       scope=if (plan$cdf) "experimental generalized-neighbour conditional CDF on the returned grid" else "experimental generalized-neighbour conditional density on the returned grid",
       structural.endpoints=as.integer(plan$edge.index),resolution.limited=FALSE,
       estimated.numerical.bytes=fixed+tile*per.target)
}
