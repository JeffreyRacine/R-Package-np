.np_conditional_local_density_spacing <- function(plan,part,alpha) {
  k <- length(part$ids)
  q <- as.integer(min(k-1L,max(3L,round(k*plan$rank[2L]/length(plan$x)))))
  target <- plan$gy[plan$index[part$rows,2L]]
  radius <- .np_marginal_nn_radius(sort(plan$y[part$ids]),target,q)
  width <- 2*radius*plan$physical.span
  if (any(!is.finite(width)) || any(width<=0))
    stop("undefined conditional density reference spacing",call.=FALSE)
  mass <- .np_orthant_count_limits(q,k,alpha/2)
  list(lower=mass[1L]/width,upper=mass[2L]/width)
}

.np_conditional_gnn_symmetric_limits <- function(plan,mu,pilot,score,se,crit,marginal,adjusted,alpha) {
  z <- qnorm(1-alpha/2); gap <- abs(mu-pilot)
  local.mean <- local.sd <- local.gap <- numeric(length(mu))
  for (part in plan$indicator) {
    at <- part$rows;local.mean[at] <- part$level;local.sd[at] <- part$se;local.gap[at] <- part$gap
  }
  distance <- function(half) {
    low <- pmax(0,local.mean-local.gap-half)
    high <- local.mean+local.gap+half
    if (plan$cdf) high <- pmin(1,high)
    pmax(mu-low,high-mu)
  }
  pt <- pmax(marginal+gap,distance(z*local.sd),mu-score[,1L],score[,2L]-mu)
  if (isTRUE(plan$gnn) && !plan$cdf && plan$kernel %in% c("gaussian","epanechnikov")) {
    # The local response mass divided by its physical window length
    # estimates an average density. Its discrepancy is a working safeguard
    # for smooth radial responses, not an exact point-density interval.
    for (part in plan$indicator) {
      ref <- .np_conditional_local_density_spacing(plan,part,alpha)
      ids <- part$rows
      pt[ids] <- pmax(pt[ids],mu[ids]-ref$lower+part$gap,
                       ref$upper-mu[ids]+part$gap)
    }
  }
  gaussian.width <- crit["standard"] * se
  if (!isTRUE(plan[["studentized.outer"]]))
    gaussian.width <- pmax(crit["raw"], gaussian.width)
  local.cut <- pmax(z,crit["local"])
  outer <- plan[["outer.local.targets", exact=TRUE]]
  if (!is.null(outer)) local.cut <- ifelse(outer, local.cut, z)
  jt <- pmax(pt, gaussian.width+gap, distance(local.cut*local.sd))
  bf <- pmax(jt,adjusted+gap)
  lapply(list(pointwise=pt,simultaneous=jt,bonferroni=bf),function(w) {
    w[plan$edge.index] <- 0
    cbind(lower=mu-w,upper=mu+w)
  })
}

# Reuse identical multinomial counts over the entire requested grid. Only
# one tile's draws are retained. Workers recompute both selected radii.
.np_conditional_pairs_sd_draws <- function(plan, mu, B, alpha, family.size, tile.limit=Inf, family="generalized-pairs", directional=FALSE) {
  n <- length(plan$x); m <- length(mu)
  wave <- as.integer(min(B,256L,max(1,floor(8*1024^2/(4*n)))))
  fixed <- 8*(16*as.double(n)*(length(plan$gx)+length(plan$gy))+8*n*wave+
    6*sum(vapply(plan$indicator,function(z) as.double(length(z$standardized)),0))+
    24*m+12*as.double(B))
  if (!is.null(plan[["x2"]]))
    fixed <- fixed + .np_conditional_second_predictor_bytes(plan)
  per.row <- 8*(7*as.double(B)+8*wave)
  if (directional) {
    fixed <- fixed + 8*(8*as.double(m)+8*as.double(B))
    per.row <- per.row + 8*as.double(B)
  }
  tile <- as.integer(min(m,tile.limit,floor((256*1024^2-fixed)/per.row)))
  if (is.na(tile) || tile<1L)
    stop("conditional pairs-SD inference exceeds the 256 MiB numerical workspace",call.=FALSE)
  active <- setdiff(seq_len(m),plan$edge.index)
  marginal <- adjusted <- se <- numeric(m)
  if (directional) scales <- mcut <- acut <- matrix(0,m,2L)
  peak <- standardized <- auxiliary <- numeric(B)
  if (length(active)) {
    start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    .np_bias_replay_check("inid",NULL,length(active)>tile,seed=start)
    end <- NULL
    for (i in seq.int(1L,length(active),by=tile)) {
      at <- active[seq.int(i,min(length(active),i+tile-1L))]
      p <- plan
      p$index <- plan$index[at,,drop=FALSE]; p$edge.index <- integer();p$edge.value <- numeric()
      p$tile.label <- if (identical(family, "generalized-pairs")) "Conditional generalized-NN pairs SD" else "Conditional adaptive-NN pairs SD"
      # The additional return row is the maximum of the complete working
      # HC3 process. Its per-original multipliers are the same counts.
      stream <- .np_bias_stream(start,{
        Z <- matrix(0,length(at),B); local <- numeric(B)
        for (first in seq.int(1L,B,by=wave)) {
          ix <- seq.int(first,min(B,first+wave-1L))
          V <- .np_conditional_pairs_wave(p,n,length(ix),family,length(at)+1L)
          local[ix] <- V[length(at)+1L,]
          Z[,ix] <- V[seq_along(at),,drop=FALSE]
        }
        list(draws=Z,local=local)
      })
      if (!is.null(end) && !identical(end,stream$end))
        stop("conditional pairs-SD count stream diverged across grid tiles",call.=FALSE)
      end <- stream$end
      D <- stream$value$draws
      if (directional) {
        roots <- D - mu[at]
        piv <- .np_plot_ordered_pairs_sd(roots,alpha,family.size,TRUE,TRUE,"conditional nearest-pairs")
        if (any(piv$se<=0)) stop("conditional pairs-SD has unresolved interior bootstrap variation",call.=FALSE)
        se[at] <- piv$se
        scales[at,] <- piv$scales
        mcut[at,] <- piv$cuts[,1L]*piv$scales
        acut[at,] <- piv$cuts[,2L]*piv$scales
        peak <- pmax(peak,apply(abs(roots),2L,max))
        standardized <- pmax(standardized,piv$maximum)
        auxiliary <- pmax(auxiliary,stream$value$local)
        next
      }
      se[at] <- apply(D,1L,sd)
      roots <- abs(D-mu[at])
      tails <- vapply(seq_along(at),function(j)
        quantile(roots[j,],c(1-alpha,1-alpha/family.size),type=1L,names=FALSE),numeric(2L))
      marginal[at] <- tails[1L,];adjusted[at] <- tails[2L,]
      varying <- which(se[at]>0)
      if (any(!is.finite(se[at])) || length(varying)!=length(at))
        stop("conditional pairs-SD has unresolved interior bootstrap variation",call.=FALSE)
      peak <- pmax(peak,apply(roots,2L,max))
      standardized <- pmax(standardized,apply(roots/se[at],2L,max))
      auxiliary <- pmax(auxiliary,stream$value$local)
    }
    assign(".Random.seed",end,envir=.GlobalEnv)
  }
  critical <- vapply(list(raw=peak,standard=standardized,local=auxiliary),quantile,0,
    probs=1-alpha,type=1L,names=FALSE)
  if (directional)
    return(list(se=se,marginal=mcut,adjusted=acut,scales=scales,crit=critical,
                used=if (length(active)) B else 0L,bytes=fixed+tile*per.row))
  list(se=se,marginal=marginal,adjusted=adjusted,crit=critical,
       used=if (length(active)) B else 0L,bytes=fixed+tile*per.row)
}


.np_conditional_directional_nn_limits <- function(plan,mu,pilot,score,sample,alpha) {
  gap <- abs(mu-pilot)
  ends <- function(width) cbind(lower=mu-width[,1L]-gap,upper=mu+width[,2L]+gap)
  point <- ends(sample$marginal)
  point[,1L] <- pmin(point[,1L],score[,1L])
  point[,2L] <- pmax(point[,2L],score[,2L])
  width <- sample$crit["standard"] * sample$scales
  if (!isTRUE(plan[["studentized.outer"]])) width <- pmax(width,sample$crit["raw"])
  joint <- ends(width)
  z <- qnorm(1-alpha/2)
  for (part in plan$indicator) {
    at <- part$rows
    incorporate <- function(v,critical) {
      half <- critical*part$se
      low <- pmax(0,part$level-part$gap-half)
      high <- part$level+part$gap+half
      if (plan$cdf) high <- pmin(1,high)
      cbind(pmin(v[,1L],low),pmax(v[,2L],high))
    }
    point[at,] <- incorporate(point[at,,drop=FALSE],z)
    joint[at,] <- incorporate(joint[at,,drop=FALSE],max(z,sample$crit["local"]))
    if (isTRUE(plan$gnn) && !plan$cdf && plan$kernel %in% c("gaussian","epanechnikov")) {
      ref <- .np_conditional_local_density_spacing(plan,part,alpha)
      point[at,1L] <- pmin(point[at,1L],ref$lower-part$gap)
      point[at,2L] <- pmax(point[at,2L],ref$upper+part$gap)
    }
  }
  joint <- cbind(pmin(point[,1L],joint[,1L]),pmax(point[,2L],joint[,2L]))
  bon <- ends(sample$adjusted)
  bon <- cbind(pmin(joint[,1L],bon[,1L]),pmax(joint[,2L],bon[,2L]))
  lapply(list(pointwise=point,simultaneous=joint,bonferroni=bon),function(v) {
    if (plan$cdf) v <- cbind(pmax(pmin(0,mu),v[,1L]),pmin(pmax(1,mu),v[,2L]))
    if (length(plan$edge.index)) v[plan$edge.index,] <- mu[plan$edge.index]
    v
  })
}
