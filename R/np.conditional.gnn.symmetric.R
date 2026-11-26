.np_conditional_gnn_symmetric_limits <- function(plan,mu,pilot,score,se,crit,marginal,adjusted,alpha) {
  n <- length(plan$x); z <- qnorm(1-alpha/2); gap <- abs(mu-pilot)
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
  bf <- pmax(jt,adjusted+gap)
  lapply(list(pointwise=pt,simultaneous=jt,bonferroni=bf),function(w) {
    w[plan$edge.index] <- 0
    cbind(lower=mu-w,upper=mu+w)
  })
}

# Reuse identical multinomial counts over the entire requested grid. Only
# one tile's draws are retained. Workers recompute both selected radii.
.np_conditional_pairs_sd_draws <- function(plan, mu, B, alpha, family.size, tile.limit=Inf, family="generalized-pairs") {
  n <- length(plan$x); m <- length(mu)
  wave <- as.integer(min(B,256L,max(1,floor(8*1024^2/(4*n)))))
  fixed <- 8*(16*as.double(n)*(length(plan$gx)+length(plan$gy))+8*n*wave+
    6*sum(vapply(plan$indicator,function(z) as.double(length(z$standardized)),0))+
    24*m+12*as.double(B))
  per.row <- 8*(7*as.double(B)+8*wave)
  tile <- as.integer(min(m,tile.limit,floor((256*1024^2-fixed)/per.row)))
  if (is.na(tile) || tile<1L)
    stop("conditional pairs-SD inference exceeds the 256 MiB numerical workspace",call.=FALSE)
  active <- setdiff(seq_len(m),plan$edge.index)
  marginal <- adjusted <- se <- numeric(m)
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
  list(se=se,marginal=marginal,adjusted=adjusted,crit=critical,
       used=if (length(active)) B else 0L,bytes=fixed+tile*per.row)
}

