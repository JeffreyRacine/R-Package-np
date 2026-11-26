# Frozen beta support from the original sample. The returned CDF at a sample
# extreme need not be the population CDF at that coordinate.
.np_conditional_range_pairs <- function(plan, grid, response, h, B, alpha, band, gnn) {
  n <- length(response); m <- nrow(grid); size <- nrow(unique(grid))
  limit <- 256*1024^2
  base <- 8*(20*as.double(n)+32*as.double(m)+8*as.double(B))
  wave <- min(B,128L,floor((limit-base)/(8*8*as.double(n))))
  cost <- 8*(24*as.double(n)+8*as.double(B)+8*wave)
  tile <- floor(min(128L,(limit-base-8*4*as.double(n)*wave)/cost))
  if (!is.finite(tile) || tile<1L || wave<1L)
    stop("empirical-range beta pairs exceeds the 256 MiB numerical workspace",call.=FALSE)
  cdf <- plan$cdf
  donor <- if(gnn) .np_conditional_gnn_donors else .np_conditional_ann_donors
  layer <- if(gnn) .np_conditional_gnn_layer else .np_conditional_ann_layer
  owner <- if(gnn) "generalized-pairs" else "nearest-pairs"
  probs <- c(alpha/(2*size),alpha/2,1-alpha/2,1-alpha/(2*size))
  initial <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
  .np_bias_replay_check("inid",1L,m>tile,seed=initial)
  ending <- NULL
  maximum <- numeric(B)
  original <- center <- delta <- se <- numeric(m)
  cuts <- matrix(0,m,4L)
  point <- panel <- matrix(0,m,2L)
  for (first in seq.int(1L,m,by=tile)) {
    at <- seq.int(first,min(m,first+tile-1L))
    p <- plan
    idx <- plan$index[at,,drop=FALSE]
    ix <- unique(idx[,1L]); iy <- unique(idx[,2L])
    p$gx <- plan$gx[ix]; p$gy <- plan$gy[iy]
    p$index <- cbind(match(idx[,1L],ix),match(idx[,2L],iy))
    if(gnn)p$response$grid <- p$gy
    d <- donor(p,rep.int(1L,n))
    a <- layer(p,d,1)
    original[at] <- a; center[at] <- 2*a-layer(p,d,sqrt(2))
    delta[at] <- abs(2*layer(p,d,1/sqrt(2))-a-center[at])
    buf <- .np_bias_stream(initial,{
      drawn <- matrix(0,length(at),B)
      for(i in seq.int(1L,B,by=wave)){
        cols <- seq.int(i,min(B,i+wave-1L))
        block <- .np_conditional_pairs_wave(p,n,length(cols),owner,length(at)+as.integer(gnn))
        drawn[,cols] <- block[seq_along(at),,drop=FALSE]
      }
      drawn
    })
    if(!is.null(ending) && !identical(ending,buf$end))
      stop("empirical-range beta pairs stream diverged across evaluation tiles",call.=FALSE)
    ending <- buf$end
    roots <- buf$value-center[at]
    scales <- apply(roots,1L,sd); active <- scales>0
    if(any(!is.finite(roots)) || any(!is.finite(scales)) ||
       (any(!active) && any(roots[!active,,drop=FALSE]!=0)))
      stop("empirical-range beta pairs has unresolved sampling variation",call.=FALSE)
    se[at] <- scales
    if(any(active)) maximum <- pmax(maximum,apply(abs(roots[active,,drop=FALSE]/sqrt(scales[active])),2L,max))
    cuts[at,] <- t(vapply(seq_along(at),function(j)
      quantile(buf$value[j,],probs,type=1L,names=FALSE),numeric(4L)))
    gy <- unique(grid$y[at])
    ref <- if(cdf) .np_conditional_bounded_reference(plan$x,response,p$gx,gy,p$index[,1L],p$index[,2L],alpha,size,TRUE)
      else .np_conditional_density_spacing(plan$x,response,p$gx,gy,p$index[,1L],p$index[,2L],range(response),alpha,size,TRUE,estimated.hull=TRUE)
    point[at,] <- ref$point; panel[at,] <- ref$joint
  }
  assign(".Random.seed",ending,.GlobalEnv)
  crit <- unname(quantile(maximum,1-alpha,type=1L))
  distance <- crit*sqrt(se)
  if(cdf) {
    panel[,1L] <- pmax(0,pmin(point[,1L],panel[,1L]))
    panel[,2L] <- pmin(1,pmax(point[,2L],panel[,2L]))
  }
  pw <- cbind(pmin(center,cuts[,2L],point[,1L])-delta,pmax(center,cuts[,3L],point[,2L])+delta)
  sim <- cbind(pmin(pw[,1L],center-distance-delta,panel[,1L]),pmax(pw[,2L],center+distance+delta,panel[,2L]))
  bonf <- cbind(pmin(sim[,1L],cuts[,1L]-delta),pmax(sim[,2L],cuts[,4L]+delta))
  bands <- lapply(list(pointwise=pw,simultaneous=sim,bonferroni=bonf),function(v) {
    if(cdf){v[,1L] <- pmax(pmin(center,0),v[,1L]);v[,2L] <- pmin(pmax(center,1),v[,2L])}
    colnames(v) <- c("lower","upper");v
  })
  list(center=center,original=original,se=se,bands=bands,critical=crit,
       critical.units="paired deviation divided by square root of pointwise standard deviation",
       alpha=alpha,B=B,physical.bandwidth=h,grid=grid,law="inid",correction="nearest-pairs",
       calibration="pairs-percentile",conditioning="selected ranks and observed response support held fixed; paired radii recomputed",
       endpoint.construction="signed paired percentiles, partially standardized maximum, local response reference and pilot sensitivity",
       scope="experimental empirical-range beta conditional level on the finite grid",
       structural.endpoints=integer(),resolution.limited=B*alpha/(2*size)<1,
       estimated.numerical.bytes=base+8*4*as.double(n)*wave+min(m,tile)*cost)
}

