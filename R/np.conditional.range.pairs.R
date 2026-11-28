# Response support is held fixed across resamples. The returned CDF at a sample
# extreme need not be the population CDF at that coordinate.
.np_conditional_range_pairs <- function(plan, grid, response, h, B, alpha, band, gnn, empirical=TRUE, calibration="pairs-percentile") {
  n <- length(response); m <- nrow(grid)
  sd.band <- calibration %in% c("symmetric-sd","asymmetric-sd")
  asymmetric <- identical(calibration,"asymmetric-sd")
  radial <- !is.null(plan$response.bounds)
  faces <- if (radial && plan$cdf) grid$y %in% plan$response.bounds else rep(FALSE,m)
  structural <- faces & !empirical
  active.rows <- which(!structural)
  size <- nrow(unique(grid[active.rows,,drop=FALSE]))
  limit <- 256*1024^2
  base <- 8*(20*as.double(n)+32*as.double(m)+8*as.double(B))
  raw.density <- sd.band && !plan$cdf && !gnn && identical(plan$kernel,"beta")
  if (!is.null(plan[["x2"]])) base <- base + .np_conditional_second_predictor_bytes(plan) + 8*12*as.double(n)
  if (sd.band) base <- base + 8*20*as.double(m)
  if (raw.density) base <- base + 8*4*as.double(B)
  wave <- min(B,128L,floor((limit-base)/(8*8*as.double(n))))
  cost <- 8*(24*as.double(n)+8*as.double(B)+8*wave)
  tile <- floor(min(128L,(limit-base-8*4*as.double(n)*wave)/cost))
  if (!is.finite(tile) || tile<1L || wave<1L)
    stop(if(radial) "bounded conditional nearest-pairs exceeds the 256 MiB workspace" else "empirical-range beta pairs exceeds the 256 MiB numerical workspace",call.=FALSE)
  cdf <- plan$cdf
  signed.beta <- cdf && sd.band && identical(plan$kernel,"beta")
  if (signed.beta) {
    plan$time.pivot <- median(plan$y)
    if (gnn) plan$response$tail.pivot <- plan$time.pivot
  }
  donor <- if(gnn) .np_conditional_gnn_donors else .np_conditional_ann_donors
  layer <- if(gnn) .np_conditional_gnn_layer else .np_conditional_ann_layer
  owner <- if(gnn) "generalized-pairs" else "nearest-pairs"
  probs <- c(alpha/(2*max(1L,size)),alpha/2,1-alpha/2,1-alpha/(2*max(1L,size)))
  initial <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
  .np_bias_replay_check("inid",1L,length(active.rows)>tile,seed=initial)
  ending <- NULL
  maximum <- numeric(B)
  if (raw.density) raw.maximum <- numeric(B)
  original <- center <- delta <- se <- numeric(m)
  if (sd.band) scales <- cuts <- matrix(0,m,2L) else cuts <- matrix(0,m,4L)
  point <- panel <- matrix(0,m,2L)
  upper <- if(radial && plan$cdf) as.numeric(grid$y==plan$response.bounds[2L]) else numeric(m)
  original[structural] <- center[structural] <- upper[structural]
  if(any(structural)) {
    if (!sd.band) cuts[structural,] <- upper[structural]
    point[structural,] <- panel[structural,] <- upper[structural]
  }
  for (first in if(length(active.rows)) seq.int(1L,length(active.rows),by=tile) else integer()) {
    at <- active.rows[seq.int(first,min(length(active.rows),first+tile-1L))]
    p <- .np_conditional_range_tile(plan,at,gnn)
    if (signed.beta) p$survival <- which(p$gy > plan$time.pivot)
    tile.faces <- which(faces[at])
    if (radial) {
      p$edge.index <- tile.faces
      p$edge.value <- upper[at[tile.faces]]
    }
    d <- donor(p,rep.int(1L,n))
    a <- layer(p,d,1)
    original[at] <- a; center[at] <- 2*a-layer(p,d,sqrt(2))
    delta[at] <- abs(2*layer(p,d,1/sqrt(2))-a-center[at])
    if(length(tile.faces)) {
      j <- at[tile.faces]
      original[j] <- center[j] <- upper[j]
      delta[j] <- 0
    }
    if (sd.band && cdf && radial) {
      buf <- .np_conditional_bounded_cdf_roots(p,n,B,wave,owner,gnn,initial,
        original[at],center[at],upper[at],tile.faces,donor,layer)
      roots <- buf$value
    } else {
      buf <- .np_conditional_range_sample(p,n,B,wave,owner,gnn,initial)
      roots <- buf$value-center[at]
      if (signed.beta) {
        # Upper-tail errors were formed from negative survival probabilities.
        # Restore the CDF level only after subtracting the bootstrap center.
        shift <- as.numeric(p$index[,2L] %in% p$survival)
        original[at] <- original[at]+shift
        center[at] <- center[at]+shift
      }
    }
    if(!is.null(ending) && !identical(ending,buf$end))
      stop(if(radial) "bounded conditional nearest-pairs stream diverged across tiles" else "empirical-range beta pairs stream diverged across evaluation tiles",call.=FALSE)
    ending <- buf$end
    if (sd.band) {
      fit <- .np_plot_ordered_pairs_sd(roots,alpha,size,asymmetric,TRUE,"bounded conditional pairs")
      if (any(fit$se==0 & rowSums(roots!=0)>0))
        stop("bounded conditional pairs has unresolved sampling variation",call.=FALSE)
      se[at] <- fit$se
      scales[at,] <- fit$scales
      cuts[at,] <- fit$cuts
      maximum <- pmax(maximum,fit$maximum)
      if (raw.density) {
        for (i in seq_len(nrow(roots)))
          raw.maximum <- pmax(raw.maximum,abs(roots[i,]))
      }
    } else {
      scales <- apply(roots,1L,sd); active <- scales>0
      if(any(!is.finite(roots)) || any(!is.finite(scales)) ||
         (any(!active) && any(roots[!active,,drop=FALSE]!=0)))
        stop(if(radial) "bounded conditional nearest-pairs has unresolved sampling variation" else "empirical-range beta pairs has unresolved sampling variation",call.=FALSE)
      se[at] <- scales
      if(any(active)) maximum <- pmax(maximum,apply(abs(roots[active,,drop=FALSE]/sqrt(scales[active])),2L,max))
      cuts[at,] <- t(vapply(seq_along(at),function(j)
        quantile(buf$value[j,],probs,type=1L,names=FALSE),numeric(4L)))
    }
    gy <- unique(grid$y[at])
    ref <- .np_conditional_range_reference(p,response,gy,alpha,size,empirical)
    point[at,] <- ref$point; panel[at,] <- ref$joint
  }
  if(!is.null(ending)) assign(".Random.seed",ending,.GlobalEnv)
  crit <- unname(quantile(maximum,1-alpha,type=1L))
  if (!sd.band) distance <- crit*sqrt(se)
  if(cdf) {
    panel[,1L] <- pmax(0,pmin(point[,1L],panel[,1L]))
    panel[,2L] <- pmin(1,pmax(point[,2L],panel[,2L]))
  }
  if (raw.density) {
    raw <- unname(quantile(raw.maximum,1-alpha,type=1L))
    panel[,1L] <- pmin(panel[,1L],center-raw-delta)
    panel[,2L] <- pmax(panel[,2L],center+raw+delta)
  }
  if (sd.band) {
    bands <- .np_conditional_bounded_sd_limits(center,delta,scales,cuts,crit,point,panel,asymmetric)
  } else {
    pw <- cbind(pmin(center,cuts[,2L],point[,1L])-delta,pmax(center,cuts[,3L],point[,2L])+delta)
    sim <- cbind(pmin(pw[,1L],center-distance-delta,panel[,1L]),pmax(pw[,2L],center+distance+delta,panel[,2L]))
    bonf <- cbind(pmin(sim[,1L],cuts[,1L]-delta),pmax(sim[,2L],cuts[,4L]+delta))
    bands <- lapply(list(pointwise=pw,simultaneous=sim,bonferroni=bonf),function(v) {
      if(cdf){v[,1L] <- pmax(pmin(center,0),v[,1L]);v[,2L] <- pmin(pmax(center,1),v[,2L])}
      colnames(v) <- c("lower","upper");v
    })
  }
  result <- list(center=center,original=original,se=se,bands=bands,critical=crit,
       critical.units=if (sd.band) "standardized paired deviations" else "paired deviation divided by square root of pointwise standard deviation",
       alpha=alpha,B=if(size) B else 0L,physical.bandwidth=h,grid=grid,law="inid",correction="nearest-pairs",
       calibration=calibration,conditioning=if(radial) "fitted response support and ranks held fixed; response normalizers and radii recomputed in each paired sample" else "selected ranks and observed response support held fixed; paired radii recomputed",
       endpoint.construction=if (raw.density) "paired SD roots, raw and standardized grid maxima, response spacing and pilot displacement" else if (signed.beta) "standardized paired roots, finite-grid maximum, local indicator reference and pilot displacement" else if (sd.band) "standardized paired roots, finite-grid maximum, local response and conditioning-tail references and pilot displacement" else if (radial) "signed paired percentiles, partially standardized maximum, local spacing or indicator reference, conditioning-tail extrapolation and pilot sensitivity" else "signed paired percentiles, partially standardized maximum, local response reference and pilot sensitivity",
       scope=if(radial) "experimental bounded radial conditional level and local tail extrapolation on the finite grid" else "experimental empirical-range beta conditional level on the finite grid",
       structural.endpoints=which(structural),resolution.limited=size>0L && B*alpha/((if (sd.band) 1 else 2)*max(1L,size))<1,
       estimated.numerical.bytes=base+8*4*as.double(n)*wave+min(m,tile)*cost)
  if (raw.density) result$critical.raw <- raw
  result
}

.np_conditional_bounded_sd_limits <- function(center, gap, scales, cuts, critical, point, panel, asymmetric) {
  interval <- function(lower, upper) {
    if (!asymmetric) {
      half <- pmax(center-lower,upper-center)
      lower <- center-half
      upper <- center+half
    }
    cbind(lower=lower,upper=upper)
  }
  pw <- interval(pmin(center-scales[,1L]*cuts[,1L],point[,1L])-gap,
                 pmax(center+scales[,2L]*cuts[,1L],point[,2L])+gap)
  joint <- interval(pmin(pw[,1L],center-scales[,1L]*critical-gap,panel[,1L]),
                    pmax(pw[,2L],center+scales[,2L]*critical+gap,panel[,2L]))
  bonf <- interval(pmin(joint[,1L],center-scales[,1L]*cuts[,2L]-gap),
                   pmax(joint[,2L],center+scales[,2L]*cuts[,2L]+gap))
  list(pointwise=pw,simultaneous=joint,bonferroni=bonf)
}

.np_conditional_range_sample <- function(p,n,B,wave,owner,gnn,initial,draw=NULL) {
  m <- nrow(p$index)
  .np_bias_stream(initial,{
    drawn <- matrix(0,m,B)
    for(i in seq.int(1L,B,by=wave)){
      cols <- seq.int(i,min(B,i+wave-1L))
      block <- .np_conditional_pairs_wave(p,n,length(cols),owner,m+as.integer(gnn),draw,i-1L)
      drawn[,cols] <- block[seq_len(m),,drop=FALSE]
    }
    drawn
  })
}

# F*(t)-F(t) equals minus the corresponding survival difference. Computing
# the latter directly avoids loss of scale at a nearly saturated CDF.
.np_conditional_bounded_cdf_roots <- function(p,n,B,wave,owner,gnn,initial,
                                               original,center,face.value,faces,donor,layer) {
  reflected <- original > .5
  tails <- unique(reflected)
  .np_bias_replay_check("inid",1L,length(tails)>1L,seed=initial)
  root <- matrix(0,length(center),B)
  end <- NULL
  for (flip in tails) {
    i <- which(reflected == flip)
    q <- p
    q$index <- p$index[i,,drop=FALSE]
    q$edge.index <- which(i %in% faces)
    q$edge.value <- face.value[i[q$edge.index]]
    origin <- center[i]
    if (flip) {
      q <- .np_conditional_reflected_response(q,gnn)
      q$edge.value <- 1-q$edge.value
      d <- donor(q,rep.int(1L,n))
      origin <- 2*layer(q,d,1)-layer(q,d,sqrt(2))
      origin[q$edge.index] <- q$edge.value
    }
    stream <- .np_conditional_range_sample(q,n,B,wave,owner,gnn,initial)
    if (!is.null(end) && !identical(end,stream$end))
      stop("bounded conditional CDF count streams diverged between tails",call.=FALSE)
    end <- stream$end
    root[i,] <- if (flip) origin-stream$value else stream$value-origin
  }
  list(value=root,end=end)
}

.np_conditional_range_tile <- function(plan,at,gnn) {
  p <- plan
  idx <- plan$index[at,,drop=FALSE]
  ix <- unique(idx[,1L]); iy <- unique(idx[,2L])
  p$gx <- plan$gx[ix]; p$gy <- plan$gy[iy]
  if (!is.null(plan[["x2"]])) p$gx2 <- plan$gx2[ix]
  p$index <- cbind(match(idx[,1L],ix),match(idx[,2L],iy))
  if(gnn)p$response$grid <- p$gy
  p
}

.np_conditional_range_reference <- function(p,response,gy,alpha,size,empirical) {
  radial <- !is.null(p$response.bounds)
  cdf <- p$cdf
  if (!is.null(p[["x2"]])) return(.np_conditional_pair_profile_reference(p,response,gy,alpha,size,empirical))
  ref <- if(cdf) .np_conditional_bounded_reference(p$x,response,p$gx,gy,p$index[,1L],p$index[,2L],alpha,size,TRUE,include.ties=radial)
    else .np_conditional_density_spacing(p$x,response,p$gx,gy,p$index[,1L],p$index[,2L],if(radial) p$response.bounds else range(response),alpha,size,TRUE,estimated.hull=empirical,include.ties=radial)
  if(radial) {
    extra <- .np_conditional_nn_tail_reference(p$x,response,p$gx,gy,
      p$index[,1L],p$index[,2L],p$response.bounds,empirical,cdf,alpha,size)
    for(scope in c("point","joint")) {
      ref[[scope]][,1L] <- pmin(ref[[scope]][,1L],extra[[scope]][,1L])
      ref[[scope]][,2L] <- pmax(ref[[scope]][,2L],extra[[scope]][,2L])
    }
  }
  ref
}

.np_conditional_reflected_response <- function(p,gnn) {
  p$y <- -p$y
  p$oy <- rev(p$oy)
  p$gy <- -p$gy
  p$response.bounds <- -rev(p$response.bounds)
  if (gnn) {
    p$response$grid <- p$gy
    p$response$bounds <- p$response.bounds
  }
  p
}

# Distances for the reference use the fitted radii at each target, including
# for an adaptive fit whose estimator weights themselves use donor radii.
.np_conditional_pair_profile_reference <- function(p, response, gy, alpha, size, empirical,
                                                   bounds = p$response.bounds) {
  query.radius <- function(x, grid, rank, scale) {
    h <- .np_marginal_nn_radius(sort(x), grid, rank)
    if (!is.null(scale)) h <- h * scale
    if (any(!is.finite(h)) || any(h <= 0))
      stop("undefined local reference conditioning radius", call. = FALSE)
    h
  }
  rx <- query.radius(p$x, p$gx, p$rank[1L], p[["conditioning.distance.scale"]])
  rz <- query.radius(p$x2, p$gx2, p$rank2, p[["second.distance.scale"]])
  point <- joint <- matrix(NA_real_, nrow(p$index), 2L)
  for (j in seq_along(p$gx)) {
    rows <- which(p$index[, 1L] == j)
    target <- gy[p$index[rows, 2L]]
    offsets <- cbind((p$x-p$gx[j])/rx[j], (p$x2-p$gx2[j])/rz[j])
    distance <- rowSums(offsets^2)
    ix <- rep.int(1L, length(rows))
    iy <- seq_along(rows)
    ref <- if (p$cdf) {
      .np_conditional_bounded_reference(distance,response,0,target,ix,iy,alpha,size,
                                        TRUE,include.ties=TRUE,offsets=offsets)
    } else {
      .np_conditional_density_spacing(distance,response,0,target,ix,iy,bounds,
                                      alpha,size,TRUE,estimated.hull=empirical,include.ties=TRUE)
    }
    tail <- .np_conditional_nn_tail_reference(distance,response,0,target,ix,iy,bounds,
                                              empirical,p$cdf,alpha,size,offsets=offsets)
    point[rows,] <- cbind(pmin(ref$point[,1L],tail$point[,1L]),pmax(ref$point[,2L],tail$point[,2L]))
    joint[rows,] <- cbind(pmin(ref$joint[,1L],tail$joint[,1L]),pmax(ref$joint[,2L],tail$joint[,2L]))
  }
  list(point=point,joint=joint)
}
