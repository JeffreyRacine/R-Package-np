# The conditioning kernel of an LC ratio may be normalized at the query.
# The integral in its response instead normalizes each donor on the fitted
# support. Keep the more accurate tail orientation throughout both processes.
.np_conditional_gaussian_x_weights <- function(x,gx,h) {
  logw <- -.5*(outer(x,gx,"-")/h)^2
  w <- exp(sweep(logw,2L,apply(logw,2L,max),"-"))
  sweep(w,2L,colSums(w),"/")
}

# The fitted fixed-bandwidth LC normalizer at a query cancels in the ratio.
.np_conditional_compact_x_weights <- function(x,gx,h,kernel) {
  delta <- outer(x,gx,"-")/h
  weight <- switch(kernel, uniform=1*(abs(delta)<1),
    epanechnikov=pmax(1-delta^2/5,0),
    stop("unknown compact conditioning kernel",call.=FALSE))
  mass <- colSums(weight)
  if (any(!is.finite(mass) | mass<=0))
    stop("undefined compact conditioning mass on the fitted grid",call.=FALSE)
  sweep(weight,2L,mass,"/")
}

.np_conditional_fixed_beta_x <- function(x,gx,h,bounds) {
  axis <- list(kernel="beta",ann=FALSE,grid=gx,bounds=bounds)
  weight <- t(.np_udens_joint_nn_rows(axis,x,NULL,h))
  mass <- colSums(weight)
  if (any(!is.finite(mass) | mass<=0))
    stop("undefined beta conditioning mass on the fitted grid",call.=FALSE)
  sweep(weight,2L,mass,"/")
}

.np_conditional_fixed_beta_layer <- function(y,gy,ix,iy,hy,bounds,cdf,w) {
    axis <- list(kernel="beta",ann=FALSE,grid=gy,bounds=bounds)
    if (cdf) {
      axis$tail.pivot <- median(y)
      responses <- .np_udist_nn_kernel_rows(axis,y,NULL,rep.int(hy,length(gy)),FALSE)
      shift <- as.numeric(gy[iy]>axis$tail.pivot)
    } else {
      responses <- .np_udens_joint_nn_rows(axis,y,NULL,hy)
      shift <- 0
    }
    W <- w[,ix,drop=FALSE]
    Y <- t(responses[iy,,drop=FALSE])
    mu <- colSums(W*Y)
    list(mean=mu+shift,weight=w,factor=W*sweep(Y,2L,mu,"-"))
}

.np_conditional_bounded_layer <- function(x,y,gx,gy,ix,iy,h,bounds,kernel,
                                          w=.np_conditional_gaussian_x_weights(x,gx,h[1L])) {
  cdf <- switch(kernel,gaussian=pnorm,epanechnikov=.np_conditional_epan_cdf,
    uniform=function(u){u[]<-pmax(0,pmin(1,.5+.5*u));u},
    stop("unknown bounded conditional response kernel",call.=FALSE))
  upper <- gy>=median(y)
  lo <- (bounds[1L]-y)/h[2L]; hi <- (bounds[2L]-y)/h[2L]
  mass <- cdf(hi)-cdf(lo)
  if (any(!is.finite(mass)) || any(mass<=0)) stop("unresolved donor mass on the fitted response support",call.=FALSE)
  v <- -outer(y,gy,"-")/h[2L]
  Y <- (cdf(v)-cdf(lo))/mass
  if(any(upper)) Y[,upper] <- -(cdf(-v[,upper,drop=FALSE])-cdf(-hi))/mass
  W <- w[,ix,drop=FALSE]; R <- Y[,iy,drop=FALSE]; mu <- colSums(W*R)
  list(mean=mu+upper[iy],weight=w,factor=W*sweep(R,2L,mu,"-"))
}

.np_conditional_bounded_reference <- function(x,y,gx,gy,ix,iy,alpha,size,joint,include.ties=FALSE,offsets=NULL) {
  m <- length(ix); n <- length(x)
  k <- min(n,max(if (is.null(offsets)) 8L else 12L,ceiling(n^(2/3))))
  point <- panel <- matrix(0,m,2L)
  for(j in seq_along(gx)){
    dist <- abs(x-gx[j])
    ids <- order(dist)[seq_len(k)]
    if (include.ties) {
      eligible <- which(dist <= max(dist[ids]))
      ids <- eligible[order(dist[eligible], x[eligible])]
    }
    rows <- which(ix==j); cols <- iy[rows]
    Y <- 1*outer(y[ids],gy[cols],"<=")
    half <- seq_len(min(k,max(6L,floor(k/sqrt(2)))))
    if(include.ties) half <- which(dist[ids]<=max(dist[ids[half]]))
    ref <- .np_orthant_count_limits(colSums(Y),length(ids),alpha/2)
    narrow <- .np_orthant_count_limits(colSums(Y[half,,drop=FALSE]),length(half),alpha/2)
    dx <- if (is.null(offsets)) x[ids]-gx[j] else offsets[ids,,drop=FALSE]
    scale <- if (is.null(offsets)) max(abs(dx)) else sqrt(max(dist[ids]))
    if(!is.finite(scale) || scale<=0)stop("bounded conditional CDF local reference has zero conditioning range",call.=FALSE)
    design <- qr(cbind(1,dx/scale))
    if(design$rank!=ncol(design$qr))stop("singular bounded conditional CDF local reference",call.=FALSE)
    w <- drop(qr.Q(design)%*%forwardsolve(t(qr.R(design)),c(1,rep.int(0,design$rank-1L))[design$pivot]))
    shift <- drop(crossprod(w,Y))-colMeans(Y)
    point[rows,] <- cbind(pmin(narrow[,1L],ref[,1L]+pmin(0,shift)),
                          pmax(narrow[,2L],ref[,2L]+pmax(0,shift)))
    if(joint){
      limits <- .np_conditional_binary_design_limits(w,Y,alpha/max(1L,size))
      panel[rows,] <- cbind(limits[,1L]+pmin(0,shift),limits[,2L]+pmax(0,shift))
    }
  }
  list(point=point,joint=panel)
}

.np_conditional_density_spacing <- function(x,y,gx,gy,ix,iy,bounds,alpha,size,joint,estimated.hull=FALSE,include.ties=FALSE) {
  n <- length(y)
  k <- min(n,max(8L,ceiling(n^(2/3))))
  rank <- max(3L,ceiling(sqrt(k)))
  limits <- function(t, rank, donors) qbeta(c(t/2,1-t/2),rank,donors-rank+1L)
  base.point <- limits(alpha,rank,k)
  point <- panel <- matrix(0,length(ix),2L)
  if (joint) base.panel <- limits(alpha/size,rank,k)
  for (j in seq_along(gx)) {
    distance <- abs(x-gx[j])
    ordered <- order(distance)
    ids <- ordered[seq_len(k)]
    rnk <- rank
    point.p <- base.point
    if (joint) panel.p <- base.panel
    if (include.ties && k < n && distance[ordered[k+1L]] == distance[ordered[k]]) {
      ids <- which(distance <= distance[ordered[k]])
      rnk <- max(3L,ceiling(sqrt(length(ids))))
      point.p <- limits(alpha,rnk,length(ids))
      if (joint) panel.p <- limits(alpha/size,rnk,length(ids))
    }
    local <- y[ids]
    rows <- which(ix==j); target <- gy[iy[rows]]
    radius <- vapply(target,function(z)sort(abs(local-z),partial=rnk)[rnk],0)
    volume <- pmin(bounds[2L],target+radius)-pmax(bounds[1L],target-radius)
    if(any(!is.finite(volume)) || any(volume<=0))
      stop("bounded conditional density has unresolved local response spacing",call.=FALSE)
    point[rows,] <- outer(1/volume,point.p)
    # Interval probability describes average density. A positive lower point
    # density cannot be inferred from interior observations at an exterior target.
    exterior <- target<=min(local) | target>=max(local)
    point[rows[exterior],1L] <- 0
    if (joint) panel[rows,] <- outer(1/volume,panel.p)
    if (estimated.hull) {
      if (any(radius<=0) || any(!is.finite(radius)))
        stop("unresolved empirical response spacing radius",call.=FALSE)
      point[rows,1L] <- ifelse(exterior,0,point.p[1L]/(2*radius))
      if(joint) panel[rows,1L] <- ifelse(exterior,0,panel.p[1L]/(2*radius))
    }
  }
  list(point=point,joint=panel)
}

.np_conditional_density_dispatch_size <- function(n, tile, remaining) {
  # Allow four copies of the integer counts, eight of the numeric roots,
  # and additional task metadata per draw beyond the existing wave.
  per.draw <- 16 * as.double(n) + 64 * tile + 1024
  extra <- floor(max(0, remaining) / (128 * per.draw))
  as.integer(128 * min(32, 1 + extra))
}

.np_conditional_bounded_response <- function(bws,x,y,grid,B,alpha,band,method,cdf=TRUE,density.spacing=FALSE,calibration="default",score.cdf=FALSE,cdf.jackknife=FALSE) {
  bd <- c(bws$cykerlb,bws$cykerub); m <- nrow(grid);n <- length(x)
  if(any(grid$x<bws$cxkerlb | grid$x>bws$cxkerub | grid$y<bd[1L] | grid$y>bd[2L]))
    stop("conditional targets must lie on the fitted predictor and response supports",call.=FALSE)
  h <- c(.npcdhat_physical_bandwidth(bws,"x"),.npcdhat_physical_bandwidth(bws,"y"))
  pairs.sd <- method=="bootstrap" && calibration %in% c("symmetric-sd","asymmetric-sd")
  asymmetric <- identical(calibration,"asymmetric-sd")
  compact.x <- bws$cxkertype %in% c("epanechnikov","uniform")
  beta.y <- identical(bws$cykertype,"beta")
  beta.x <- identical(bws$cxkertype,"beta")
  gaussian.response <- identical(bws$cykertype, "gaussian") && identical(bws$cykerbound, "none")
  fitted.beta.score <- beta.x && identical(bws$cxkerbound, "range") && gaussian.response && score.cdf && !pairs.sd
  native.gaussian <- gaussian.response && ((cdf.jackknife && (!beta.x || identical(bws$cxkerbound, "range"))) ||
    (score.cdf && pairs.sd && compact.x) || fitted.beta.score)
  extended <- compact.x || beta.x || beta.y || native.gaussian
  guard.h <- h
  if (!compact.x && !beta.x && (density.spacing || pairs.sd) && bws$cykerorder==2L && bws$cykertype=="gaussian")
    guard.h <- sqrt(2)*h
  flat.predictor <- isTRUE(.np_conditional_pairs_kernel_guard(
    bws, data.frame(x), data.frame(y), data.frame(x=grid$x), data.frame(y=grid$y),
    guard.h[1L], guard.h[2L], if (density.spacing) "density spacing" else "bounded response",
    wide.compact.x=compact.x,
    allow.flat.x=beta.y && identical(bws$cxkertype,"gaussian") && identical(bws$cxkerbound,"none") &&
      !cdf && !density.spacing && identical(method,"bootstrap") && identical(calibration,"default")))
  paired <- identical(method,"bootstrap"); joint <- band!="pointwise"; draw <- paired || joint
  edge <- cdf & identical(bws$cykerbound,"fixed") & (grid$y==bd[1L] | grid$y==bd[2L])
  active <- which(!edge); size <- nrow(unique(grid[active,,drop=FALSE]))
  if (B<2L)stop("bounded-response inference requires at least two draws",call.=FALSE)
  fixed <- 8*(as.double(n)*(14+4*min(128L,B))+12*m+3*as.double(B))
  if (pairs.sd) fixed <- fixed + 8*(4*as.double(m)+9*as.double(B))
  grouped <- density.spacing && paired && joint && !pairs.sd
  if (grouped) {
    curves <- unique(grid$x)
    ncurve <- length(curves)
    fixed <- fixed + 8*as.double(B)*(4*ncurve+8)
  }
  per <- 8*(24*as.double(n)+if(draw) 10*as.double(B) else 0)
  if (native.gaussian) per <- per + 8*16*as.double(n)
  if (score.cdf) per <- per + 8*12*as.double(n)
  tile <- floor(min(128L,(256*1024^2-fixed)/per))
  if (!is.finite(tile) || tile<1L)stop("bounded-response inference exceeds the 256 MiB numerical workspace",call.=FALSE)
  dispatch.size <- 128L
  if (B > 128L && density.spacing && !cdf && paired && identical(calibration,"default") &&
      identical(bws$regtype,"lc") && identical(bws$type,"fixed") && gaussian.response &&
      identical(bws$cxkertype,"gaussian") && identical(bws$cxkerbound,"none") &&
      bws$cxkerorder == 2L && bws$cykerorder == 2L) {
    remaining <- 256*1024^2 - fixed - tile*per
    dispatch.size <- .np_conditional_density_dispatch_size(n, tile, remaining)
  }
  if (grouped) {
    curve.raw <- curve.std <- matrix(0,ncurve,B)
    max.partial <- numeric(B)
  }
  center <- original <- as.numeric(cdf & grid$y==bd[2L]);se <- delta <- numeric(m)
  cuts <- matrix(0,m,4L);point <- local <- matrix(0,m,2L)
  if (pairs.sd) scales <- matrix(0,m,2L)
  max.raw <- max.std <- numeric(if(draw)B else 1L)
  if(draw && length(active)){
    initial <- get(".Random.seed",.GlobalEnv,inherits=FALSE); ending <- NULL
    .np_bias_replay_check(if(paired)"inid" else "gaussian",1L,length(active)>tile,seed=initial)
  }
  probs <- c(alpha/(2*max(1L,size)),alpha/2,1-alpha/2,1-alpha/(2*max(1L,size)))
  if(length(active))for(first in seq.int(1L,length(active),by=tile)){
    ids <- active[seq.int(first,min(length(active),first+tile-1L))]
    gx <- unique(grid$x[ids]);gy <- unique(grid$y[ids])
    ix <- match(grid$x[ids],gx);iy <- match(grid$y[ids],gy)
    layer <- if (native.gaussian) function(sc) {
      .np_conditional_radial_gaussian_layer(bws,x,y,gx,gy,ix,iy,h*sc)
    } else if (beta.y) function(sc) {
      hx <- h[1L]*sc
      w <- if (flat.predictor) matrix(1/n, n, length(gx))
      else if (beta.x) .np_conditional_fixed_beta_x(x,gx,hx,c(bws$cxkerlb,bws$cxkerub)) else if (compact.x)
        .np_conditional_compact_x_weights(x,gx,hx,bws$cxkertype) else .np_conditional_gaussian_x_weights(x,gx,hx)
      .np_conditional_fixed_beta_layer(y,gy,ix,iy,h[2L]*sc,bd,cdf,w)
    } else if (compact.x || beta.x) function(sc) {
      widths <- sc*h
      weights <- if (beta.x)
        .np_conditional_fixed_beta_x(x, gx, widths[1L], c(bws$cxkerlb, bws$cxkerub))
      else .np_conditional_compact_x_weights(x,gx,widths[1L],bws$cxkertype)
      if (cdf) .np_conditional_bounded_layer(x,y,gx,gy,ix,iy,widths,bd,bws$cykertype,w=weights)
      else .np_conditional_density_layer(x,y,gx,gy,ix,iy,widths,bws$cykertype,bd,w=weights)
    } else if (cdf) function(sc) .np_conditional_bounded_layer(x,y,gx,gy,ix,iy,h*sc,bd,bws$cykertype)
      else if (density.spacing) function(sc) .np_conditional_density_layer(
        x,y,gx,gy,ix,iy,h*c(sc,sc^(2/bws$cykerorder)),bws$cykertype,order=bws$cykerorder)
      else function(sc) .np_conditional_density_layer(x,y,gx,gy,ix,iy,h*sc,bws$cykertype,bd)
    a <- layer(1); b <- layer(sqrt(2)); narrow <- layer(1/sqrt(2))
    original[ids] <- a$mean; center[ids] <- 2*a$mean-b$mean
    delta[ids] <- abs(2*narrow$mean-a$mean-center[ids])
    F <- 2*a$factor-b$factor
    if (!paired) {
      se[ids] <- if (extended) .np_plot_four_factor_se(t(F)) else sqrt(colSums(F^2))
    }
    if(draw){
      plan <- list(ix=ix,w=a$weight,jw=b$weight,main=a$factor,wide=b$factor,center=numeric(length(ids)),density=!cdf)
      # Check sparse iid counts on the caller before dispatch. Positive main
      # support is nested inside the wider kernel in both compact families.
      check.beta <- (beta.x || beta.y) && (any(a$weight==0) || any(b$weight==0))
      draw.counts <- if (paired && (compact.x || check.beta)) {
        probability <- rep.int(1/n,n)
        function(first,last) {
          counts <- rmultinom(last-first+1L,n,probability)
          if (check.beta && (any(crossprod(a$weight,counts)<=0) || any(crossprod(b$weight,counts)<=0)))
            stop(if (beta.y) "iid pairs resample has zero conditioning mass for the beta response"
                 else "iid pairs resample has zero beta conditioning mass", call.=FALSE)
          if (!check.beta && compact.x && any(crossprod(a$weight,counts)<=0))
            stop("iid pairs resample has zero compact conditioning mass",call.=FALSE)
          counts
        }
      }
      stream <- .np_bias_stream(initial,if(!paired) .np_bias_process_draws(t(F),B,"gaussian",1L) else {
        roots <- matrix(0,length(ids),B)
        for(i in seq.int(1L,B,by=dispatch.size)){
          take <- seq.int(i,min(B,as.double(i)+dispatch.size-1L))
          roots[,take] <- .np_conditional_pairs_wave(plan,n,length(take),"pairs-score",length(ids),draw=draw.counts,logical.wave=128L)
        }
        roots
      })
      if(!is.null(ending) && !identical(ending,stream$end))stop("bounded-response draw stream diverged across tiles",call.=FALSE)
      ending <- stream$end; Z <- stream$value
      if (pairs.sd) {
        piv <- .np_plot_ordered_pairs_sd(Z,alpha,size,asymmetric,joint,"bounded conditional pairs")
        se[ids] <- piv$se
        scales[ids,] <- piv$scales
        cuts[ids,] <- cbind(-piv$cuts[,2L]*piv$scales[,1L],-piv$cuts[,1L]*piv$scales[,1L],
                             piv$cuts[,1L]*piv$scales[,2L], piv$cuts[,2L]*piv$scales[,2L])
        if (joint) max.std <- pmax(max.std,piv$maximum)
      } else if(paired){
        se[ids] <- apply(Z,1L,sd)
        if (extended) {
          # A nonzero tail error may have a representable SD even when
          # squaring it underflows. Preserve the ordinary calculation elsewhere.
          tiny <- which(se[ids]<sqrt(.Machine$double.xmin))
          for (j in tiny) {
            peak <- max(abs(Z[j,]))
            if (peak>0) se[ids[j]] <- peak*sd(Z[j,]/peak)
          }
        }
        cuts[ids,] <- t(vapply(seq_along(ids),function(j)quantile(Z[j,],probs,type=1L,names=FALSE),numeric(4L)))
      }
      if(joint){
        ok <- se[ids]>0
        if(any(!ok) && any(Z[!ok,,drop=FALSE]!=0))stop("nonzero bounded-response roots at zero variance",call.=FALSE)
        if (grouped) {
          if (any(ok)) max.partial <- pmax(max.partial,apply(
            abs(Z[ok,,drop=FALSE]/sqrt(se[ids][ok])),2L,max))
          ix.global <- match(grid$x[ids],curves)
          for (j in unique(ix.global)) {
            rows <- which(ix.global==j)
            curve.raw[j,] <- pmax(curve.raw[j,],apply(abs(Z[rows,,drop=FALSE]),2L,max))
            rows <- rows[ok[rows]]
            if (length(rows)) curve.std[j,] <- pmax(curve.std[j,],
              apply(abs(Z[rows,,drop=FALSE]/se[ids[rows]]),2L,max))
          }
        } else {
          max.raw <- pmax(max.raw,apply(abs(Z),2L,max))
          if (!pairs.sd && any(ok)) max.std <- pmax(max.std,apply(abs(Z[ok,,drop=FALSE]/se[ids][ok]),2L,max))
        }
      }
    }
    if(!paired)cuts[ids,] <- outer(se[ids],qnorm(probs))
    ref <- if (score.cdf) {
      donor <- .np_conditional_pairs_range(list(w=a$weight,jw=b$weight,ix=ix),bws$cykertype)
      score <- function(level) .np_conditional_range_interval(center[ids],donor,"sharp-score",level)
      point.score <- score(alpha)
      list(point=point.score,joint=if (band %in% c("bonferroni","all")) score(alpha/size) else point.score)
    } else if (cdf) .np_conditional_bounded_reference(x,y,gx,gy,ix,iy,alpha,size,joint,include.ties=extended)
      else .np_conditional_density_spacing(x,y,gx,gy,ix,iy,
        if (identical(bws$cykerbound,"fixed")) bd else c(-Inf,Inf),alpha,size,joint,include.ties=extended)
    if (fitted.beta.score) {
      local.point <- .np_conditional_bounded_reference(x,y,gx,gy,ix,iy,alpha,size,FALSE,include.ties=TRUE)$point
      ref$point <- cbind(pmin(ref$point[,1L],local.point[,1L]),pmax(ref$point[,2L],local.point[,2L]))
    }
    point[ids,] <- ref$point;local[ids,] <- ref$joint
  }
  if(draw && length(active))assign(".Random.seed",ending,.GlobalEnv)
  cut <- function(z)quantile(z,1-alpha,type=1L,names=FALSE)
  if (grouped) {
    group.cut <- function(v) unname(quantile(v,1-alpha/ncurve,type=1L))
    ix <- match(grid$x,curves)
    standard <- cut(max.partial)
    raw <- NULL
    critical <- data.frame(x=curves,raw=apply(curve.raw,1L,group.cut),
                           standardized=apply(curve.std,1L,group.cut))
    width <- pmax(standard*sqrt(se),critical$raw[ix],se*critical$standardized[ix])
  } else {
    raw <- cut(max.raw); standard <- cut(max.std); width <- pmax(raw,standard*se)
  }
  pp <- cbind(pmin(center+pmin(0,cuts[,2L])-delta,point[,1L]),pmax(center+pmax(0,cuts[,3L])+delta,point[,2L]))
  lower.width <- upper.width <- width
  if (pairs.sd) {
    lower.width <- pmax(raw,standard*scales[,1L])
    upper.width <- pmax(raw,standard*scales[,2L])
  }
  panel.reference <- if (score.cdf) point else local
  jj <- cbind(pmin(pp[,1L],panel.reference[,1L],center-lower.width-delta),
              pmax(pp[,2L],panel.reference[,2L],center+upper.width+delta))
  bf <- cbind(pmin(jj[,1L],center+cuts[,1L]),pmax(jj[,2L],center+cuts[,4L]))
  if (score.cdf && band %in% c("bonferroni","all"))
    bf <- cbind(pmin(bf[,1L],local[,1L]),pmax(bf[,2L],local[,2L]))
  bounds <- function(v){
    out <- cbind(pmax(pmin(center,0),v[,1L]),pmin(pmax(center,1),v[,2L]))
    if(any(edge))out[edge,] <- cbind(center[edge],center[edge])
    out
  }
  finish <- if ((pairs.sd && !asymmetric) || (density.spacing && !paired) || cdf.jackknife) function(v) {
    if (cdf.jackknife) v <- bounds(v)
    radius <- pmax(center-v[,1L],v[,2L]-center)
    if (cdf && any(edge)) radius[edge] <- 0
    cbind(center-radius,center+radius)
  } else if (cdf) bounds else identity
  bands <- list(pointwise=finish(pp))
  if (joint) {
    bands$simultaneous <- finish(jj)
    bands$bonferroni <- finish(bf)
  }
  if(any(!is.finite(c(center,se,unlist(bands,use.names=FALSE)))))stop("nonfinite bounded-response inference",call.=FALSE)
  ans <- list(center=center,original=original,se=se,bands=bands,critical=standard,critical.raw=raw,alpha=alpha,
       B=if(draw && size)B else 0L,physical.bandwidth=h,grid=grid,law=if(paired)"inid" else "gaussian",
       correction=if (density.spacing) "density-spacing" else "bounded-response",calibration=if(pairs.sd) calibration else if(paired)"pairs-percentile" else "symmetric-sd",
       critical.units="standard deviations",structural.endpoints=which(edge),
       endpoint.construction=if(cdf)"signed two-scale CDF on fitted support with a local probability envelope" else
         "query-normalized density with local response-spacing limits and a finite-panel maximum",
       conditioning="physical bandwidths and fitted support held fixed",
       scope=if(cdf)"experimental bounded conditional CDF on the returned finite panel" else
         "experimental bounded conditional density on the returned finite panel",
       estimated.numerical.bytes=fixed+tile*per,resolution.limited=paired && band %in% c("all","bonferroni") && size>0L && B*alpha/(if (pairs.sd) size else 2*size)<1)
  if (flat.predictor)
    ans$conditioning <- "physical bandwidths and fitted support held fixed; native predictor weights constant at all three scales"
  if (cdf.jackknife) {
    ans$correction <- "jackknife"
    ans$scope <- "experimental conditional CDF on the returned finite panel"
    ans$endpoint.construction <- "equal-sided Gaussian influence band with pilot displacement and a local probability envelope"
  }
  if (pairs.sd) {
    ans$endpoint.construction <- paste(calibration,"independent pairs, pilot sensitivity and bounded local reference")
  }
  if (score.cdf) {
    ans$correction <- "pairs-score"
    ans$scope <- "experimental conditional CDF on the returned finite panel"
    ans$conditioning <- "fitted fixed bandwidths and kernel orders"
    ans$endpoint.construction <- paste(ans$calibration,"iid pairs, signed donor score, pilot displacement and finite-grid maxima")
    if (fitted.beta.score)
      ans$endpoint.construction <- paste(ans$endpoint.construction,"with local pointwise probability limits")
  }
  if (density.spacing) {
    ans$scope <- "experimental conditional density on the returned finite panel"
    ans$conditioning <- "fitted fixed bandwidths and kernel orders"
    ans$endpoint.construction <- if (pairs.sd)
      paste(calibration,"iid pairs, pilot displacement, local density spacing and finite-grid maxima")
      else if (paired) "complete iid pairs, local response spacing and conditioning-curve maxima"
      else "equal-sided Gaussian influence band with local response spacing"
    if (grouped) {
      ans$critical.units <- "square root of density units"
      ans$resolution <- list(conditioning.curves=ncurve, family.size=size,
        expected.curve.exceedances=B*alpha/ncurve,
        curve.order.index=ceiling(B*(1-alpha/ncurve)), curve.critical=critical)
      ans$resolution.limited <- ans$resolution.limited || B*alpha/ncurve < 1
    }
  }
  ans
}

.np_conditional_radial_gaussian_layer <- function(bws,x,y,gx,gy,ix,iy,h) {
  model <- bws
  model$scaling <- FALSE
  model$xbw <- h[1L]
  model$ybw <- h[2L]
  X <- data.frame(x)
  K <- .np_conditional_literal_density_matrix(.npcdhat_make_xkbw(model,X),X,data.frame(x=gx),"normal")
  mass <- rowSums(K)
  if (any(!is.finite(mass) | mass<=0))
    stop("unresolved fitted radial conditioning mass",call.=FALSE)
  w <- t(K/mass)
  response <- function(data,targets) {
    Y <- data.frame(y=data)
    kb <- .npcdhat_make_ybw(model,Y)
    if (identical(bws$cxkertype,"beta")) {
      # The fitted conditional calculation uses dense sums when either kernel is beta.
      op <- .np_operator_kernel_weight_scale(kb,"integral",1L,"beta conditional Gaussian response")
      weights <- .np_conditional_literal_kernel_weights(op$bws,Y,data.frame(y=targets),
        operator=op$operator,bandwidth.divide=op$bandwidth.divide,int.do.tree=DO_TREE_NO)
      return(t(weights)/op$scale)
    }
    .np_conditional_literal_density_matrix(kb,Y,data.frame(y=targets),"integral")
  }
  z <- outer(gy,y,"-")/h[2L]
  left <- z<0
  small <- response(-y,-gy)
  source <- response(y,gy)
  small[left] <- source[left]
  rm(source)
  use <- small <= sqrt(.Machine$double.eps)
  small[use] <- pnorm(-abs(z[use]))
  width <- .Machine$double.eps^0.25
  at <- abs(z)<width
  distance <- abs(z[at])
  exact <- pnorm(-distance)
  small[at] <- exact+(distance/width)*(small[at]-exact)
  # Choose one orientation per response target before averaging or centering.
  # A tiny survival probability can be representable when its CDF rounds to one.
  upper <- gy >= median(y)
  invert <- (upper & left) | (!upper & !left)
  small[invert] <- 1-small[invert]
  small[upper,] <- -small[upper,,drop=FALSE]
  W <- w[,ix,drop=FALSE]
  Y <- t(small[iy,,drop=FALSE])
  value <- colSums(W*Y)
  list(mean=value+upper[iy],weight=w,factor=W*sweep(Y,2L,value,"-"))
}
