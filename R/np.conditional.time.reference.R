# Ordered pairs and contiguous-time score references for a single conditional
# density or CDF panel. A single count stream is shared by main and pilot smoothers and
# by every target, including when the full panel requires several tiles.
.np_conditional_time_reference <- function(bws,x,y,grid,B,alpha,band,selection,cdf=TRUE,calibration="default",other.x=NULL) {
  n <- length(y)
  if (n < 16L || B < 2L) stop("conditional block inference needs at least sixteen observations and two replicates",call.=FALSE)
  h <- c(.npcdhat_physical_bandwidth(bws,"x"),.npcdhat_physical_bandwidth(bws,"y"))
  if (!is.null(other.x)) {
    compact.x <- bws$cxkertype %in% c("epanechnikov", "uniform")
    # The guard applies its own wider pilot factor for compact kernels.
    guard.scale <- if (!compact.x && identical(bws$cykertype, "gaussian")) sqrt(2) else 1
    observed <- list(x, other.x)
    targets <- list(grid$x, grid$x2)
    for (axis in seq_along(observed)) {
      limits <- quantile(observed[[axis]], c(.1,.9), names=FALSE)
      if (min(targets[[axis]]) < limits[1L] || max(targets[[axis]]) > limits[2L])
        stop("two-predictor conditional fixed time-block bands require central predictor profiles; use xtrim=0.1 or interior targets", call.=FALSE)
      .np_conditional_pairs_kernel_guard(bws, data.frame(x=observed[[axis]]), data.frame(y),
        data.frame(x=targets[[axis]]), data.frame(y=grid$y), guard.scale*h[axis],
        guard.scale*h[3L], "ordered pairs", wide.compact.x=compact.x)
    }
    return(.np_conditional_fixed_time_process(bws, x, y, grid, B, alpha, band,
      selection, cdf, calibration, h, NULL, FALSE, other.x=other.x))
  }
  xb <- c(bws$cxkerlb,bws$cxkerub)
  yb <- c(bws$cykerlb,bws$cykerub)
  bounded.x <- any(is.finite(xb))
  bounded.y <- any(is.finite(yb))
  if (bounded.x && any(c(x,grid$x)<xb[1L] | c(x,grid$x)>xb[2L]))
    stop("conditional block conditioning targets and data must lie on the fitted support",call.=FALSE)
  if (bounded.y && any(c(y,grid$y)<yb[1L] | c(y,grid$y)>yb[2L]))
    stop("conditional block response targets and data must lie on the fitted support",call.=FALSE)
  bounds <- if (bounded.y) yb
  empirical <- bounded.y && identical(bws$cykerbound,"range")
  # The shared guard already checks the wide pilot when the predictor is beta.
  scale.gaussian.guard <- bounded.y || (bounded.x && !identical(bws$cxkertype, "beta"))
  guard.h <- if (bws$cykertype == "gaussian" && scale.gaussian.guard) sqrt(2)*h else h
  .np_conditional_pairs_kernel_guard(bws,data.frame(x),data.frame(y),data.frame(x=grid$x),data.frame(y=grid$y),guard.h[1L],guard.h[2L],"ordered pairs")
  if (cdf && bounded.y) {
    evaluate <- function(active,g,boundary.bytes)
      .np_conditional_fixed_time_process(bws,x,y,g,B,alpha,band,selection,cdf,calibration,
                                         h,bounds,empirical,boundary.bytes)
    label <- if (calibration %in% c("asymmetric-sd","symmetric-sd")) calibration else "pairs-percentile"
    return(.np_conditional_time_cdf_faces(grid,bounds,empirical,h,alpha,band,selection,label,evaluate))
  }
  .np_conditional_fixed_time_process(bws,x,y,grid,B,alpha,band,selection,cdf,calibration,h,bounds,empirical)
}

.np_conditional_fixed_time_process <- function(bws,x,y,grid,B,alpha,band,selection,cdf,calibration,
                                               h,bounds,empirical,boundary.bytes=0,other.x=NULL) {
  n <- length(y)
  m <- nrow(grid)
  physical <- h
  if (!is.null(other.x)) h <- physical[c(1L,3L)]
  size <- nrow(unique(grid))
  sd.band <- calibration %in% c("symmetric-sd", "asymmetric-sd")
  asymmetric <- identical(calibration, "asymmetric-sd")
  L <- selection$length
  group <- as.integer(cut(seq_len(n),8L,labels=FALSE))
  count <- tabulate(group,8L)
  span <- floor(n^(2/3))
  idx <- seq_len(n-span+1L)
  signs <- cbind(1,as.matrix(expand.grid(rep(list(c(-1,1)),7L))))
  q <- function(z,p) unname(quantile(z,p,type=1L))
  tail <- alpha/(2*size)
  probs <- c(tail,alpha/2,1-alpha/2,1-tail)
  joint <- band!="pointwise"
  max.draw <- numeric(B); max.window <- numeric(length(idx)); max.sign <- numeric(nrow(signs))
  fixed <- boundary.bytes + 8*(as.double(n)*(24+6*min(B,128L))+20*m+5*as.double(B))
  if (sd.band) fixed <- fixed + 8*(4*as.double(m)+9*as.double(B))
  per <- 8*(36*as.double(n)+10*as.double(B)+1024)
  if (!is.null(other.x)) {
    # Reserve both predictor matrices, response-kernel work and the local distance tile.
    fixed <- fixed + 8*as.double(n)*(10 + if (cdf) 0 else 6*min(m,16L))
    per <- per + 8*18*as.double(n)
  }
  tile <- floor(min(128L,(256*1024^2-fixed)/per))
  if (!is.finite(tile) || tile<1L)stop("conditional ordered pairs exceed the 256 MiB numerical workspace",call.=FALSE)
  center <- original <- pilot <- se <- scale.draw <- scale.window <- group.se <- numeric(m)
  cuts <- matrix(0,m,4L)
  if (sd.band) scales <- sd.cuts <- matrix(0, m, 2L)
  local <- full <- matrix(0,m,2L)
  balanced <- function(z) {
    largest <- max(abs(z))
    if (largest==0) return(0)
    largest*sqrt(mean((z/largest)^2))
  }
  update.max <- function(maxima, roots, scale) {
    ok <- scale>0
    if(any(!ok) && any(roots[!ok,,drop=FALSE]!=0))stop("nonzero conditional block score with zero scale",call.=FALSE)
    if(any(ok))maxima <- pmax(maxima,apply(abs(roots[ok,,drop=FALSE]/sqrt(scale[ok])),2L,max))
    maxima
  }
  cdf.bounds <- if (is.null(bounds)) c(-Inf,Inf) else bounds
  compact.x <- bws$cxkertype %in% c("epanechnikov","uniform")
  beta.x <- identical(bws$cxkertype,"beta")
  beta.y <- identical(bws$cykertype,"beta")
  x.weights <- if (beta.x) function(x,gx,h) {
    .np_conditional_fixed_beta_x(x,gx,h,c(bws$cxkerlb,bws$cxkerub))
  } else if (compact.x) function(x,gx,h) {
    .np_conditional_compact_x_weights(x,gx,h,bws$cxkertype)
  } else .np_conditional_gaussian_x_weights
  initial <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
  .np_bias_replay_check(selection$law,L,m>tile,seed=initial)
  ending <- NULL
  for(first in seq.int(1L,m,by=tile)){
    at <- seq.int(first,min(m,first+tile-1L))
    gx <- unique(grid$x[at]); gy <- unique(grid$y[at])
    ix <- match(grid$x[at],gx); iy <- match(grid$y[at],gy)
    if (!is.null(other.x)) {
      coordinates <- .np_conditional_profile_rows(grid[at,c("x","x2"),drop=FALSE])
      first.row <- at[coordinates$first]
      gx <- grid$x[first.row]
      gz <- grid$x2[first.row]
      ix <- coordinates$index
      x.weights <- function(x, gx, width) {
        second.width <- physical[2L] * (width / h[1L])
        if (compact.x) {
          first <- .np_conditional_compact_x_weights(x, gx, width, bws$cxkertype)
          second <- .np_conditional_compact_x_weights(other.x, gz, second.width, bws$cxkertype)
          w <- first * second
        } else {
          logw <- -.5 * ((outer(x, gx, "-")/width)^2 + (outer(other.x, gz, "-")/second.width)^2)
          w <- exp(sweep(logw, 2L, apply(logw, 2L, max), "-"))
        }
        total <- colSums(w)
        if (any(!is.finite(total)) || any(total <= 0))
          stop("two-predictor fixed time-block conditioning mass is unresolved", call.=FALSE)
        sweep(w, 2L, total, "/")
      }
    }
    layer <- if (!is.null(other.x) && cdf) function(sc) {
      .np_conditional_profile_cdf_layer(y, gy, ix, iy, h[2L]*sc, x.weights(x,gx,h[1L]*sc),
                                        bws$cykertype)
    } else if (beta.y) function(sc) {
      .np_conditional_fixed_beta_layer(y,gy,ix,iy,h[2L]*sc,bounds,cdf,x.weights(x,gx,h[1L]*sc))
    } else if (cdf)
      function(sc) .np_conditional_bounded_layer(x,y,gx,gy,ix,iy,h*sc,cdf.bounds,bws$cykertype,
                                                  w=x.weights(x,gx,h[1L]*sc))
    else function(sc) .np_conditional_density_layer(x,y,gx,gy,ix,iy,h*sc,bws$cykertype,bounds,
                                               w=x.weights(x,gx,h[1L]*sc))
    a <- layer(1); wide <- layer(sqrt(2)); fine <- layer(1/sqrt(2))
    original[at] <- a$mean; center[at] <- 2*a$mean-wide$mean
    pilot[at] <- 2*fine$mean-a$mean
    influence <- n*(2*fine$factor-a$factor)
    G <- t(rowsum(influence,group,reorder=FALSE)/count)
    group.se[at] <- apply(G,1L,sd)/sqrt(8)
    if(joint){
      dev <- sweep(G,1L,rowMeans(G),"-")
      largest <- apply(abs(dev),1L,max)
      ok <- largest>0
      if(any(ok)){
        dev <- dev[ok,,drop=FALSE]/largest[ok]
        V <- rowSums(dev^2); S <- dev%*%t(signs)
        den <- sqrt(pmax(0*S,(8*V-S^2)/7))
        defined <- den>1e-10*sqrt(V)
        score <- 0*S
        score[defined] <- abs(S[defined])/den[defined]
        score[!defined & abs(S)>1e-10*sqrt(V)] <- Inf
        max.sign <- pmax(max.sign,apply(score,2L,max))
      }
      cs <- rbind(0,apply(influence,2L,cumsum))
      windows <- t((cs[idx+span,,drop=FALSE]-cs[idx,,drop=FALSE])/span)
      scale.window[at] <- apply(windows,1L,balanced)
      max.window <- update.max(max.window,windows,scale.window[at])
    }
    plan <- list(ix=ix,w=a$weight,jw=wide$weight,main=a$factor,wide=wide$factor,center=numeric(length(at)),density=!cdf)
    check.beta <- beta.x && (any(a$weight==0) || any(wide$weight==0))
    stream <- .np_bias_stream(initial,{
      drawer <- .np_block_counts_drawer(n,B,L,selection$law)
      out <- matrix(0,length(at),B)
      for(i in seq.int(1L,B,by=128L)){
        end <- min(B,i+127L); id <- seq.int(i,end)
        tasks <- lapply(seq.int(i,end,by=24L),function(start){
          last <- min(end,start+23L)
          list(start=start-i+1L,bsz=last-start+1L,value=drawer(start,last))
        })
        if (compact.x) {
          # Main support is nested within wide support. Detect zero mass
          # before dispatch so the same worker pool can serve subsequent calls.
          for (task in tasks) if (any(crossprod(a$weight,task$value)<=0))
            stop("ordered pairs resample has zero compact conditioning mass",call.=FALSE)
        }
        if (check.beta) {
          for (task in tasks) {
            if (any(crossprod(a$weight,task$value)<=0) ||
                any(crossprod(wide$weight,task$value)<=0))
              stop("ordered pairs resample has zero beta conditioning mass",call.=FALSE)
          }
        }
        attr(tasks,"rng_final_state") <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
        out[,id] <- .np_conditional_dispatch(tasks,plan,"pairs-score",length(at))
      }
      out
    })
    if(!is.null(ending) && !identical(stream$end,ending))stop("conditional time-block streams diverged across target tiles",call.=FALSE)
    ending <- stream$end
    draws <- stream$value
    if (sd.band) {
      tile.sd <- .np_plot_ordered_pairs_sd(draws, alpha, size, asymmetric, joint)
      se[at] <- tile.sd$se
      scales[at, ] <- tile.sd$scales
      sd.cuts[at, ] <- tile.sd$cuts
      if (joint) max.draw <- pmax(max.draw, tile.sd$maximum)
    } else {
      se[at] <- apply(draws,1L,sd)
      cuts[at,] <- t(vapply(seq_along(at),function(j)q(draws[j,],probs),numeric(4L)))
      if(joint){
        scale.draw[at] <- apply(draws,1L,balanced)
        max.draw <- update.max(max.draw,draws,scale.draw[at])
      }
    }
    if (is.null(other.x)) {
      reference <- .np_conditional_time_local(x,y,gx,gy,ix,iy,cdf,alpha,tail,L,joint,bounds=bounds,empirical=empirical)
      if (joint) full[at,] <- reference$full
    } else {
      p <- list(x=x, x2=other.x, y=y, cdf=cdf, index=cbind(ix,iy), gx=gx, gx2=gz)
      reference <- .np_conditional_time_profile_reference(p, grid[at,,drop=FALSE], selection,
        alpha, tail, joint, FALSE, widths=physical[1:2])
      if (joint) full[at,] <- reference$joint
    }
    local[at,] <- reference$point
  }
  assign(".Random.seed",ending,.GlobalEnv)
  low <- pmin(center,pilot);high <- pmax(center,pilot)
  group.p <- qt(1-alpha/2,7)*group.se
  group.critical <- min(qt(1-tail,7),max(qt(1-alpha/2,7),q(max.sign,1-alpha)))
  critical <- q(max.draw,1-alpha)
  ww <- q(max.window,1-alpha)*sqrt(scale.window)*sqrt(span/(n-span))
  wg <- group.critical*group.se
  if (sd.band) {
    pp <- cbind(pmin(low-sd.cuts[, 1L]*scales[, 1L], pilot-group.p, local[, 1L]),
                pmax(high+sd.cuts[, 1L]*scales[, 2L], pilot+group.p, local[, 2L]))
    jj <- cbind(pmin(pp[, 1L], low-critical*scales[, 1L], pilot-ww, pilot-wg, full[, 1L]),
                pmax(pp[, 2L], high+critical*scales[, 2L], pilot+ww, pilot+wg, full[, 2L]))
    marginal <- pmax(critical, sd.cuts[, 2L])
    group.b <- qt(1-tail, 7)*group.se
    bf <- cbind(pmin(jj[, 1L], center-marginal*scales[, 1L], pilot-group.b),
                pmax(jj[, 2L], center+marginal*scales[, 2L], pilot+group.b))
    keep <- if (!asymmetric) function(v) {
      half <- pmax(center-v[, 1L], v[, 2L]-center)
      cbind(center-half, center+half)
    } else if (cdf) function(v) {
      cbind(pmax(pmin(0, center), v[, 1L]), pmin(pmax(1, center), v[, 2L]))
    } else identity
  } else {
    pp <- cbind(pmin(low+pmin(0,cuts[,2L]),pilot-group.p,local[,1L]),
                pmax(high+pmax(0,cuts[,3L]),pilot+group.p,local[,2L]))
    wd <- critical*sqrt(scale.draw)
    jj <- cbind(pmin(pp[,1L],low-wd,pilot-ww,pilot-wg,full[,1L]),
                pmax(pp[,2L],high+wd,pilot+ww,pilot+wg,full[,2L]))
    bf <- cbind(pmin(jj[,1L],center+cuts[,1L],pilot-qt(1-tail,7)*group.se),
                pmax(jj[,2L],center+cuts[,4L],pilot+qt(1-tail,7)*group.se))
    keep <- if(cdf) function(v)cbind(pmax(pmin(0,center),v[,1]),pmin(pmax(1,center),v[,2])) else identity
  }
  bands <- if (joint) lapply(list(pointwise=pp,simultaneous=jj,bonferroni=bf),keep) else list(pointwise=keep(pp))
  if(any(!is.finite(c(se,center,unlist(bands,use.names=FALSE)))))stop("nonfinite conditional time-block inference",call.=FALSE)
  list(center=center,original=original,se=se,bands=bands,critical=critical,critical.units=if(sd.band) "standard deviations" else if(cdf)"square root of CDF units" else "square root of density units",
       B=B,alpha=alpha,law=selection$law,grid=grid,physical.bandwidth=physical,correction="block-reference",
       block.selection=selection,calibration=if(sd.band) calibration else "pairs-percentile",estimated.numerical.bytes=fixed+tile*per,
       scope=if(cdf)"experimental finite-panel weak-dependence conditional CDF bands" else "experimental finite-panel weak-dependence conditional density bands",
       endpoint.construction=if(sd.band) paste(calibration, "ordered-pairs errors, time-block and local references") else if(cdf)"ordered pairs, consecutive windows, time-group scores and a local probability reference" else
         "ordered pairs, consecutive windows, time-group scores and a local density-spacing reference",
       resolution.limited=band %in% c("all","bonferroni") && B*(if(sd.band) alpha/size else tail)<1)
}

.np_conditional_density_layer <- function(x,y,gx,gy,ix,iy,h,kernel,bounds=NULL,order=2L,
                                          w=.np_conditional_gaussian_x_weights(x,gx,h[1L])) {
  if (order == 2L) {
    dy <- outer(y,gy,"-")
    u <- dy/h[2L]
    response <- switch(kernel,gaussian=dnorm(u),
      epanechnikov={u[] <- pmax(0,1-u*u/5); .75/sqrt(5)*u},
      uniform=.5*(abs(dy)<h[2L]),stop("unqualified block-density response kernel",call.=FALSE))/h[2L]
  } else {
    pkg <- getNamespaceName(environment(.np_physical_bandwidth))
    code <- as.integer((if (kernel == "gaussian") 0L else 4L) + order/2L - 1L)
    terms <- .Call("C_np_plot_ann_kernel_terms", matrix(y), matrix(gy),
      matrix(rep.int(h[2L],length(y))), code, matrix(c(-Inf,Inf)),
      256*1024^2, PACKAGE=pkg)
    response <- matrix(terms$weight,length(y),length(gy))
  }
  if (!is.null(bounds)) {
    integral <- switch(kernel, gaussian=pnorm, epanechnikov=.np_conditional_epan_cdf,
                       uniform=function(u) pmax(0,pmin(1,.5+.5*u)))
    mass <- integral((bounds[2L]-gy)/h[2L]) - integral((bounds[1L]-gy)/h[2L])
    if (any(!is.finite(mass)) || any(mass<=0))
      stop("unresolved response density normalization on the fitted support",call.=FALSE)
    response <- sweep(response,2L,mass,"/")
  }
  W <- w[,ix,drop=FALSE]; Y <- response[,iy,drop=FALSE]
  mu <- colSums(W*Y)
  list(mean=mu,weight=w,factor=W*sweep(Y,2L,mu,"-"))
}

.np_conditional_time_local <- function(x,y,gx,gy,ix,iy,cdf,alpha,tail,L,joint,
                                       neighbours=NULL, include.face=FALSE, bounds=NULL, empirical=FALSE) {
  n <- length(x)
  local <- full <- matrix(0,length(ix),2L)
  K <- if (is.null(neighbours)) min(n,max(14L,ceiling(n^(2/3)))) else neighbours
  time.group <- 1L+(seq_len(n)-1L)%/%L
  for(j in seq_along(gx)){
    distance <- abs(x-gx[j])
    pos <- if (is.null(neighbours)) order(distance)[seq_len(K)] else {
      # Include every observation tied at the requested distance.
      cutoff <- sort.int(distance,partial=K)[K]
      which(distance<=cutoff)
    }
    count <- length(pos)
    weight <- tabulate(time.group[pos],max(time.group))/count
    ne <- 1/sum(weight^2)
    ii <- which(ix==j)
    target <- gy[iy[ii]]
    volume <- rep(1,length(ii))
    if (cdf) prop <- findInterval(target,sort(y[pos]))/count
    else {
      # The binomial event is membership in the local response window.
      # Dividing by its length produces a reference for average density.
      goal <- ceiling(sqrt(count))
      dist <- abs(outer(y[pos],target,"-"))
      radius <- apply(dist,2L,function(v)sort(v,partial=goal)[goal])
      if(any(!is.finite(radius)) || any(radius<=0))
        stop("conditional block density has zero or unresolved local response spacing",call.=FALSE)
      prop <- colMeans(sweep(dist,2L,radius,"<="))
      volume <- 2*radius
      if (!is.null(bounds)) {
        volume <- pmin(bounds[2L],target+radius)-pmax(bounds[1L],target-radius)
        if (any(!is.finite(volume) | volume<=0))
          stop("conditional block density has an unresolved support intersection",call.=FALSE)
      }
    }
    wilson <- function(z){
      denom <- 1+z*z/ne
      mid <- (prop+z*z/(2*ne))/denom
      hw <- z*sqrt(prop*(1-prop)/ne+z*z/(4*ne^2))/denom
      lower.volume <- if (!cdf && empirical) 2*radius else volume
      cbind(pmax(0,mid-hw)/lower.volume,pmin(1,mid+hw)/volume)
    }
    local[ii,] <- wilson(qnorm(1-alpha/2))
    if(joint)full[ii,] <- wilson(qnorm(1-tail))
    if (!cdf && (include.face || !is.null(bounds))) {
      local.range <- range(y[pos])
      face <- if (include.face) target-radius<=local.range[1L] | target+radius>=local.range[2L]
              else target<=local.range[1L] | target>=local.range[2L]
      at <- ii[face]
      local[at,1L] <- 0
      if (joint) full[at,1L] <- 0
    }
  }
  list(point=local,full=full)
}

# Use the native default order for each second-order profile, including uniform.
.np_conditional_profile_cdf_layer <- function(y, gy, ix, iy, h, weights, kernel) {
  values <- .np_conditional_high_integral(y, gy, h, kernel)
  upper <- gy >= median(y)
  if (any(upper))
    values[, upper] <- -.np_conditional_high_integral(-y, -gy[upper], h, kernel)
  w <- weights[, ix, drop = FALSE]
  response <- values[, iy, drop = FALSE]
  mean <- colSums(w * response)
  list(mean = mean + upper[iy], weight = weights,
       factor = w * sweep(response, 2L, mean, "-"))
}
