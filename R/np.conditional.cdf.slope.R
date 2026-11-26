.np_compact_response_density <- function(delta, h, kernel) {
  if (identical(kernel,"uniform")) return(.5*(abs(delta)<h)/h)
  if (!identical(kernel,"epanechnikov")) stop("unqualified compact response density",call.=FALSE)
  u <- delta/h
  (.75/sqrt(5))*pmax(0*u,1-u^2/5)/h
}

# First conditioning derivative of a normalized two-scale conditional CDF.
# Carry upper thresholds as negative survival probabilities so a common unit
# offset never enters a tiny derivative or its influence.
.np_cdf_slope_layer <- function(x, y, gx, gy, ix, iy, h, kernel, factors = FALSE, pairs = FALSE, density = FALSE) {
  dx <- outer(x,gx,"-")
  logw <- -.5*(dx/h[1L])^2
  w <- exp(sweep(logw,2L,apply(logw,2L,max),"-"))
  w <- sweep(w,2L,colSums(w),"/")
  distance <- -outer(y,gy,"-")/h[2L]
  if (density) {
    response <- if (identical(kernel,"gaussian")) dnorm(distance)/h[2L] else
      .np_compact_response_density(outer(y,gy,"-"),h[2L],kernel)
  } else {
    upper <- gy >= median(y)
    if (any(upper)) distance[,upper] <- -distance[,upper,drop=FALSE]
    if (identical(kernel,"gaussian")) {
      response <- pnorm(distance)
    } else if (identical(kernel,"epanechnikov")) {
      response <- .np_conditional_epan_cdf(distance)
    } else if (identical(kernel,"uniform")) {
      response <- distance
      response[] <- pmax(0,pmin(1,.5+.5*distance))
    } else stop("unqualified conditional CDF derivative response kernel",call.=FALSE)
    if (any(upper)) response[,upper] <- -response[,upper,drop=FALSE]
  }
  score <- dx/h[1L]^2
  dw <- w*sweep(score,2L,colSums(w*score),"-")
  target <- crossprod(w,response)[cbind(ix,iy)]
  residual <- sweep(response[,iy,drop=FALSE],2L,target,"-")
  product <- dw[,ix,drop=FALSE]*residual
  slope <- colSums(product)
  if (pairs)
    return(list(slope = slope, weight = w, derivative = dw, product = product,
                residual = w[,ix,drop=FALSE] * residual))
  if (!factors) return(slope)
  weight <- w[,ix,drop=FALSE]
  list(slope=slope, factor=product-sweep(weight,2L,slope,"*"))
}

.np_cdf_slope_reference <- function(x,y,gx,gy,ix,iy,alpha, response.bandwidth=NULL, kernel="gaussian", window=FALSE) {
  n <- length(x)
  k <- min(n,max(12L,ceiling(n^(6/7))))
  if (is.null(response.bandwidth)) {
    obs <- 1*outer(y,gy,"<=")
    upper <- gy>=median(y)
    if (any(upper)) obs[,upper] <- -1*outer(y,gy[upper],">")
  } else if (!window) {
    h <- response.bandwidth
    if (identical(kernel,"gaussian")) {
      u <- outer(y,gy,"-")/h
      obs <- (2*dnorm(u) - dnorm(u/sqrt(2))/sqrt(2))/h
      peak <- dnorm(0)
    } else {
      delta <- outer(y,gy,"-")
      obs <- 2*.np_compact_response_density(delta,h,kernel)-
        .np_compact_response_density(delta,sqrt(2)*h,kernel)
      peak <- if (identical(kernel,"uniform")) .5 else .75/sqrt(5)
    }
    response.lower <- -peak/(sqrt(2)*h)
    response.upper <- 2*peak/h
  }
  m <- length(ix)
  factor <- matrix(0,n,m)
  linear <- quadratic <- numeric(m)
  limits <- matrix(0,m,2L)
  for (j in seq_along(gx)) {
    distance <- abs(x-gx[j])
    ids <- order(distance)[seq_len(k)]
    if (!identical(kernel,"gaussian") && !is.null(response.bandwidth))
      ids <- which(distance <= max(distance[ids]))
    dx <- x[ids]-gx[j]
    scale <- max(abs(dx))
    if (!is.finite(scale) || scale<=0) stop("conditional CDF derivative reference has zero conditioning range",call.=FALSE)
    u <- dx/scale
    basis <- cbind(1,u,u*u)
    qr2 <- qr(basis)
    if(qr2$rank!=3L)stop("singular conditional CDF derivative reference",call.=FALSE)
    Q <- qr.Q(qr2)
    dual <- drop(Q%*%forwardsolve(t(qr.R(qr2)),c(0,1/scale,0)[qr2$pivot]))
    remain <- 1-rowSums(Q*Q)
    if(any(remain<=1e-10))stop("conditional CDF derivative reference has unit leverage",call.=FALSE)
    rows <- which(ix==j); cols <- iy[rows]
    if (window) {
      # Estimate a local average of response density in a symmetric window.
      # Use every observation tied at the fitted conditioning or response radius.
      delta <- abs(outer(y[ids],gy[cols],"-"))
      rank <- max(4L,ceiling(length(ids)^(4/5)))
      radius <- vapply(seq_along(cols),function(i)
        sort.int(delta[,i],partial=rank)[rank],0.)
      if (any(!is.finite(radius)) || any(radius<=0))
        stop("conditional density slope has an unresolved local response radius",call.=FALSE)
      response.upper <- .5/radius
      z <- sweep(sweep(delta,2L,radius,"<="),2L,response.upper,"*")
    } else z <- obs[ids,cols,drop=FALSE]
    quadratic[rows] <- qr.coef(qr2,z)[2L,]/scale
    linear[rows] <- qr.coef(qr(basis[,1:2,drop=FALSE]),z)[2L,]/scale
    factor[ids,rows] <- sweep(qr.resid(qr2,z),1L,dual/remain,"*")
    if (is.null(response.bandwidth)) {
      hits <- 1*outer(y[ids],gy[cols],"<=")
      limits[rows,] <- .np_conditional_binary_design_limits(dual,hits,alpha)
    } else {
      mass <- sum(abs(dual))
      if (window) {
        lower <- sum(pmin(dual,0))*response.upper
        span <- mass*response.upper
      } else {
        lower <- sum(ifelse(dual<0,dual*response.upper,dual*response.lower))
        span <- mass*(response.upper-response.lower)
      }
      q <- abs(dual)/mass
      cert <- list(lower=lower, span=span, q=matrix(q,length(q),length(rows)),
                   qmax=max(q))
      limits[rows,] <- .np_conditional_range_interval(quadratic[rows],cert,"sharp-score",alpha)
    }
  }
  list(factor=factor,center=quadratic,shift=quadratic-linear,limits=limits)
}

# Recompute the derivative of each resampled conditional ratio. The centered
# product alone omits the derivative of the resampled normalizing denominator.
.np_cdf_slope_pairs_block <- function(task, plan) {
  counts <- task$value
  derivative <- function(a) {
    mass <- crossprod(a$weight, counts)[plan$ix,,drop=FALSE]
    if (any(!is.finite(mass)) || any(mass <= 0))
      stop("conditional derivative pairs sample has no resolved conditioning mass", call.=FALSE)
    dx <- crossprod(a$derivative, counts)[plan$ix,,drop=FALSE] / mass
    crossprod(a$product, counts) / mass - dx * (crossprod(a$residual, counts) / mass)
  }
  slope <- 2 * derivative(plan$main) - derivative(plan$wide) - plan$center
  t(rbind(slope, crossprod(plan$local, counts - 1L)))
}

.np_conditional_slope_limits <- function(center,se,dl,du,lower,upper,ref,local.se,
                                         q,draws,alpha,bounds,simulate,regions) {
  low <- ref$center+pmin(0,ref$shift); high <- ref$center+pmax(0,ref$shift)
  point <- cbind(pmin(center+lower+dl,low-q*local.se,ref$limits[,1L]+pmin(0,ref$shift)),
                 pmax(center+upper+du,high+q*local.se,ref$limits[,2L]+pmax(0,ref$shift)))
  critical <- 0
  bands <- list(pointwise=point)
  if(simulate) {
    scales <- sqrt(c(se,local.se))
    live <- scales>0
    if(any(!live) && any(draws[!live,,drop=FALSE]!=0))
      stop("nonzero conditional derivative roots at zero variance",call.=FALSE)
    if(any(live)) {
      maxima <- apply(abs(draws[live,,drop=FALSE]/scales[live]),2L,max)
      critical <- quantile(maxima,1-alpha,type=1L,names=FALSE)
    }
    joint <- cbind(pmin(point[,1L],center+dl-critical*sqrt(se),low-critical*sqrt(local.se)),
                   pmax(point[,2L],center+du+critical*sqrt(se),high+critical*sqrt(local.se)))
    if (length(regions)) {
      for (at in regions) {
        ii <- c(at,length(center)+at)
        maximum <- apply(abs(draws[ii,,drop=FALSE]),2L,max)
        raw <- quantile(maximum,1-alpha/length(regions),type=1L,names=FALSE)
        joint[at,1L] <- pmin(joint[at,1L],center[at]+dl[at]-raw,low[at]-raw)
        joint[at,2L] <- pmax(joint[at,2L],center[at]+du[at]+raw,high[at]+raw)
      }
    }
    bands$simultaneous <- joint
    bands$bonferroni <- cbind(pmin(joint[,1L],bounds[,1L]),pmax(joint[,2L],bounds[,2L]))
  }
  list(bands=bands,critical=critical)
}

.np_cdf_slope_inference <- function(bws,x,y,grid,B,alpha,band,pairs=FALSE,density=FALSE) {
  n <- length(x); m <- nrow(grid)
  gx <- unique(grid$x); gy <- unique(grid$y); ix <- match(grid$x,gx); iy <- match(grid$y,gy)
  simulate <- band!="pointwise"
  bytes <- 8*(as.double(n)*(16*m+6*(length(gx)+length(gy))+12) +
    if (simulate) 8*as.double(m)*B+4*as.double(n)*min(128L,B) else 0)
  if (pairs) {
    # Two full (main/local) empirical root arrays plus worker return, transposes,
    # subset and quantile workspaces; include both sets of design factors.
    bytes <- 8 * (as.double(n) * (30*m + 10*(length(gx)+length(gy)) +
                                  5*min(B,128L) + 20) + 18*as.double(m)*B)
    if (B < 2L) stop("conditional derivative pairs need at least two replicates",call.=FALSE)
  }
  compact <- density && !identical(bws$cykertype,"gaussian")
  if (compact)
    bytes <- bytes+8*(as.double(n)*(8*as.double(m)+12)+(if (simulate || pairs) 12*as.double(m)*B else 0))
  if(!is.finite(bytes) || bytes>256*1024^2)stop("conditional CDF derivative exceeds the 256 MiB numerical workspace",call.=FALSE)
  h <- c(.npcdhat_physical_bandwidth(bws,"x"),.npcdhat_physical_bandwidth(bws,"y"))
  .np_conditional_pairs_kernel_guard(bws,data.frame(x),data.frame(y),data.frame(x=grid$x),data.frame(y=grid$y),h[1L],h[2L],"CDF derivative")
  layer <- function(scale, factors=FALSE, paired=FALSE)
    .np_cdf_slope_layer(x,y,gx,gy,ix,iy,h*scale,bws$cykertype,factors,paired,density)
  main <- layer(1,TRUE,pairs); wide <- layer(sqrt(2),TRUE,pairs)
  center <- 2*main$slope-wide$slope
  sx <- 2*layer(c(1/sqrt(2),1))-layer(c(1,sqrt(2)))-center
  sy <- 2*layer(c(1,1/sqrt(2)))-layer(c(sqrt(2),1))-center
  both <- 2*layer(1/sqrt(2))-main$slope-center
  dl <- pmin(0,sx,sy,both); du <- pmax(0,sx,sy,both)
  ref <- .np_cdf_slope_reference(x,y,gx,gy,ix,iy,alpha, if (density) h[2L],bws$cykertype)
  if (compact) window <- .np_cdf_slope_reference(x,y,gx,gy,ix,iy,alpha,h[2L],bws$cykertype,window=TRUE)
  q <- qnorm(1-alpha/2)
  size <- nrow(unique(grid))
  tail <- alpha/(2*size)
  local <- if (compact) cbind(ref$factor,window$factor) else ref$factor
  rows <- m+ncol(local)
  if (pairs) {
    plan <- list(ix=ix, main=main, wide=wide, center=center, local=local)
    draws <- matrix(0, rows, B)
    for (first in seq.int(1L,B,by=128L)) {
      cols <- seq.int(first,min(B,first+127L))
      draws[,cols] <- .np_conditional_pairs_wave(plan,n,length(cols),"slope-pairs",rows)
    }
    sd.rows <- apply(draws,1L,sd)
    se <- sd.rows[seq_len(m)]
    local.se <- sd.rows[m+seq_len(m)]
    probs <- c(tail, alpha/2, 1-alpha/2, 1-tail)
    cuts <- t(vapply(seq_len(m), function(j)
      quantile(draws[j,],probs,names=FALSE,type=1L), numeric(4L)))
    lower <- pmin(0,cuts[,2L]); upper <- pmax(0,cuts[,3L])
  } else {
    F <- 2*main$factor-wide$factor
    se <- sqrt(colSums(F^2)); local.se <- sqrt(colSums(ref$factor^2))
    lower <- -q*se; upper <- q*se
    if (simulate) draws <- .np_bias_process_draws(rbind(t(F),t(local)),B,"gaussian",1L)
  }
  bounds <- NULL
  if (simulate) {
    bounds <- if (pairs) cbind(center+cuts[,1L],center+cuts[,4L]) else {
      margin <- qnorm(1-tail)*se
      cbind(center-margin,center+margin)
    }
  }
  regions <- NULL
  if (compact && simulate) {
    varies.x <- length(gx)>1L
    cuts.region <- quantile(if (varies.x) x else y,c(.1,.9),names=FALSE)
    v <- if (varies.x) grid$x else grid$y
    regions <- split(seq_along(v),1L+(v>=cuts.region[1L])+(v>cuts.region[2L]))
  }
  limits <- function(ref,local.se,index)
    .np_conditional_slope_limits(center,se,dl,du,lower,upper,ref,local.se,q,
      if (simulate && compact) draws[c(seq_len(m),index),,drop=FALSE] else if (simulate) draws,
      alpha,bounds,simulate,regions)
  first <- limits(ref,local.se,m+seq_len(m))
  bands <- first$bands; critical <- first$critical
  if (compact) {
    j <- 2L*m+seq_len(m)
    second <- limits(window,if(pairs) sd.rows[j] else sqrt(colSums(window$factor^2)),j)
    for (scope in names(bands)) {
      bands[[scope]][,1L] <- pmin(bands[[scope]][,1L],second$bands[[scope]][,1L])
      bands[[scope]][,2L] <- pmax(bands[[scope]][,2L],second$bands[[scope]][,2L])
    }
    critical <- c(kernel=unname(critical),window=unname(second$critical))
  }
  if(any(!is.finite(c(center,se,critical,unlist(bands,use.names=FALSE)))))
    stop("nonfinite conditional CDF derivative inference",call.=FALSE)
  list(original=main$slope,center=center,se=se,bands=bands,B=if(simulate || pairs)B else 0L,alpha=alpha,
       law=if(pairs)"inid"else"gaussian",correction="slope-score",
       calibration=if(pairs)"pairs-percentile"else"symmetric-sd",critical=critical,
       critical.units="square root of derivative units",physical.bandwidth=h,grid=grid,
       endpoint.construction=if (compact) "two-scale first derivative, kernel and local window slope scores, shared partially studentized and regional maxima"
                             else "two-scale first derivative, local signed-score and shared partially studentized maximum",
       scope="experimental first conditioning derivative on this finite panel",resolution.limited=pairs && band %in% c("bonferroni","all") && B*tail<1,
       estimated.numerical.bytes=bytes)
}

