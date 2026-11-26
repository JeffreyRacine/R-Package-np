# First conditioning derivative of a normalized two-scale conditional CDF.
# Carry upper thresholds as negative survival probabilities so a common unit
# offset never enters a tiny derivative or its influence.
.np_cdf_slope_layer <- function(x, y, gx, gy, ix, iy, h, kernel, factors = FALSE) {
  dx <- outer(x,gx,"-")
  logw <- -.5*(dx/h[1L])^2
  w <- exp(sweep(logw,2L,apply(logw,2L,max),"-"))
  w <- sweep(w,2L,colSums(w),"/")
  distance <- -outer(y,gy,"-")/h[2L]
  upper <- gy >= median(y)
  if (any(upper)) distance[,upper] <- -distance[,upper,drop=FALSE]
  if (identical(kernel,"epanechnikov")) {
    response <- .np_conditional_epan_cdf(distance)
  } else if (identical(kernel,"uniform")) {
    response <- distance
    response[] <- pmax(0,pmin(1,.5+.5*distance))
  } else stop("unqualified conditional CDF derivative response kernel",call.=FALSE)
  if (any(upper)) response[,upper] <- -response[,upper,drop=FALSE]
  score <- dx/h[1L]^2
  dw <- w*sweep(score,2L,colSums(w*score),"-")
  target <- crossprod(w,response)[cbind(ix,iy)]
  residual <- sweep(response[,iy,drop=FALSE],2L,target,"-")
  product <- dw[,ix,drop=FALSE]*residual
  slope <- colSums(product)
  if (!factors) return(slope)
  weight <- w[,ix,drop=FALSE]
  list(slope=slope, factor=product-sweep(weight,2L,slope,"*"))
}

.np_cdf_slope_reference <- function(x,y,gx,gy,ix,iy,alpha) {
  n <- length(x)
  k <- min(n,max(12L,ceiling(n^(6/7))))
  obs <- 1*outer(y,gy,"<=")
  upper <- gy>=median(y)
  if (any(upper)) obs[,upper] <- -1*outer(y,gy[upper],">")
  m <- length(ix)
  factor <- matrix(0,n,m)
  linear <- quadratic <- numeric(m)
  limits <- matrix(0,m,2L)
  for (j in seq_along(gx)) {
    ids <- order(abs(x-gx[j]))[seq_len(k)]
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
    z <- obs[ids,cols,drop=FALSE]
    quadratic[rows] <- qr.coef(qr2,z)[2L,]/scale
    linear[rows] <- qr.coef(qr(basis[,1:2,drop=FALSE]),z)[2L,]/scale
    factor[ids,rows] <- sweep(qr.resid(qr2,z),1L,dual/remain,"*")
    span <- sum(abs(dual)); p <- abs(dual)/span
    # Evaluate the position in the attainable signed range using positive
    # masses on both tails. This also gives exact zero and one for constants.
    hits <- 1*outer(y[ids],gy[cols],"<=")
    hits[dual<0,] <- 1-hits[dual<0,,drop=FALSE]
    lower.mass <- colSums(p*hits); upper.mass <- colSums(p*(1-hits))
    position <- ifelse(lower.mass<=upper.mass,lower.mass,1-upper.mass)
    cert <- list(lower=numeric(length(rows)),span=rep(1,length(rows)),
                 q=matrix(p,k,length(rows)),qmax=rep(max(p),length(rows)))
    limits[rows,] <- sum(pmin(dual,0))+span*.np_conditional_range_interval(position,cert,"sharp-score",alpha)
  }
  list(factor=factor,center=quadratic,shift=quadratic-linear,limits=limits)
}

.np_cdf_slope_inference <- function(bws,x,y,grid,B,alpha,band) {
  n <- length(x); m <- nrow(grid)
  gx <- unique(grid$x); gy <- unique(grid$y); ix <- match(grid$x,gx); iy <- match(grid$y,gy)
  simulate <- band!="pointwise"
  bytes <- 8*(as.double(n)*(16*m+6*(length(gx)+length(gy))+12) +
    if (simulate) 8*as.double(m)*B+4*as.double(n)*min(128L,B) else 0)
  if(!is.finite(bytes) || bytes>256*1024^2)stop("conditional CDF derivative exceeds the 256 MiB numerical workspace",call.=FALSE)
  h <- c(.npcdhat_physical_bandwidth(bws,"x"),.npcdhat_physical_bandwidth(bws,"y"))
  .np_conditional_pairs_kernel_guard(bws,data.frame(x),data.frame(y),data.frame(x=grid$x),data.frame(y=grid$y),h[1L],h[2L],"CDF derivative")
  layer <- function(scale, factors=FALSE)
    .np_cdf_slope_layer(x,y,gx,gy,ix,iy,h*scale,bws$cykertype,factors)
  main <- layer(1,TRUE); wide <- layer(sqrt(2),TRUE)
  center <- 2*main$slope-wide$slope
  F <- 2*main$factor-wide$factor
  sx <- 2*layer(c(1/sqrt(2),1))-layer(c(1,sqrt(2)))-center
  sy <- 2*layer(c(1,1/sqrt(2)))-layer(c(sqrt(2),1))-center
  both <- 2*layer(1/sqrt(2))-main$slope-center
  dl <- pmin(0,sx,sy,both); du <- pmax(0,sx,sy,both)
  ref <- .np_cdf_slope_reference(x,y,gx,gy,ix,iy,alpha)
  se <- sqrt(colSums(F^2)); local.se <- sqrt(colSums(ref$factor^2))
  q <- qnorm(1-alpha/2)
  low <- ref$center+pmin(0,ref$shift); high <- ref$center+pmax(0,ref$shift)
  point <- cbind(pmin(center-q*se+dl,low-q*local.se,ref$limits[,1L]+pmin(0,ref$shift)),
                 pmax(center+q*se+du,high+q*local.se,ref$limits[,2L]+pmax(0,ref$shift)))
  critical <- 0
  if(simulate) {
    factors <- rbind(t(F),t(ref$factor)); scales <- sqrt(c(se,local.se))
    draws <- .np_bias_process_draws(factors,B,"gaussian",1L)
    live <- scales>0
    if(any(!live) && any(draws[!live,,drop=FALSE]!=0))
      stop("nonzero conditional derivative roots at zero variance",call.=FALSE)
    if(any(live)) {
      maxima <- apply(abs(draws[live,,drop=FALSE]/scales[live]),2L,max)
      critical <- quantile(maxima,1-alpha,type=1L,names=FALSE)
    }
  }
  joint <- cbind(pmin(point[,1L],center+dl-critical*sqrt(se),low-critical*sqrt(local.se)),
                 pmax(point[,2L],center+du+critical*sqrt(se),high+critical*sqrt(local.se)))
  size <- nrow(unique(grid))
  bonf <- qnorm(1-alpha/(2*size))*se
  bands <- list(pointwise=point,simultaneous=joint,
                bonferroni=cbind(pmin(joint[,1L],center-bonf),pmax(joint[,2L],center+bonf)))
  if(any(!is.finite(c(center,se,critical,unlist(bands,use.names=FALSE)))))
    stop("nonfinite conditional CDF derivative inference",call.=FALSE)
  list(original=main$slope,center=center,se=se,bands=bands,B=if(simulate)B else 0L,alpha=alpha,
       law="gaussian",correction="slope-score",calibration="symmetric-sd",critical=critical,
       critical.units="square root of derivative units",physical.bandwidth=h,grid=grid,
       endpoint.construction="two-scale first derivative, local signed-score and shared partially studentized maximum",
       scope="experimental first conditioning derivative on this finite panel",resolution.limited=FALSE,
       estimated.numerical.bytes=bytes)
}

