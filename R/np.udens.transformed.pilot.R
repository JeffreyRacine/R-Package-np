# Calibrate the existing half-line density center using a pilot on log distance.
.np_udens_log_pilot_prepare <- function(bws,x,center,method,law,calibration,band,
    blocklen=NULL,automatic=FALSE) {
  block <- identical(method,"bootstrap") && isTRUE(law %in% c("fixed","geom")) &&
    identical(calibration,"pairs-percentile") && identical(band,"pointwise")
  gaussian <- identical(method,"asymptotic") && is.null(calibration) &&
    isTRUE(band %in% c("pointwise","simultaneous","bonferroni","all"))
  if (!inherits(bws,"bandwidth") || !is.data.frame(x) || ncol(x)!=1L ||
      !is.numeric(x[[1L]]) || any(!is.finite(x[[1L]])) ||
      !identical(bws$type,"fixed") || !identical(bws$ckerbound,"fixed") ||
      !xor(is.finite(bws$ckerlb),is.finite(bws$ckerub)) ||
      !(bws$ckertype %in% c("gaussian","epanechnikov","uniform")) || !isTRUE(bws$ckerorder==2L) ||
      !identical(center,"bias-corrected") || !(gaussian || (block && nrow(x)>=16L)))
    stop("transformed-pilot requires a fixed second-order Gaussian, Epanechnikov or uniform density on a known half-line, with calibrated asymptotic bands or pointwise fixed or geometric block percentiles",call.=FALSE)

  state <- .np_udens_profile_prepare(bws,x,center,method,law,calibration,band,two.scales=TRUE)
  lower <- is.finite(bws$ckerlb)
  state$anchor <- if (lower) bws$ckerlb else bws$ckerub
  state$direction <- if (lower) 1 else -1
  distance <- state$direction*(x[[1L]]-state$anchor)
  if (any(!is.finite(distance) | distance<=0) || diff(range(distance))<=0)
    stop("transformed-pilot requires distinct positive distances and no observations at the support limit",call.=FALSE)
  state$log.distance <- log(distance)
  state$pilot.width <- bw.nrd0(state$log.distance)
  if (!is.finite(state$pilot.width) || state$pilot.width<=0)
    stop("transformed-pilot has no positive finite log-distance bandwidth",call.=FALSE)
  state$target.bounds <- quantile(x[[1L]],c(.1,.9),names=FALSE)
  state$physical.width <- .np_physical_bandwidth(bws)
  state$kernel <- bws$ckertype
  if (block) {
    request <- .np_udens_block_request(x,law,blocklen)
    request$length <- request$blocklen
    state$plot.block.selection <- request
    state$plot.block.automatic <- isTRUE(automatic) || request$automatic
  }
  state$transformed.pilot <- TRUE
  state
}

# For one query, integrate its fitted density kernel against each positive
# lognormal donor. The bounded kernels split at their true support faces.
.np_udens_log_convolution <- function(log.x,b,t,h,kernel,rule) {
  if (kernel=="uniform") {
    lower <- (log(max(0,t-h))-log.x)/b
    upper <- (log(t+h)-log.x)/b
    mass <- ifelse(lower>=0,pnorm(lower,lower.tail=FALSE)-pnorm(upper,lower.tail=FALSE),
                   pnorm(upper)-pnorm(lower))
    return(mass/(2*h*punif(t/h,-1,1)))
  }
  radius <- sqrt(5)
  gaussian <- kernel=="gaussian"
  breaks <- if (gaussian) c(-10,-6,-3,-1,0,1,3,6,10) else c(-radius,0,radius)
  at <- t+h*breaks
  inner <- outer(log.x,log(at[at>0]),function(v,a) (a-v)/b)
  inner[inner < -10] <- -10
  inner[inner > 10] <- 10
  cuts <- t(apply(cbind(-10,inner,-6,-3,0,3,6,10),1L,sort))
  answer <- numeric(length(log.x))
  for (i in seq_len(ncol(cuts)-1L)) {
    half <- (cuts[,i+1L]-cuts[,i])/2
    if (!any(half>0)) next
    z <- outer(half,rule$x)+cuts[,i]+half
    u <- (t-exp(log.x+b*z))/h
    k <- if (gaussian) dnorm(u) else (.75/radius)*pmax(0,1-u^2/5)
    answer <- answer+half*drop((k*dnorm(z))%*%rule$w)
  }
  r <- min(t/(radius*h),1)
  area <- if (gaussian) pnorm(t/h) else .5+.25*r*(3-r*r)
  answer/(h*area)
}

.np_udens_log_bias_rows <- function(distance,state,rule) {
  n <- state$n
  result <- numeric(n)
  h <- state$physical.width
  for (first in seq.int(1L,n,by=192L)) {
    ids <- seq.int(first,min(n,first+191L))
    x <- state$log.distance[ids]
    smooth <- function(width) .np_udens_log_convolution(x,state$pilot.width,distance,width,state$kernel,rule)
    result[ids] <- 2*smooth(h/sqrt(2))-smooth(h)-dlnorm(distance,x,state$pilot.width)
  }
  result
}

.np_udens_log_donors <- function(state,grid,distance,rule) {
  main <- .np_udens_profile_donor(state$kernels[[1L]],state$x,grid,"normal")
  fine <- .np_udens_profile_donor(state$kernels[[2L]],state$x,grid,"normal")
  rows <- 2*fine-main
  bias <- t(vapply(distance,.np_udens_log_bias_rows,numeric(state$n),state,rule))
  list(original=rowMeans(main),center=rowMeans(rows),rows=rows,bias=bias)
}

.np_udens_log_inference <- function(state,grid,alpha,B,bands) {
  n <- state$n
  m <- nrow(grid)
  target <- grid[[1L]]
  if (!length(target) || any(!is.finite(target)) ||
      any(target<state$target.bounds[1L] | target>state$target.bounds[2L]))
    stop("transformed-pilot requires targets between the empirical deciles; use xtrim=.1",call.=FALSE)
  distance <- state$direction*(target-state$anchor)
  if (state$plot.law %in% c("fixed","geom"))
    return(.np_udens_log_block_point(state,grid,distance,alpha,B))
  family <- length(unique(target))
  joint <- "simultaneous" %in% bands
  B <- .np_plot_gaussian_integer(B,"transformed-pilot draws")
  if (B<2L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("transformed-pilot needs a valid confidence probability and at least two Gaussian draws",call.=FALSE)
  fixed <- 8*(24*as.double(m) + 80*192*12 + if (joint) 10*as.double(B)+10*as.double(n)*min(128L,B) else 0)
  per.target <- 8*(24*as.double(n)+if (joint) 18*as.double(B) else 0)
  tile <- min(64L,m,floor((256*1024^2-fixed)/per.target))
  if (!is.finite(tile) || tile<1)
    stop("transformed-pilot exceeds the 256 MiB numerical workspace; reduce grid or draws explicitly",call.=FALSE)
  if (joint) {
    peak <- matrix(0,2L,B)
    start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    .np_bias_replay_check("gaussian",1L,m>tile,retained=FALSE,seed=start)
    end <- NULL
  }
  original <- center <- se <- adjusted.se <- shift <- numeric(m)
  rule <- if (state$kernel!="uniform") .np_udens_q6_rule(12L)
  for (first in seq.int(1L,m,by=tile)) {
    ids <- seq.int(first,min(m,first+tile-1L))
    g <- grid[ids,,drop=FALSE]
    donors <- .np_udens_log_donors(state,g,distance[ids],rule)
    original[ids] <- donors$original
    center[ids] <- donors$center
    rows <- donors$rows
    bias <- donors$bias
    shift[ids] <- rowMeans(bias)
    influence <- rbind(sweep(rows,1L,center[ids],"-"),
      sweep(rows-bias,1L,center[ids]-shift[ids],"-"))/sqrt(n*(as.double(n)-1))
    scales <- sqrt(rowSums(influence^2))
    if (any(!is.finite(scales) | scales<=0))
      stop("transformed-pilot requires positive finite uncertainty for both complete donors",call.=FALSE)
    indexes <- seq_along(ids)
    se[ids] <- scales[indexes];adjusted.se[ids] <- scales[indexes+length(ids)]
    if (joint) {
      z <- .np_bias_stream(start,.np_bias_process_draws(influence/scales,B,"gaussian",1L))
      if (!is.null(end) && !identical(end,z$end)) stop("transformed-pilot Gaussian tile streams diverged",call.=FALSE)
      end <- z$end
      peak[1L,] <- pmax(peak[1L,],apply(abs(z$value[indexes,,drop=FALSE]),2L,max))
      peak[2L,] <- pmax(peak[2L,],apply(abs(z$value[indexes+length(ids),,drop=FALSE]),2L,max))
    }
  }
  point <- qnorm(1-alpha/2)
  bon <- qnorm(1-alpha/(2*family))
  critical <- NULL
  if (joint) {
    assign(".Random.seed",end,.GlobalEnv)
    # Each standardized multiplier marginal is exactly N(0,1) conditional on
    # the fitted donors. These two analytic quantiles bound its family maximum.
    critical <- pmin(pmax(apply(peak,1L,quantile,probs=1-alpha,type=1L,names=FALSE),point),bon)
    names(critical) <- c("displayed","bias.adjusted")
  }
  bands.out <- lapply(setNames(bands,bands),function(scope) {
    q <- switch(scope,pointwise=rep(point,2L),simultaneous=critical,
                bonferroni=rep(bon,2L))
    width <- pmax(q[1L]*se,abs(shift)+q[2L]*adjusted.se)
    array(c(center-width,center+width),c(m,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha)))
  })
  settings <- list(construction="half-line density with log-distance pilot bias calibration",
    corrected=TRUE,calibration="symmetric-sd",law="gaussian",alpha=alpha,B=B,
    draws=if (joint) B else 0L, critical.components=critical,stochastic.family.size=family,
    endpoint.construction="original or bias-adjusted donor uncertainty plus displacement, retaining the displayed two-scale center")
  list(center=center,original.center=original,se=se,bands=bands.out,intervals=bands.out,
       settings=settings,resolution=if (joint) .np_band_resolution(B,rep("density",family),alpha,rep(TRUE,family),bands))
}

# Percentiles refer to the two complete resampled curves in the original
# observation order. Each block draw is shared across both curves and targets.
.np_udens_log_block_point <- function(state,grid,distance,alpha,B) {
  n <- state$n
  m <- nrow(grid)
  law <- state$plot.law
  blocklen <- state$plot.block.selection$length
  B <- .np_plot_gaussian_integer(B,"transformed-pilot bootstrap draws")
  if (B<2L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid transformed-pilot bootstrap probability or draw count",call.=FALSE)
  budget <- 256*1024^2
  fixed <- 8*(24*as.double(m)+80*192*12+10*as.double(n)*min(128L,B)+10*as.double(B))
  per.target <- 8*(24*as.double(n)+18*as.double(B))
  tile <- min(64L,m,floor((budget-fixed)/per.target))
  if (!is.finite(tile) || tile<1L)
    stop("transformed-pilot exceeds the 256 MiB numerical workspace; reduce grid or draws explicitly",call.=FALSE)
  start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  .np_bias_replay_check(law,blocklen,m>tile,retained=FALSE,seed=start)
  end <- NULL
  original <- center <- se <- lower <- upper <- numeric(m)
  rule <- if (state$kernel!="uniform") .np_udens_q6_rule(12L)
  probs <- c(alpha/2,1-alpha/2)
  for (first in seq.int(1L,m,by=tile)) {
    ids <- seq.int(first,min(m,first+tile-1L))
    donors <- .np_udens_log_donors(state,grid[ids,,drop=FALSE],distance[ids],rule)
    original[ids] <- donors$original
    center[ids] <- donors$center
    both <- rbind(donors$rows,donors$rows-donors$bias)
    draws <- .np_bias_stream(start,.np_bias_process_draws(both/n,B,law,blocklen))
    if (!is.null(end) && !identical(end,draws$end))
      stop("transformed-pilot block tile streams diverged",call.=FALSE)
    end <- draws$end
    curves <- draws$value + rowMeans(both)
    limits <- vapply(seq_len(nrow(curves)),function(j)
      quantile(curves[j,],probs,type=1L,names=FALSE),numeric(2L))
    ix <- seq_along(ids)
    lower[ids] <- pmin(limits[1L,ix],limits[1L,length(ix)+ix])
    upper[ids] <- pmax(limits[2L,ix],limits[2L,length(ix)+ix])
    se[ids] <- vapply(ix,function(j) sd(curves[j,]),0.)
  }
  if (any(!is.finite(c(lower,upper,se))) || any(se<=0))
    stop("transformed-pilot block distribution has unresolved variation",call.=FALSE)
  assign(".Random.seed",end,.GlobalEnv)
  bands <- list(pointwise=array(c(lower,upper),c(m,2L,1L),
    dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  list(center=center,original.center=original,se=se,bands=bands,intervals=bands,
    settings=list(construction="half-line transformed-pilot block percentiles",
      corrected=TRUE,calibration="pairs-percentile",law=law,alpha=alpha,B=B,draws=B,
      block.selection=state$plot.block.selection,
      endpoint.construction="envelope of signed empirical percentiles of the displayed and pilot-adjusted block curves"),
    resolution=.np_band_resolution(B,rep("density",m),alpha,rep(TRUE,m),"pointwise"))
}
