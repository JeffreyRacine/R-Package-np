# Calibrate two fitted variance pilots with shared whole-pair resamples.
.np_conditional_cdf_pairs_envelope <- function(x,y,gx,gy,rows,W,U,center,tail.center,
                                               original,se,alpha,B,bytes,hx,hy) {
  n <- length(x)
  nx <- length(gx)
  ny <- length(gy)
  if (B < 2L)
    stop("smoothed-variance bootstrap requires at least two iid resamples",call.=FALSE)
  pilot.hx <- sqrt(2)*hx
  norm <- .np_conditional_smooth_map(n,32L,2L,list(phase="normalization",x=x,hx=pilot.hx))
  donor <- .np_conditional_smooth_map(n,32L,5L*nx,list(phase="projection",x=x,hx=pilot.hx,
    normal=norm,predictors=cbind(W,U,W^2,U^2,W*U),kernel="gaussian"))
  rule <- .np_conditional_local_gh(96L)
  midpoint <- median(y)
  spread <- .np_conditional_smooth_map(ny,1L,nx,list(phase="response",y=y,hy=hy,
    gy=gy,median=midpoint,nx=nx,donor=donor,kernel="gaussian",bounded=FALSE,
    nodes=sqrt(2)*rule$x,weights=rule$w))
  second <- spread[rows[,2:1,drop=FALSE]]
  response <- function(width) {
    vapply(gy,function(t) pnorm((t-y)/width,lower.tail=t<=midpoint),numeric(n))
  }
  plan <- list(fine=W,main=U,fine.y=response(hy),main.y=response(hy*sqrt(2)),
    x.index=rows[,1L],groups=unname(split(seq_len(nrow(rows)),factor(rows[,2L],levels=seq_len(ny)))),
    center=tail.center,sd=se,second.sd=second,tile.label="Conditional CDF iid-pairs maxima")
  maxima <- .np_conditional_pairs_draw_maxima(plan,B)
  critical <- apply(maxima,1L,quantile,probs=1-alpha,type=1L,names=FALSE)
  if (any(!is.finite(critical)) || any(critical<=0))
    stop("smoothed-variance has no positive finite iid-pairs maximum critical value",call.=FALSE)
  names(critical) <- c("fitted","broader")
  width <- pmax(critical[1L]*se,critical[2L]*second)
  list(center=center,original=original,se=se,bands=list(simultaneous=cbind(lower=center-width,upper=center+width)),
    alpha=alpha,B=B,law="inid",correction="smoothed-variance",calibration="percentile",
    settings=list(critical.components=critical),studentizer.ratio.range=range(second/se),
    grid.size=nrow(unique(rows)),scope="finite displayed coordinates within this panel and scalar target",
    conditioning="fitted bandwidths and evaluation coordinates held fixed",
    marginal.scale="original fitted smoothed conditional and random-design standard error",
    studentization="one standardized maximum per variance pilot on the same whole-pair resamples",
    endpoint.construction="envelope of iid-pairs maximum bands using the fitted variance pilot and a sqrt(2)-broader variance pilot",
    physical.bandwidth=c(x=hx,y=hy),estimated.numerical.bytes=bytes)
}
