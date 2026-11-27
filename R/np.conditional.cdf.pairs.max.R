# Calibrate two fitted variance pilots with shared whole-pair resamples.
.np_conditional_cdf_pairs_envelope <- function(x,y,gx,gy,rows,W,U,center,tail.center,
                                               original,se,alpha,B,bytes,hx,hy,response.bounds=NULL,
                                               beta.pilot=NULL,beta.normal=NULL) {
  n <- length(x)
  nx <- length(gx)
  ny <- length(gy)
  if (B < 2L)
    stop("smoothed-variance bootstrap requires at least two iid resamples",call.=FALSE)
  # The beta qualification broadens only the response donor distribution.
  beta <- !is.null(beta.pilot)
  pilot.hx <- if (beta) hx else sqrt(2)*hx
  norm <- if (beta) beta.normal else
    .np_conditional_smooth_map(n,32L,2L,list(phase="normalization",x=x,hx=pilot.hx))
  bounded <- !is.null(response.bounds)
  midpoint <- median(y)
  columns <- 5L * nx
  projection <- list(phase="projection", x=x, hx=pilot.hx, normal=norm,
                     predictors=cbind(W,U,W^2,U^2,W*U), kernel="gaussian")
  variance <- list(phase="response", y=y, hy=hy, gy=gy, median=midpoint,
                   nx=nx, kernel="gaussian", bounded=bounded)
  if (beta) {
    projection$kernel <- variance$kernel <- "beta"
    beta.pilot$donor.rate <- beta.pilot$rate/2
    projection$pilot <- beta.pilot
    columns <- columns + 5L * ny
    response <- function(width)
      .np_conditional_smooth_beta_values(beta.pilot$left,beta.pilot,
        beta.pilot$rate*(hy/width)^2,beta.pilot$right)
  } else if (bounded) {
    # Both fitted response kernels keep their original widths as the donor pilot broadens.
    projection$pilot <- .np_conditional_smooth_trunc_plan(y, gy, hy, response.bounds,
                                                          jitter.hy=sqrt(2)*hy)
    columns <- columns + 5L * ny
    response <- function(width)
      .np_conditional_smooth_trunc_values(y, gy, gy<=midpoint, width, response.bounds)
  } else {
    rule <- .np_conditional_local_gh(96L)
    variance$nodes <- sqrt(2)*rule$x
    variance$weights <- rule$w
    response <- function(width)
      vapply(gy,function(t) pnorm((t-y)/width,lower.tail=t<=midpoint),numeric(n))
  }
  variance$donor <- .np_conditional_smooth_map(n,32L,columns,projection)
  spread <- .np_conditional_smooth_map(ny,1L,nx,variance)
  second <- spread[rows[,2:1,drop=FALSE]]
  plan <- list(fine=W,main=U,fine.y=response(hy),main.y=response(hy*sqrt(2)),
    x.index=rows[,1L],groups=unname(split(seq_len(nrow(rows)),factor(rows[,2L],levels=seq_len(ny)))),
    center=tail.center,sd=se,second.sd=second,tile.label="Conditional CDF iid-pairs maxima")
  maxima <- .np_conditional_pairs_draw_maxima(plan,B)
  critical <- apply(maxima,1L,quantile,probs=1-alpha,type=1L,names=FALSE)
  if (any(!is.finite(critical)) || any(critical<=0))
    stop("smoothed-variance has no positive finite iid-pairs maximum critical value",call.=FALSE)
  names(critical) <- c("fitted","broader")
  width <- pmax(critical[1L]*se,critical[2L]*second)
  limits <- cbind(lower=center-width, upper=center+width)
  construction <- "envelope of iid-pairs maximum bands using the fitted variance pilot and a sqrt(2)-broader variance pilot"
  if (beta) construction <- "envelope of iid-pairs maximum bands using the fitted and sqrt(2)-broader beta response donor, with the conditioning pilot fixed"
  if (bounded) {
    key <- rows[,1L] + as.double(nx)*(rows[,2L]-1L)
    distinct <- !duplicated(key)
    reference <- .np_conditional_bounded_reference(x, y, gx, gy, rows[distinct,1L],
      rows[distinct,2L], alpha, sum(distinct), joint=FALSE, include.ties=TRUE)$point
    index <- match(key,key[distinct])
    limits[,1L] <- pmin(limits[,1L], pmax(0,reference[index,1L]))
    limits[,2L] <- pmax(limits[,2L], pmin(1,reference[index,2L]))
    construction <- paste(construction, "with local count limits for the bounded response")
  }
  list(center=center,original=original,se=se,bands=list(simultaneous=limits),
    alpha=alpha,B=B,law="inid",correction="smoothed-variance",calibration="percentile",
    settings=list(critical.components=critical),studentizer.ratio.range=range(second/se),
    grid.size=nrow(unique(rows)),scope="finite displayed coordinates within this panel and scalar target",
    conditioning="fitted bandwidths and evaluation coordinates held fixed",
    marginal.scale="original fitted smoothed conditional and random-design standard error",
    studentization="one standardized maximum per variance pilot on the same whole-pair resamples",
    endpoint.construction=construction,
    physical.bandwidth=c(x=hx,y=hy),estimated.numerical.bytes=bytes)
}
