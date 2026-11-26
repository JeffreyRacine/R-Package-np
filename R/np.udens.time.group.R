# Scalar fixed density uses the same contiguous group and block-process machinery
# as the CDF. The auxiliary here is a pilot density in physical units.
.np_udens_time_group_prepare <- function(bws,x,center,law,calibration,band,blocklen,automatic) {
  beta <- identical(bws$ckertype,"beta")
  if (!identical(center,"bias-corrected") || !identical(calibration,"pairs-percentile") ||
      identical(band,"pmzsd") || !inherits(bws,"bandwidth") || !identical(bws$type,"fixed") ||
      !isTRUE(bws$ckerorder==2L) || !bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta") ||
      !identical(bws$ckerbound,if(beta)"fixed" else "none") || !is.data.frame(x) || ncol(x)!=1L ||
      nrow(x)<16L || !is.numeric(x[[1L]]) || any(!is.finite(x[[1L]])))
    stop("density time-group reference requires a corrected scalar fixed-bandwidth second-order density and explicit fixed or geometric pairs percentiles",call.=FALSE)
  h <- .np_physical_bandwidth(bws)
  if(length(h)!=1L || !is.finite(h) || h<=0)
    stop("invalid time-group density bandwidth",call.=FALSE)
  limits <- if(beta)c(bws$ckerlb,bws$ckerub)
  if(beta && (length(limits)!=2L || any(!is.finite(limits)) || !is.finite(diff(limits)) ||
              diff(limits)<=0 || any(x[[1L]]<=limits[1L] | x[[1L]]>=limits[2L])))
    stop("time-group beta density requires a known finite interval and interior observations",call.=FALSE)
  if (identical(bws$ckertype,"gaussian") && npLogicalOption("np.largeh",TRUE) &&
      diff(range(x[[1L]]))<=h*sqrt(-2*log1p(-npLargehRelTol())))
    stop("near-constant Gaussian time-group density needs a matching fitted contribution",call.=FALSE)
  request <- .np_udens_block_request(x,law,blocklen)
  request$length <- request$blocklen
  make <- function(scale) .np_retained_uniform_constructor(kbandwidth.numeric,
    bw=h*scale,bwscaling=FALSE,bwtype="fixed",ckertype=bws$ckertype,ckerorder=2L,
    ckerbound=bws$ckerbound,ckerlb=bws$ckerlb,ckerub=bws$ckerub,nobs=nrow(x),xdati=untangle(x),xnames=names(x))
  list(x=x,n=nrow(x),bounds=limits,kernels=lapply(c(1,1/sqrt(2),.5),make),
       time.group.density=TRUE,plot.control.version=3L,plot.calibration="pairs-percentile",
       plot.law=law,plot.block.selection=request,plot.block.automatic=isTRUE(automatic) || isTRUE(request$automatic))
}

.np_udens_time_group_rows <- function(state,grid) {
  rows <- function(k) .np_plot_density_matrix(state$kernels[[k]],state$x,grid,"normal")
  original <- rows(1L)
  mid <- rows(2L)
  main <- 2*mid-original
  pilot <- 2*rows(3L)-mid
  center <- rowMeans(main)
  if(any(!is.finite(c(center,pilot))))stop("nonfinite density time-group contribution",call.=FALSE)
  list(center=center,original.center=rowMeans(original),factor=(main-center)/state$n,pilot=pilot)
}

