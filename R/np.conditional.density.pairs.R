# The two fitted ratios in each paired sample share its entire count vector.
# Accumulate the maximum before returning from the rank that owns the draw.
.np_conditional_pairs_ratio_max <- function(task,plan) {
  counts <- task$value
  storage.mode(counts) <- "double"
  fine.mass <- crossprod(counts,plan$fine)
  main.mass <- crossprod(counts,plan$main)
  if (any(!is.finite(fine.mass)) || any(!is.finite(main.mass)) ||
      any(fine.mass <= 0) || any(main.mass <= 0))
    stop("conditional pairs resample has zero or nonfinite predictor mass",call.=FALSE)
  maximum <- numeric(task$bsz)
  second.sd <- plan[["second.sd",exact=TRUE]]
  if (!is.null(second.sd)) second <- numeric(task$bsz)
  for (j in seq_along(plan$groups)) {
    at <- plan$groups[[j]]
    ix <- plan$x.index[at]
    fine <- crossprod(counts,plan$fine*plan$fine.y[,j])/fine.mass
    main <- crossprod(counts,plan$main*plan$main.y[,j])/main.mass
    delta <- sweep(2*fine[,ix,drop=FALSE]-main[,ix,drop=FALSE],2L,plan$center[at],"-")
    maximum <- pmax(maximum,apply(abs(sweep(delta,2L,plan$sd[at],"/")),1L,max))
    if (!is.null(second.sd))
      second <- pmax(second,apply(abs(sweep(delta,2L,second.sd[at],"/")),1L,max))
  }
  if (is.null(second.sd)) matrix(maximum,ncol=1L) else cbind(maximum,second)
}

.np_conditional_density_pairs_interval <- function(W,U,y,gy,hy,rows,center,original,se,alpha,B,bytes,hx,block.selection=NULL,response=NULL) {
  if (B<2L) stop("smoothed-density bootstrap requires at least two pairs resamples",call.=FALSE)
  ordered <- !is.null(block.selection)
  law <- if (ordered) block.selection$law else "inid"
  label <- if (ordered) paste(law,"block") else "iid"
  plan <- list(fine=W, main=U, fine.y=if (is.null(response)) dnorm(outer(y,gy,"-"),sd=hy/sqrt(2)) else response$fine,
    main.y=if (is.null(response)) dnorm(outer(y,gy,"-"),sd=hy) else response$main, x.index=rows[,1L],
    groups=unname(split(seq_len(nrow(rows)),factor(rows[,2L],levels=seq_along(gy)))),
    center=center, sd=se, tile.label=paste("Conditional density",paste0(label,"-pairs"),"maxima"))
  maxima <- .np_conditional_pairs_draw_maxima(plan,B,block.selection)
  critical <- unname(quantile(maxima,1-alpha,type=1L))
  if (!is.finite(critical) || critical <= 0)
    stop("smoothed-density has no positive finite pairs-bootstrap maximum critical value",call.=FALSE)
  result <- list(center=center,original=original,se=se,
       bands=list(simultaneous=cbind(lower=center-critical*se,upper=center+critical*se)),
       alpha=alpha,B=B,law=law,calibration="percentile",correction="smoothed-density",
       critical=critical,critical.units="fitted smoothed standard deviations",
       grid.size=nrow(unique(rows)),scope="finite displayed coordinates within this panel and scalar target",
       conditioning="fitted bandwidths and evaluation coordinates held fixed",
       marginal.scale="fitted smoothed conditional and random-design standard error",
       studentization="original coordinate-specific fitted smoothed standard error",
       endpoint.construction=paste0(label,"-pairs quantile of the maximum absolute resampled two-scale displacement divided by the fitted smoothed standard error"),
       estimated.numerical.bytes=bytes,physical.bandwidth=c(x=hx,y=hy))
  if (ordered) {
    result$block.selection <- block.selection
    result$dependence <- sprintf("%s block pairs with length %d (%s)",law,block.selection$length,block.selection$source)
  }
  result
}

.np_conditional_pairs_draw_maxima <- function(plan,B,block.selection=NULL) {
  n <- nrow(plan$fine)
  ordered <- !is.null(block.selection)
  columns <- if (is.null(plan[["second.sd",exact=TRUE]])) 1L else 2L
  maxima <- matrix(0,columns,B)
  sampler <- if (ordered) .np_block_counts_drawer(n,B,block.selection$length,block.selection$law)
  draw <- sampler
  if (any(plan$fine==0) || any(plan$main==0)) {
    # Check rare numerical underflow on the coordinator before distributing a wave.
    prob <- rep.int(1/n,n)
    draw <- function(first,last) {
      counts <- if (ordered) sampler(first,last) else rmultinom(last-first+1L,n,prob)
      if (any(crossprod(counts,plan$fine)<=0) || any(crossprod(counts,plan$main)<=0))
        stop("conditional pairs resample has zero predictor mass",call.=FALSE)
      counts
    }
  }
  for (first in seq.int(1L,B,by=512L)) {
    count <- min(512L,B-first+1L)
    ids <- seq.int(first,length.out=count)
    maxima[,ids] <- .np_conditional_pairs_wave(plan,n,count,"paired-ratio-max",columns,draw,offset=first-1L)
  }
  maxima
}
