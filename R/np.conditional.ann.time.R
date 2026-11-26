.np_conditional_ann_time <- function(plan, grid, h, B, alpha, band, selection) {
  n <- length(plan$x)
  m <- nrow(grid)
  size <- nrow(unique(grid))
  tail <- alpha/(2*size)
  joint <- band!="pointwise"
  # Keep the working time-block reference within the same per-process budget.
  k <- min(n,max(14L,ceiling(n^(2/3))))
  extra <- 8*(16*as.double(m)+8*n+6*as.double(k)*min(64L,m))
  work <- .np_conditional_ann_workspace(n,m,length(plan$gx),length(plan$gy),B,alpha,size,extra)
  if (plan$cdf) plan$survival <- which(plan$gy>median(plan$y))
  shift <- as.double(plan$index[,2L] %in% plan$survival)
  original <- .np_conditional_ann_donors(plan,rep.int(1L,n))
  main <- .np_conditional_ann_layer(plan,original,1)
  center <- 2*main-.np_conditional_ann_layer(plan,original,sqrt(2))
  pilot <- 2*.np_conditional_ann_layer(plan,original,1/sqrt(2))-main
  draw <- .np_block_counts_drawer(n,B,selection$length,selection$law)
  sample <- .np_conditional_ann_sample(plan,center,B,work,draw=draw)
  if (any(!is.finite(c(sample$cuts,sample$se,sample$maxima))))
    stop("nonfinite temporal adaptive-neighbour pairs process",call.=FALSE)
  radius <- unname(quantile(sample$maxima,1-alpha,type=1L))
  low <- pmin(center,pilot)
  high <- pmax(center,pilot)
  local <- full <- matrix(0,m,2L)
  for (first in seq.int(1L,m,by=64L)) {
    i <- seq.int(first,min(m,first+63L))
    gx <- unique(grid$x[i]); gy <- unique(grid$y[i])
    v <- .np_conditional_time_local(plan$x,plan$y,gx,gy,match(grid$x[i],gx),match(grid$y[i],gy),
                                    plan$cdf,alpha,tail,selection$length,joint)
    local[i,] <- v$point
    if (joint) full[i,] <- v$full
  }
  combine <- function(left,right,reference) {
    cbind(pmin(shift+(low+left),reference[,1L]),pmax(shift+(high+right),reference[,2L]))
  }
  point <- combine(pmin(0,sample$cuts[2L,]-center),pmax(0,sample$cuts[3L,]-center),local)
  out <- list(pointwise=point)
  if (joint) {
    sim <- combine(-radius,radius,full)
    sim <- cbind(pmin(sim[,1L],point[,1L]),pmax(sim[,2L],point[,2L]))
    bon <- combine(pmin(0,sample$cuts[1L,]-center),pmax(0,sample$cuts[4L,]-center),full)
    out$simultaneous <- sim
    out$bonferroni <- cbind(pmin(bon[,1L],sim[,1L]),pmax(bon[,2L],sim[,2L]))
  }
  center <- shift+center
  if (plan$cdf) out <- lapply(out,function(v)
    cbind(pmax(pmin(0,center),v[,1L]),pmin(pmax(1,center),v[,2L])))
  list(center=center,original=shift+main,se=sample$se,bands=out,critical=radius,
       critical.units=if(plan$cdf)"CDF"else"density", B=B,alpha=alpha,law=selection$law,
       grid=grid,physical.bandwidth=h,correction="block-reference",block.selection=selection,
       calibration="pairs-percentile",estimated.numerical.bytes=work$bytes,
       conditioning="fitted neighbour counts held fixed, radii recomputed on each ordered pairs resample",
       scope="experimental finite-panel weak-dependence conditional adaptive-neighbour bands",
       endpoint.construction="paired time-block percentiles, bandwidth sensitivity and local block-count intervals",
       resolution.limited=band %in% c("all","bonferroni") && B*tail<1)
}
