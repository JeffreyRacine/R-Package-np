# The selected rank in each marginal is fixed. A deletion uses one of the
# two adjacent radii according to whether the deleted row was inside.
.np_udist_dimension_nn_prepare <- function(bws,x) {
  n <- nrow(x)
  if (n<3L || !all(vapply(x,function(v) is.numeric(v) && all(is.finite(v)),logical(1))))
    stop("Gaussian joint CDF bands require finite continuous observations",call.=FALSE)
  h <- .np_physical_bandwidth(bws)
  if (length(h)!=ncol(x)) stop("one fitted neighbour count is required per coordinate",call.=FALSE)
  pkg <- getNamespaceName(environment(.np_physical_bandwidth))
  adaptive <- identical(bws$type,"adaptive_nn")
  rank <- vapply(h,function(value) {
    r <- .Call("C_np_plot_ann_rank_decode",as.double(value),as.integer(n),PACKAGE=pkg)
    index <- as.double(r$lookup) + as.integer(adaptive)
    if (r$extended || r$distance.scale!=1 || r$lookup<1L || index>=n)
      stop("Gaussian joint CDF deletion requires unscaled fitted counts strictly below sample size",call.=FALSE)
    as.integer(index)
  },integer(1))
  if (adaptive && 8*20*as.double(n)*ncol(x) > 256*1024^2)
    stop("joint Gaussian CDF workspace exceeds 256 MiB per process",call.=FALSE)
  list(dimension.nn=TRUE, adaptive=adaptive, kernel=bws[["ckertype",exact=TRUE]], x=x, n=n, rank=unname(rank),
       sorted=if (!adaptive) lapply(x,sort),
       donors=if (adaptive) .np_udist_dimension_ann_geometry(x,rank),
       numeric.coordinate=rep(TRUE,ncol(x)),known=FALSE,plot.law="gaussian",plot.calibration="symmetric-sd")
}

.np_udist_dimension_gnn_axis <- function(x,at,h,next.h,upper,compact.cdf=NULL) {
  z <- (at-x)/h
  next.z <- (at-x)/next.h
  # A high threshold stores minus its survival probability. The omitted unit
  # is restored after centering, including in the pilot difference.
  tail <- if (is.null(compact.cdf)) {
    function(z) if (upper) -pnorm(z,lower.tail=FALSE) else pnorm(z)
  } else if (upper) {
    function(z) -compact.cdf(-z)
  } else compact.cdf
  list(main=tail(z),wide=tail(z/sqrt(2)),fine=tail(z*sqrt(2)),
       next.main=tail(next.z),next.wide=tail(next.z/sqrt(2)),
       inside=abs(at-x)<=h,below=x<=at,upper=as.integer(upper))
}

.np_udist_dimension_gnn_row <- function(axes,n) {
  d <- length(axes)
  mask <- integer(n)
  below <- rep(TRUE,n)
  for (j in seq_len(d)) {
    mask <- mask + bitwShiftL(1L,j-1L)*axes[[j]]$inside
    below <- below & axes[[j]]$below
  }
  product <- function(layer,group=0L) {
    residual <- 0
    unit <- 1L
    for (j in seq_len(d)) {
      axis <- axes[[j]]
      changed <- bitwAnd(as.integer(group),bitwShiftL(1L,j-1L))!=0L
      p <- axis[[if (changed) paste0("next.",layer) else layer]]
      residual <- residual*(axis$upper+p)+unit*p
      unit <- unit*axis$upper
    }
    residual
  }
  main <- product("main")
  wide <- product("wide")
  first <- mean(main)
  center <- mean(2*main-wide)
  pilot <- mean(2*product("fine")-main)
  deleted <- numeric(n)
  for (group in unique(mask)) {
    donor <- which(mask==group)
    coefficient <- if (group==0L) 2*main-wide else 2*product("main",group)-product("wide",group)
    deleted[donor] <- (sum(coefficient)-coefficient[donor])/(n-1)
  }
  list(first=first,center=center,pilot=pilot,count=sum(below),offset=as.integer(all(vapply(axes,`[[`,0L,"upper")!=0L)),
       factor= -sqrt((n-1)/n)*(deleted-mean(deleted)))
}

# A population-quantile lattice of K^d corners brackets every threshold.
# Its marginal spacings cost at most d/K in probability. Choose K from n,d
# and alpha only, before observing any fitted coordinates or counts.
.np_udist_dimension_gnn_bracket <- function(count,n,d,alpha,ordered.levels=NULL) {
  limits <- function(count,K) {
    # A cut below the top ordered category need not give mass one at the upper corner.
    logtail <- if (is.null(ordered.levels)) log(alpha/2)-log(expm1(d*log(K)))
               else log(alpha/(2*ordered.levels))-d*log1p(K)
    lo <- numeric(length(count));hi <- rep(1,length(count))
    l <- count>0;u <- count<n
    lo[l] <- qbeta(logtail,count[l],n-count[l]+1,log.p=TRUE)
    hi[u] <- qbeta(logtail,count[u]+1,n-count[u],lower.tail=FALSE,log.p=TRUE)
    cbind(pmax(0,lo-d/K),pmin(1,hi+d/K))
  }
  ks <- unique(round(exp(seq(log(2),log(16*as.double(n)),length.out=81L))))
  nominal.count <- round(n/2^d)
  width <- vapply(ks,function(k) diff(as.numeric(limits(nominal.count,k))),numeric(1))
  limits(count,ks[which.min(width)])
}

.np_udist_dimension_nn_inference <- function(state,grid,alpha,B,bands) {
  .np_udist_orthant_faces(state,grid,alpha)
  adaptive <- isTRUE(state$adaptive)
  domain <- state[["normal.domain", exact=TRUE]]
  if (!is.null(domain)) {
    on.median <- vapply(seq_along(grid), function(j) all(grid[[j]] == domain[2L,j]), logical(1L))
    inside <- vapply(seq_along(grid), function(j)
      all(grid[[j]] >= domain[1L,j] & grid[[j]] <= domain[3L,j]), logical(1L))
    if (!identical(bands, "pointwise") || sum(!on.median) > 1L || !all(inside))
      stop(sprintf("joint %s %s normal-SD requires a pointwise median slice between the marginal 10th and 90th percentiles; use xq=.5 and xtrim=.1",
        if (identical(state$kernel,"gaussian")) "Gaussian" else state$kernel, if (adaptive) "ANN" else "GNN"), call.=FALSE)
  }
  B <- .np_plot_gaussian_integer(B,"joint Gaussian CDF draws")
  if (B<2L) stop("joint Gaussian CDF requires at least two draws",call.=FALSE)
  n <- state$n;d <- ncol(grid);m <- nrow(grid)
  size <- nrow(unique(grid))
  joint <- any(bands!="pointwise")
  wave <- as.integer(min(B,max(1,floor(8*1024^2/(8*(as.double(n)+m))))))
  # For pointwise requests each deletion row is released before the next.
  # Only joint inference retains the factor or allocates Gaussian innovations.
  bytes <- 8*(20*as.double(n)*d+16*as.double(m)*d)
  if (adaptive) {
    bytes.per.row <- 8 * as.double(n) * (8*d+16)
    tile <- max(1L, min(m, 32L, floor(8*1024^2/bytes.per.row)))
    bytes <- bytes + tile*bytes.per.row
  }
  if (joint) bytes <- bytes+8*(4*as.double(n)*m+8*(as.double(n)+m)*wave+12*as.double(B))
  if (!is.finite(bytes) || bytes>256*1024^2) stop("joint Gaussian CDF workspace exceeds 256 MiB per process",call.=FALSE)
  compact.cdf <- switch(state$kernel,
    gaussian=NULL, epanechnikov=.np_conditional_epan_cdf,
    uniform=function(z) punif(z,-1,1))
  factor <- if (joint) matrix(0,m,n)
  first <- main <- pilot <- se <- offset <- numeric(m)
  count <- integer(m)
  if (adaptive) {
    cdf <- if (is.null(compact.cdf)) pnorm else compact.cdf
    for (start in seq.int(1L, m, by=tile)) {
      i <- seq.int(start, min(m, start+tile-1L))
      part <- .np_udist_dimension_ann_tile(state$donors, grid[i,,drop=FALSE], cdf)
      first[i] <- part$first
      main[i] <- part$center
      pilot[i] <- part$pilot
      offset[i] <- part$offset
      count[i] <- part$count
      se[i] <- sqrt(rowSums(part$factor^2))
      if (joint) factor[i,] <- part$factor
    }
  } else {
    geometry <- lapply(seq_len(d),function(j) {
      at <- unique(grid[[j]])
      h <- .np_marginal_nn_radius(state$sorted[[j]],at,state$rank[j])
      next.h <- .np_marginal_nn_radius(state$sorted[[j]],at,state$rank[j]+1L)
      if (any(!is.finite(h) | h<=0 | !is.finite(next.h) | next.h<h))
        stop("joint Gaussian CDF has a zero or undefined fitted radius",call.=FALSE)
      list(at=at,index=match(grid[[j]],at),h=h,next.h=next.h,upper=at>median(state$sorted[[j]]))
    })
    at.axis <- function(j,i) {
      v <- geometry[[j]];a <- v$index[i]
      .np_udist_dimension_gnn_axis(state$x[[j]],v$at[a],v$h[a],v$next.h[a],v$upper[a],compact.cdf)
    }
    # Ordinary panels are slices. Reuse each constant marginal across its rows.
    fixed <- lapply(seq_len(d),function(j) if(length(geometry[[j]]$at)==1L) at.axis(j,1L))
    for (i in seq_len(m)) {
      axes <- lapply(seq_len(d),function(j) if (is.null(fixed[[j]])) at.axis(j,i) else fixed[[j]])
      row <- .np_udist_dimension_gnn_row(axes,n)
      first[i] <- row$first; main[i] <- row$center; pilot[i] <- row$pilot; offset[i] <- row$offset
      count[i] <- row$count;se[i] <- sqrt(sum(row$factor^2))
      if (joint) factor[i,] <- row$factor
    }
  }
  if (any(!is.finite(c(first,main,pilot,se))))stop("nonfinite joint Gaussian CDF row",call.=FALSE)
  gap <- abs(main-pilot)
  local <- .np_orthant_count_limits(count,n,alpha/2)
  local <- .np_udist_orthant_extreme_limits(local,state$x,grid,alpha)-offset
  point <- pmax(qnorm(1-alpha/2)*se+gap,main-local[,1],local[,2]-main)
  endpoints <- list(pointwise=cbind(main-point,main+point))
  critical <- 0
  if (joint) {
    maximum <- .np_udist_joint_nn_gaussian_maximum(factor,se,B,wave,alpha)
    ref <- .np_udist_dimension_gnn_bracket(count,n,d,alpha)-offset
    env <- .np_udist_nn_gaussian_envelope(main,se,point,gap,maximum[["raw"]],maximum[["standardized"]],
                                          ref,ref[,1L],ref[,2L],alpha,size)
    endpoints$simultaneous <- env$joint;endpoints$bonferroni <- env$bonf
    critical <- env$critical
  }
  intervals <- lapply(endpoints[bands],function(z)array(z+offset,c(m,2L,1L)))
  list(center=main+offset,original.center=first+offset,se=se,intervals=intervals,
       resolution=if(joint) .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),"simultaneous"),
       settings=list(construction=paste("multivariate",if (is.null(compact.cdf)) "Gaussian" else state$kernel,
         if (adaptive) "adaptive-neighbour CDF" else "generalized-neighbour CDF"),law="gaussian",
         calibration="symmetric-sd",B=B,draws=if(joint) B else 0L,alpha=alpha,critical=critical,
         sample.size=n,stochastic.family.size=size,endpoint.construction="Gaussian delete-one process with marginal extreme protection and a uniform joint orthant probability bracket"))
}
