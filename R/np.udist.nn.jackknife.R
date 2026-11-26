# Delete exactly one original observation while keeping the selected neighbour
# count. Only the two consecutive order statistics can occur after deletion.
.np_udist_nn_jackknife <- function(plan) {
  .np_marginal_nn_jackknife(plan,.np_udist_nn_kernel_rows,"CDF")
}

.np_marginal_nn_jackknife <- function(plan,kernel.rows,quantity) {
  x <- plan$sorted
  n <- length(x); g <- plan$grid; m <- length(g)
  rank <- plan$rank + as.integer(plan$ann)
  if (rank >= n)
    stop("the selected ",quantity," neighbour count cannot be retained after deleting one observation",call.=FALSE)
  at <- if (plan$ann) x else g
  start <- .np_marginal_nn_radius(x,at,rank,start.only=TRUE)
  end <- start+rank-1L
  radius <- pmax(abs(at-x[start]),abs(at-x[end]))
  next.radius <- .np_marginal_nn_radius(x,at,rank+1L)
  if (any(!is.finite(next.radius)) || any(radius<=0))
    stop("unresolved original or deleted-sample ",quantity," radius",call.=FALSE)
  delta <- outer(g,x,"-")
  a <- kernel.rows(plan,x,delta,radius,TRUE)
  change <- kernel.rows(plan,x,delta,next.radius,TRUE)-a
  total <- rowSums(a)-a
  if (plan$ann) {
    # A donor's change belongs to every deletion in its contiguous window
    # apart from deleting the donor itself. Ties at the outer face give
    # identical successive radii whenever window membership is ambiguous.
    group <- function(where) {
      out <- rowsum(t(change),where,reorder=FALSE)
      list(i=as.integer(rownames(out)),v=t(out))
    }
    begin <- group(start); finish <- group(end+1L)
    dif <- matrix(0,m,n+1L)
    dif[,begin$i] <- begin$v
    dif[,finish$i] <- dif[,finish$i,drop=FALSE]-finish$v
    shift <- t(vapply(seq_len(m),function(j)cumsum(dif[j,seq_len(n)]),numeric(n)))
    total <- total+shift-change
  } else {
    sums <- rowSums(change)
    for (j in seq_along(g)) {
      affected <- seq.int(start[j],end[j])
      total[j,affected] <- total[j,affected]+sums[j]-change[j,affected]
    }
  }
  # Column order corresponds to the original observations, including on MPI.
  leave <- total[,order(plan$order),drop=FALSE]/(n-1)
  factor <- -sqrt((n-1)/n)*(leave-rowMeans(leave))
  if (any(!is.finite(factor))) stop("unrepresentable nearest-neighbour ",quantity," jackknife",call.=FALSE)
  factor
}

.np_udist_nn_symmetric_limits <- function(mu, pilot, se, edges, alpha, bands, roots, gaussian, count) {
  active <- which(!edges);m <- length(mu)
  point <- joint <- bonf <- numeric(m)
  raw <- standardized <- 0
  if (length(active)) {
    # Quantiles refer to independent observation-level root vectors; all
    # coordinates in one column use the same resampled or Gaussian draw.
    marginal <- rep(qnorm(1-alpha/2),length(active))
    adjusted <- rep(qnorm(1-alpha/(2*count)),length(active))
    if (ncol(roots)>0L) {
      peak <- pivot <- numeric(ncol(roots))
      for (jj in seq_along(active)) {
        j <- active[jj]
        a <- abs(roots[j,]); z <- a/se[j]
        peak <- pmax(peak,a); pivot <- pmax(pivot,z)
        if (!gaussian) {
          cut <- quantile(z,c(1-alpha,1-alpha/count),names=FALSE,type=1L)
          marginal[jj] <- cut[1L]; adjusted[jj] <- cut[2L]
        }
      }
      raw <- unname(quantile(peak,1-alpha,type=1L))
      standardized <- unname(quantile(pivot,1-alpha,type=1L))
    }
    move <- abs(pilot[active]-mu[active])
    point[active] <- marginal*se[active]+move
    joint[active] <- pmax(point[active],standardized*se[active],raw+move)
    bonf[active] <- pmax(joint[active],adjusted*se[active])
  }
  values <- lapply(list(pointwise=point,simultaneous=joint,bonferroni=bonf)[bands],function(h)
    array(c(mu-h,mu+h),c(m,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  list(intervals=values,raw=raw,standardized=standardized)
}

.np_udist_nn_symmetric <- function(state,grid,alpha,B,bands,normal) {
  g <- grid[[1L]]
  if (!is.data.frame(grid) || !identical(names(grid),names(state$x)) || !length(g) ||
      !is.numeric(g) || any(!is.finite(g)) ||
      (!is.null(state$bounds) && any(g<state$bounds[1L] | g>state$bounds[2L])))
    stop("invalid nearest-neighbour CDF target",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"nearest-neighbour CDF draws")
  if (B<2L || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid CDF confidence level or draw count",call.=FALSE)
  gaussian <- identical(state$plot.law,"gaussian")
  edges <- g %in% state$bounds; size <- length(unique(g[!edges]))
  simulate <- size>0L && (!gaussian || (!normal && any(bands!="pointwise")))
  # Budget full leave-one-out factors, temporary kernel rows, and retained
  # root draws; no training-by-training matrix is required.
  space <- .np_marginal_nn_workspace(state$n,length(g),if(simulate) B else 1L)
  plan <- list(sorted=state$x[[1L]][state$order],order=state$order,grid=g,kernel=state$kernel,
               rank=state$rank,ann=state$ann,bounds=state$bounds)
  one <- rep.int(1L,state$n)
  mu <- .np_udist_nn_pairs_value(plan,one,observed=TRUE)
  obs <- .np_udist_nn_pairs_value(plan,one,corrected=FALSE,observed=TRUE)
  se <- numeric(length(g));roots <- matrix(numeric(),length(g),0L)
  if (size) {
    if (gaussian) {
      F <- .np_udist_nn_jackknife(plan)
      se <- sqrt(rowSums(F^2))
      if (simulate) roots <- .np_bias_process_draws(F,B,"gaussian",NULL)
    } else {
      roots <- .np_marginal_nn_pairs_draws(plan,B,space)-mu
      se <- apply(roots,1L,sd)
    }
    if (any(!is.finite(se)) || any(se[!edges]<=0))
      stop("nearest-neighbour CDF has unresolved interior variation",call.=FALSE)
    se[edges] <- 0
  }
  used <- if (simulate) B else 0L
  settings <- list(construction=if(gaussian) "selected-rank delete-one CDF process" else "selected-rank symmetric pairs CDF process",
    corrected=TRUE,law=state$plot.law,calibration=if(normal) "normal-quantile" else "symmetric-sd",
    alpha=alpha,B=B,draws=used,bwtype=state$type,stochastic.family.size=size,structural.endpoints=which(edges),
    per.process.bytes=space$budget,bandwidth.procedure=list(rule="fitted neighbour count with reranked physical radii"))
  result <- list(center=mu,original.center=obs,se=se,intervals=list(),settings=settings)
  if (normal) return(result)
  pilot <- .np_udist_nn_pairs_value(plan,one,scale=1/sqrt(2),observed=TRUE)
  v <- .np_udist_nn_symmetric_limits(mu,pilot,se,edges,alpha,bands,roots,gaussian,size)
  result$intervals <- v$intervals
  result$settings$critical <- v$standardized; result$settings$critical.units <- "standard deviations"
  result$settings$raw.critical <- v$raw; result$settings$raw.critical.units <- "CDF"
  result$settings$endpoint.construction <- "symmetric smoothed-scale sensitivity and standardized and raw family maxima"
  if (simulate) result$resolution <- .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),bands)
  result
}

