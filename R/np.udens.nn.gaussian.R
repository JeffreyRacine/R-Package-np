# Gaussian inference conditions on the fitted neighbour count and support.
.np_udens_nn_gaussian_prepare <- function(bws,x) {
  bounds <- c(bws$ckerlb,bws$ckerub)
  if (!is.numeric(x[[1L]]) || nrow(x)<4L || any(!is.finite(x[[1L]])) ||
      anyDuplicated(x[[1L]]) || length(bounds)!=2L || anyNA(bounds) || bounds[1L]>=bounds[2L] ||
      any(x[[1L]]<bounds[1L] | x[[1L]]>bounds[2L]))
    stop("nearest-neighbour Gaussian density requires an untied continuous sample inside the fitted support",call.=FALSE)
  ann <- identical(bws$type,"adaptive_nn")
  beta <- identical(bws$ckertype,"beta")
  geometry <- .np_udens_nn_density_geometry(bws,x,ann,beta)
  if (beta && geometry$rank<=5L)
    stop("Gaussian beta density requires a neighbour count above five",call.=FALSE)
  if (geometry$rank+as.integer(ann)>=nrow(x))
    stop("the selected density neighbour count cannot be retained after deleting one observation",call.=FALSE)
  list(x=x,order=geometry$order,rank=geometry$rank,n=nrow(x),kernel=bws$ckertype,
       nn.density=TRUE,ann=ann,bounds=bounds,two.scale=TRUE,
       empirical.bounds=identical(bws$ckerbound,"range"),
       plot.calibration="symmetric-sd",plot.law="gaussian")
}

.np_udens_nn_corrected_rows <- function(plan,x,delta,radius,corrected) {
  a <- .np_udens_joint_nn_rows(plan,x,delta,radius)
  if (!corrected) return(a)
  2*a-.np_udens_joint_nn_rows(plan,x,delta,sqrt(2)*radius)
}

.np_udens_nn_gaussian_inference <- function(plan,alpha,B,bands,empirical) {
  if (!plan$ann && all(is.infinite(plan$bounds)) && identical(plan$kernel,"gaussian"))
    return(.np_udens_gnn_logquad_gaussian(plan,alpha,B,bands))
  if (!plan$ann && all(is.infinite(plan$bounds)) && plan$kernel %in% c("epanechnikov","uniform"))
    return(.np_udens_compact_rank_gaussian(plan,alpha,B,bands))
  n <- length(plan$sorted)
  g <- plan$grid
  size <- length(unique(g))
  ones <- rep.int(1L,n)
  mu <- .np_udens_nn_two_scale(plan,ones)
  original <- .np_udens_nn_two_scale(plan,ones,corrected=FALSE)
  pilot <- .np_udens_nn_two_scale(plan,ones,scale=1/sqrt(2))
  gap <- abs(pilot-mu)
  F <- .np_marginal_nn_jackknife(plan,.np_udens_nn_corrected_rows,"density")
  se <- sqrt(rowSums(F^2))
  if (any(!is.finite(se)) || any(se<=0))
    stop("unresolved Gaussian nearest-neighbour density variation",call.=FALSE)
  joint <- any(bands!="pointwise")
  critical <- if (joint) {
    roots <- .np_bias_process_draws(F,B,"gaussian",NULL)
    unname(quantile(apply(abs(roots/se),2L,max),1-alpha,type=1L))
  } else 0

  k <- max(4L,ceiling(sqrt(n)))
  radius <- .np_marginal_nn_radius(plan$sorted,g,k)
  hull <- range(plan$sorted)
  domain <- if (empirical) hull else plan$bounds
  volume <- pmin(domain[2L],g+radius)-pmax(domain[1L],g-radius)
  whole.line <- all(is.infinite(plan$bounds))
  hull.reference <- empirical || plan$kernel %in% c("uniform","beta") || any(!is.finite(plan$bounds))
  if (any(!is.finite(volume)) || any(volume<=0))
    stop("unresolved density reference window on the fitted support",call.=FALSE)
  width <- function(level) {
    prob <- qbeta(c(level/2,1-level/2),k,n-k+1L)
    lower <- prob[1L]/(if (empirical) 2*radius else volume)
    if (hull.reference) lower[g<=hull[1L] | g>=hull[2L]] <- 0
    pmax(mu-lower,prob[2L]/volume-mu)+gap
  }
  point <- pmax(qnorm(1-alpha/2)*se+gap,width(alpha))
  limits <- list(pointwise=point)
  if (joint) {
    panel <- pmax(point,critical*se+gap,width(alpha/size))
    limits$simultaneous <- panel
    limits$bonferroni <- pmax(panel,qnorm(1-alpha/(2*size))*se+gap)
  }
  intervals <- lapply(limits[bands],function(w)
    array(c(mu-w,mu+w),c(length(g),2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  list(center=mu,original.center=original,se=se,bands=intervals,
       settings=list(construction=if (plan$kernel=="beta") "bounded beta nearest-neighbour Gaussian density" else
           if (whole.line) "whole-line adaptive nearest-neighbour Gaussian density" else
             "bounded radial nearest-neighbour Gaussian density",
         correction=if (whole.line) "two-scale sample-point density" else "two-scale support-normalized density",calibration="symmetric-sd",law="gaussian",
         alpha=alpha,B=if(joint) B else 0L,draws=if(joint) B else 0L,critical=critical,
         critical.units="standard deviations",support=plan$bounds,
         support.source=if (whole.line) "whole real line" else if(empirical) "fitted sample range" else "declared support",
         family="requested finite univariate density grid",
         endpoint.construction=if (whole.line) "complete observation deletion, Gaussian process maximum, local mass spacing and pilot displacement" else
           "complete observation deletion, Gaussian process maximum, bounded mass spacing and pilot displacement"))
}
