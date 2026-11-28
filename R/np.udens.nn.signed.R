# The native kernel accepts radii on its first argument. Kernel symmetry
# permits the query-owned balloon radii to use the transposed calculation.
.np_udens_signed_nn_value <- function(plan, counts, corrected = TRUE) {
  count <- counts[plan$order]
  keep <- count > 0L
  x <- plan$sorted[keep]
  weight <- count[keep]
  ann <- plan$ann
  owner <- if(ann) x else plan$grid
  other <- if(ann) plan$grid else x
  radius <- .np_marginal_nn_radius(rep.int(x, weight), owner, plan$rank+as.integer(ann))
  if (any(!is.finite(radius)) || any(radius <= 0))
    stop(if (ann) "signed adaptive density has a zero or nonfinite donor radius" else
      "signed generalized density has a zero or nonfinite query radius",call.=FALSE)
  package <- getNamespaceName(environment(.np_physical_bandwidth))
  layer <- function(order, scale = 1) {
    code <- as.integer((if (plan$kernel=="gaussian") 0L else 4L)+order/2L-1L)
    v <- .Call("C_np_plot_ann_kernel_terms",matrix(owner),matrix(other),
      matrix(radius*scale),code,matrix(c(-Inf,Inf)),256*1024^2,PACKAGE=package)$weight
    v <- matrix(v,length(owner),length(other))
    if(ann) drop(crossprod(weight,v))/sum(weight) else drop(v%*%weight)/sum(weight)
  }
  degree <- plan$kernel.order
  value <- if (!corrected) layer(degree) else if (degree<8L) layer(degree+2L)
    else 2*layer(8L)-layer(8L,2^(1/8))
  if (any(!is.finite(value))) stop(if (ann) "nonfinite higher-order adaptive density" else "nonfinite higher-order generalized density",call.=FALSE)
  value
}

.np_udens_signed_nn_inference <- function(plan, workspace, alpha, B, bands, calibration="pairs-percentile") {
  n <- length(plan$sorted)
  ones <- rep.int(1L,n)
  mu <- .np_udens_signed_nn_value(plan,ones)
  observed <- .np_udens_signed_nn_value(plan,ones,corrected=FALSE)
  m <- length(unique(plan$grid))
  draws <- .np_marginal_nn_pairs_draws(plan,B,workspace)
  k <- max(4L,ceiling(sqrt(n)))
  length.window <- 2*.np_marginal_nn_radius(plan$sorted,plan$grid,k)
  if (any(!is.finite(length.window)) || any(length.window<=0))
    stop(if(plan$ann) "signed adaptive density has unresolved reference spacing" else "signed generalized density has unresolved reference spacing",call.=FALSE)
  spacing <- function(level)
    outer(1/length.window,qbeta(c(level/2,1-level/2),k,n-k+1L))
  local <- spacing(alpha)
  panel <- spacing(alpha/m)
  if (calibration %in% c("symmetric-sd","asymmetric-sd")) {
    asymmetric <- identical(calibration,"asymmetric-sd")
    process <- .np_udens_nn_sd_limits(draws,mu,mu,local,alpha,bands,asymmetric,m)
    limits <- process$widths
    for (scope in names(limits)) {
      v <- limits[[scope]]
      if (scope != "pointwise") {
        v[,1L,1L] <- pmin(v[,1L,1L],panel[,1L])
        v[,2L,1L] <- pmax(v[,2L,1L],panel[,2L])
      }
      if (!asymmetric) {
        width <- pmax(mu-v[,1L,1L],v[,2L,1L]-mu)
        v[,1L,1L] <- mu-width
        v[,2L,1L] <- mu+width
      }
      limits[[scope]] <- v
    }
    resolution <- .np_band_resolution(B,rep("density",m),alpha,rep(TRUE,m),bands)
    .np_band_resolution_warn(resolution)
    return(list(center=mu,original.center=observed,se=process$se,bands=limits,
      resolution=resolution,settings=list(
        construction="higher-order nearest-neighbour density paired SD envelope",
        correction=if(plan$kernel.order<8L)"next even-order density at fitted radii" else "signed two-scale eighth-order density",
        calibration=calibration, law="inid", alpha=alpha, B=B, draws=B,
        critical=process$raw, critical.units="density", standardized.critical=process$standardized,
        family="requested finite univariate density grid",
        endpoint.construction="paired error scales, raw and standardized grid maxima, pointwise and adjusted local spacing",
        bandwidth.procedure=list(rule=paste("fitted count,",if(plan$ann)"donor" else "query",
          "radii recomputed in every pairs resample")))))
  }
  se <- apply(draws,1L,sd)
  if (any(!is.finite(se)) || any(se<=0))
    stop(if(plan$ann) "signed adaptive density has unresolved pairs variation" else "signed generalized density has unresolved pairs variation",call.=FALSE)
  probs <- c(alpha/(2*m),alpha/2,1-alpha/2,1-alpha/(2*m))
  cuts <- vapply(seq_along(mu),function(i)
    quantile(draws[i,],probs,type=1L,names=FALSE),numeric(4L))
  roots <- abs(draws-mu)
  raw <- unname(quantile(apply(roots,2L,max),1-alpha,type=1L))
  width <- raw
  if(!plan$ann) {
    partial <- unname(quantile(apply(roots/sqrt(se),2L,max),1-alpha,type=1L))
    width <- partial*sqrt(se)
    split.at <- unname(quantile(plan$sorted,c(.1,.9)))
    zone <- 1L+as.integer(plan$grid>=split.at[1L])+as.integer(plan$grid>split.at[2L])
    groups <- split(seq_along(zone),zone)
    probability <- 1-alpha/length(groups)
    critical <- vapply(groups,function(ii)
      quantile(apply(roots[ii,,drop=FALSE],2L,max),probability,type=1L,names=FALSE),0.)
    width <- pmax(width,unname(critical[as.character(zone)]))
  }
  point <- cbind(pmin(mu,2*mu-cuts[3L,],local[,1L]),
                 pmax(mu,2*mu-cuts[2L,],local[,2L]))
  joint <- cbind(pmin(point[,1L],mu-width,panel[,1L]),pmax(point[,2L],mu+width,panel[,2L]))
  bonf <- cbind(pmin(joint[,1L],2*mu-cuts[4L,]),pmax(joint[,2L],2*mu-cuts[1L,]))
  limits <- lapply(list(pointwise=point,simultaneous=joint,bonferroni=bonf)[bands],
    function(v) array(v,c(length(mu),2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  resolution <- .np_marginal_nn_resolution(B,m,alpha,bands,"density")
  .np_band_resolution_warn(resolution)
  result <- list(center=mu,original.center=observed,se=se,bands=limits,resolution=resolution,
    settings=list(construction="higher-order adaptive density pairs percentiles",
      correction=if(plan$kernel.order<8L)"next even-order density at fitted radii" else "signed two-scale eighth-order density",
      calibration="pairs-percentile",law="inid",alpha=alpha,B=B,draws=B,critical=raw,
      critical.units="density",family="requested finite univariate density grid",
      endpoint.construction="basic pairs percentiles, empirical finite-grid maximum and local spacing probabilities",
      bandwidth.procedure=list(rule="fitted count, donor radii recomputed in every pairs resample")))
  if(!plan$ann) {
    result$settings$construction <- "higher-order generalized density pairs percentiles"
    result$settings$critical <- partial
    result$settings$critical.units <- "square root of density units"
    result$settings$region.bounds <- split.at
    result$settings$region.raw.critical <- critical
    result$settings$region.probability <- probability
    result$settings$region.resolution.limited <- B*alpha/length(groups)<1
    result$settings$endpoint.construction <- "basic pairs percentiles, partially standardized finite-grid maximum, adjusted regional raw maxima and spacing probabilities"
    result$settings$bandwidth.procedure <- list(rule="fitted count, query radii recomputed in every pairs resample")
  }
  result
}
