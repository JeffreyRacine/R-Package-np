# The adaptive radius belongs to the donor on every pairs draw. Reuse the
# native signed kernel at that radius so changes in the fitted kernel are visible.
.np_udens_signed_ann_value <- function(plan, counts, corrected = TRUE) {
  count <- counts[plan$order]
  keep <- count > 0L
  x <- plan$sorted[keep]
  weight <- count[keep]
  radius <- .np_marginal_nn_radius(rep.int(x, weight), x, plan$rank+1L)
  if (any(!is.finite(radius)) || any(radius <= 0))
    stop("signed adaptive density has a zero or nonfinite donor radius",call.=FALSE)
  package <- getNamespaceName(environment(.np_physical_bandwidth))
  layer <- function(order, scale = 1) {
    code <- as.integer((if (plan$kernel=="gaussian") 0L else 4L)+order/2L-1L)
    v <- .Call("C_np_plot_ann_kernel_terms",matrix(x),matrix(plan$grid),
      matrix(radius*scale),code,matrix(c(-Inf,Inf)),256*1024^2,PACKAGE=package)$weight
    drop(crossprod(weight,matrix(v,length(x),length(plan$grid))))/sum(weight)
  }
  degree <- plan$kernel.order
  value <- if (!corrected) layer(degree) else if (degree<8L) layer(degree+2L)
    else 2*layer(8L)-layer(8L,2^(1/8))
  if (any(!is.finite(value))) stop("nonfinite higher-order adaptive density",call.=FALSE)
  value
}

.np_udens_signed_ann_inference <- function(plan, workspace, alpha, B, bands) {
  n <- length(plan$sorted)
  ones <- rep.int(1L,n)
  mu <- .np_udens_signed_ann_value(plan,ones)
  observed <- .np_udens_signed_ann_value(plan,ones,corrected=FALSE)
  m <- length(unique(plan$grid))
  draws <- .np_marginal_nn_pairs_draws(plan,B,workspace)
  se <- apply(draws,1L,sd)
  if (any(!is.finite(se)) || any(se<=0))
    stop("signed adaptive density has unresolved pairs variation",call.=FALSE)
  probs <- c(alpha/(2*m),alpha/2,1-alpha/2,1-alpha/(2*m))
  cuts <- vapply(seq_along(mu),function(i)
    quantile(draws[i,],probs,type=1L,names=FALSE),numeric(4L))
  raw <- unname(quantile(apply(abs(draws-mu),2L,max),1-alpha,type=1L))
  k <- max(4L,ceiling(sqrt(n)))
  length.window <- 2*.np_marginal_nn_radius(plan$sorted,plan$grid,k)
  if (any(!is.finite(length.window)) || any(length.window<=0))
    stop("signed adaptive density has unresolved reference spacing",call.=FALSE)
  spacing <- function(level)
    outer(1/length.window,qbeta(c(level/2,1-level/2),k,n-k+1L))
  local <- spacing(alpha)
  point <- cbind(pmin(mu,2*mu-cuts[3L,],local[,1L]),
                 pmax(mu,2*mu-cuts[2L,],local[,2L]))
  panel <- spacing(alpha/m)
  joint <- cbind(pmin(point[,1L],mu-raw,panel[,1L]),pmax(point[,2L],mu+raw,panel[,2L]))
  bonf <- cbind(pmin(joint[,1L],2*mu-cuts[4L,]),pmax(joint[,2L],2*mu-cuts[1L,]))
  limits <- lapply(list(pointwise=point,simultaneous=joint,bonferroni=bonf)[bands],
    function(v) array(v,c(length(mu),2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  resolution <- .np_marginal_nn_resolution(B,m,alpha,bands,"density")
  .np_band_resolution_warn(resolution)
  list(center=mu,original.center=observed,se=se,bands=limits,resolution=resolution,
    settings=list(construction="higher-order adaptive density pairs percentiles",
      correction=if(plan$kernel.order<8L)"next even-order density at fitted radii" else "signed two-scale eighth-order density",
      calibration="pairs-percentile",law="inid",alpha=alpha,B=B,draws=B,critical=raw,
      critical.units="density",family="requested finite univariate density grid",
      endpoint.construction="basic pairs percentiles, empirical finite-grid maximum and local spacing probabilities",
      bandwidth.procedure=list(rule="fitted count, donor radii recomputed in every pairs resample")))
}
