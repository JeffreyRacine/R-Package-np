# The fitted density's truncation normalizer follows the owner of the radius.
.np_udens_radial_nn_weights <- function(plan, x, delta, h) {
  owner <- if (plan$ann) x else plan$grid
  dimension <- if (plan$ann) 2L else 1L
  u <- sweep(delta,dimension,h,"/")
  kernel <- switch(plan$kernel,
    gaussian = dnorm(u),
    epanechnikov = { u[] <- pmax(0,1-(u/sqrt(5))^2); .75/sqrt(5)*u },
    uniform = .5*sweep(abs(delta),dimension,h,"<"))
  cdf <- switch(plan$kernel,gaussian=pnorm,epanechnikov=.np_conditional_epan_cdf,
                uniform=function(v) pmin(1,pmax(0,.5+.5*v)))
  mass <- cdf((plan$bounds[2L]-owner)/h)-cdf((plan$bounds[1L]-owner)/h)
  if (any(!is.finite(mass)) || any(mass<=0))
    stop("bounded nearest-neighbour density has unresolved kernel normalization",call.=FALSE)
  sweep(kernel,dimension,h*mass,"/")
}

.np_udens_bounded_nn_inference <- function(plan, empirical, alpha, B, bands, workspace) {
  n <- length(plan$sorted)
  size <- length(unique(plan$grid))
  ones <- rep.int(1L,n)
  evaluate <- function(scale=1,corrected=TRUE)
    .np_udens_nn_two_scale(plan,ones,scale=scale,corrected=corrected)
  mu <- evaluate()
  obs <- evaluate(corrected=FALSE)
  pilot <- evaluate(1/sqrt(2))
  sample <- .np_marginal_nn_pairs_sample(plan,B,alpha,mu,rep(FALSE,length(mu)),workspace,
    standardized=plan$ann,partial=plan$ann,family.size=size)
  if (any(!is.finite(sample$se)) || any(sample$se<=0))
    stop("bounded nearest-neighbour density has unresolved pairs variation",call.=FALSE)
  k <- max(4L,ceiling(sqrt(n)))
  g <- plan$grid
  r <- .np_marginal_nn_radius(plan$sorted,g,k)
  extent <- range(plan$sorted)
  support <- if(empirical) extent else plan$bounds
  len <- pmin(support[2L],g+r)-pmax(support[1L],g-r)
  if (any(!is.finite(len)) || any(len<=0))
    stop("bounded nearest-neighbour density has unresolved reference spacing",call.=FALSE)
  spacing <- function(level) {
    probability <- qbeta(c(level/2,1-level/2),k,n-k+1L)
    lo <- probability[1L]/(if(empirical) 2*r else len)
    lo[g<=extent[1L] | g>=extent[2L]] <- 0
    cbind(lo,probability[2L]/len)
  }
  critical <- if (plan$ann) sample$standardized else sample$raw
  half <- if (plan$ann) critical*sqrt(sample$se) else critical
  # Basic pairs intervals invert the two tails around their corrected center.
  cuts <- sweep(-sample$cuts[4:1,,drop=FALSE],2L,2*mu,"+")
  limits <- .np_marginal_nn_pairs_limits(mu,pilot,cuts,half,bands,alpha,score=spacing(alpha))
  family.spacing <- spacing(alpha/size)
  for (scope in intersect(c("simultaneous","bonferroni"),bands)) {
    limits[[scope]][,1L,1L] <- pmin(limits[[scope]][,1L,1L],family.spacing[,1L])
    limits[[scope]][,2L,1L] <- pmax(limits[[scope]][,2L,1L],family.spacing[,2L])
  }
  resolution <- .np_marginal_nn_resolution(B,size,alpha,bands,"density")
  .np_band_resolution_warn(resolution)
  list(center=mu,original.center=obs,se=sample$se,bands=limits,resolution=resolution,
    settings=list(construction="bounded radial nearest-neighbour density pairs percentiles",
      correction="two-scale support-normalized density",calibration="pairs-percentile",law="inid",
      alpha=alpha,B=B,draws=B,critical=critical,
      critical.units=if(plan$ann)"square root of density units" else "density",
      endpoint.construction="inverted pairs tails, pilot sensitivity, panel maximum and local spacing",
      family="requested finite univariate density grid",support=plan$bounds,
      support.source=if(empirical)"fitted sample range" else "declared support",
      bandwidth.procedure=list(rule=if(plan$ann)"fitted count, donor radii and donor normalization recomputed on each sample"
                               else "fitted count, query radii and query normalization recomputed on each sample")))
}
