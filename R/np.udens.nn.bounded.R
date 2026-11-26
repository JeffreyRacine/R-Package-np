.np_nn_radial_support_mass <- function(kernel, bounds, owner, radius) {
  cdf <- switch(kernel,gaussian=pnorm,epanechnikov=.np_conditional_epan_cdf,
                uniform=function(v) pmin(1,pmax(0,.5+.5*v)))
  cdf((bounds[2L]-owner)/radius)-cdf((bounds[1L]-owner)/radius)
}

# The fitted density's truncation normalizer follows the owner of the radius.
.np_udens_radial_nn_weights <- function(plan, x, delta, h) {
  owner <- if (plan$ann) x else plan$grid
  dimension <- if (plan$ann) 2L else 1L
  u <- sweep(delta,dimension,h,"/")
  kernel <- switch(plan$kernel,
    gaussian = dnorm(u),
    epanechnikov = { u[] <- pmax(0,1-(u/sqrt(5))^2); .75/sqrt(5)*u },
    uniform = .5*sweep(abs(delta),dimension,h,"<"))
  mass <- .np_nn_radial_support_mass(plan$kernel,plan$bounds,owner,h)
  if (any(!is.finite(mass)) || any(mass<=0))
    stop("bounded nearest-neighbour density has unresolved kernel normalization",call.=FALSE)
  sweep(kernel,dimension,h*mass,"/")
}

# At a fixed target the enclosed mass has a beta order-statistic law. Given
# its radius, the k-1 interior donors split between the halves binomially.
.np_udens_directional_spacing <- function(x, grid, radius, k, support, alpha, pooled) {
  mass <- qbeta(c(alpha/4, 1-alpha/4), k, length(x)-k+1L)
  inside <- which(grid-radius >= support[1L] & grid+radius <= support[2L])
  trials <- k-1L
  for (i in inside) {
    offset <- x-grid[i]
    inner <- abs(offset) < radius[i]
    # Retain every possible side assignment for a target or distance tie.
    left <- min(trials, sum(inner & offset < 0))
    right <- min(trials, sum(inner & offset > 0))
    low <- min(left, trials-right)
    high <- max(left, trials-right)
    lo <- if (low == 0L) 0 else qbeta(alpha/4, low, trials-low+1L)
    hi <- if (high == trials) 1 else qbeta(1-alpha/4, high+1L, trials-high)
    pooled[i,1L] <- min(pooled[i,1L], mass[1L]*min(lo,1-hi)/radius[i])
    pooled[i,2L] <- max(pooled[i,2L], mass[2L]*max(hi,1-lo)/radius[i])
  }
  pooled
}

.np_udens_bounded_nn_inference <- function(plan, empirical, alpha, B, bands, workspace, calibration="pairs-percentile") {
  n <- length(plan$sorted)
  size <- length(unique(plan$grid))
  ones <- rep.int(1L,n)
  evaluate <- function(scale=1,corrected=TRUE)
    .np_udens_nn_two_scale(plan,ones,scale=scale,corrected=corrected)
  mu <- evaluate()
  obs <- evaluate(corrected=FALSE)
  pilot <- evaluate(1/sqrt(2))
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
  point.spacing <- spacing(alpha)
  directional <- !plan$ann && sum(is.finite(plan$bounds)) == 1L &&
    plan$kernel %in% c("gaussian", "epanechnikov")
  if (directional)
    point.spacing <- .np_udens_directional_spacing(plan$sorted, g, r, k, support, alpha, point.spacing)
  paired.sd <- calibration %in% c("symmetric-sd","asymmetric-sd")
  if (paired.sd) {
    draws <- .np_marginal_nn_pairs_draws(plan,B,workspace)
    sample <- .np_udens_nn_sd_limits(draws,mu,pilot,point.spacing,alpha,bands,
                                     asymmetric=identical(calibration,"asymmetric-sd"), size=size)
    critical <- sample$raw
    limits <- sample$widths
  } else {
    sample <- .np_marginal_nn_pairs_sample(plan,B,alpha,mu,rep(FALSE,length(mu)),workspace,
      standardized=plan$ann,partial=plan$ann,family.size=size)
    if (any(!is.finite(sample$se)) || any(sample$se<=0))
      stop("bounded nearest-neighbour density has unresolved pairs variation",call.=FALSE)
    critical <- if (plan$ann) sample$standardized else sample$raw
    half <- if (plan$ann) critical*sqrt(sample$se) else critical
    # Basic pairs intervals invert the two tails around their corrected center.
    cuts <- sweep(-sample$cuts[4:1,,drop=FALSE],2L,2*mu,"+")
    limits <- .np_marginal_nn_pairs_limits(mu,pilot,cuts,half,bands,alpha,score=point.spacing)
  }
  family.spacing <- spacing(alpha/size)
  for (scope in intersect(c("simultaneous","bonferroni"),bands)) {
    limits[[scope]][,1L,1L] <- pmin(limits[[scope]][,1L,1L],family.spacing[,1L])
    limits[[scope]][,2L,1L] <- pmax(limits[[scope]][,2L,1L],family.spacing[,2L])
  }
  resolution <- if (paired.sd)
    .np_band_resolution(B,rep("density",size),alpha,rep(TRUE,size),bands)
  else .np_marginal_nn_resolution(B,size,alpha,bands,"density")
  .np_band_resolution_warn(resolution)
  result <- list(center=mu,original.center=obs,se=sample$se,bands=limits,resolution=resolution,
    settings=list(construction="bounded radial nearest-neighbour density pairs percentiles",
      correction="two-scale support-normalized density",calibration=calibration,law="inid",
      alpha=alpha,B=B,draws=B,critical=critical,
      critical.units=if(plan$ann)"square root of density units" else "density",
      endpoint.construction=if (directional) "inverted pairs tails, pilot sensitivity, panel maximum and directional local spacing"
                            else "inverted pairs tails, pilot sensitivity, panel maximum and local spacing",
      family="requested finite univariate density grid",support=plan$bounds,
      support.source=if(empirical)"fitted sample range" else "declared support",
      bandwidth.procedure=list(rule=if(plan$ann)"fitted count, donor radii and donor normalization recomputed on each sample"
                               else "fitted count, query radii and query normalization recomputed on each sample")))
  if (paired.sd) {
    result$settings$construction <- "bounded radial nearest-neighbour density paired bootstrap SD envelope"
    result$settings$critical.units <- "density"
    result$settings$standardized.critical <- sample$standardized
    result$settings$endpoint.construction <- "inverted marginal bootstrap errors, raw and scaled finite-grid maxima, pilot and bounded spacing"
  }
  result
}
