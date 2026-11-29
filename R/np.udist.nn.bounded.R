# The selected support is held fixed along with the neighbour rank. A fitted
# sample range is a smoothing parameter and is not a known population bound.
.np_udist_nn_bound_cdf <- function(plan, x, delta, radius, corrected) {
  g <- plan$grid
  lo <- plan$bounds[1L]; hi <- plan$bounds[2L]
  cdf <- switch(plan$kernel,
    gaussian = pnorm,
    epanechnikov = function(u) {
      u[] <- pmin(1,pmax(-1,u/sqrt(5)))
      .5+.25*u*(3-u*u)
    },
    uniform = function(u) {
      u[] <- pmin(1,pmax(-1,u))
      .5+.5*u
    })
  one <- function(h) {
    if (!is.null(plan$tail.pivot)) {
      upper <- g>plan$tail.pivot
      if (plan$ann) return(.np_udist_block_cdf_layer(x,g,h,plan$kernel,plan$bounds,upper))
      return(t(vapply(seq_along(g),function(i)
        .np_udist_block_cdf_layer(x,g[i],h[i],plan$kernel,plan$bounds,upper[i]),numeric(length(x)))))
    }
    if (plan$ann) {
      left <- if (is.finite(lo)) cdf((lo-x)/h) else numeric(length(x))
      right <- if (is.finite(hi)) cdf((hi-x)/h) else rep(1,length(x))
      mass <- right-left
      if (any(!is.finite(mass) | mass<=0))
        stop("unrepresentable bounded adaptive CDF kernel mass",call.=FALSE)
      values <- sweep(cdf(sweep(delta,2L,h,"/")),2L,left,"-")
      values <- sweep(values,2L,mass,"/")
    } else {
      left <- if (is.finite(lo)) cdf(outer(h,lo-x,function(r,d) d/r)) else 0
      right <- if (is.finite(hi)) cdf(outer(h,hi-x,function(r,d) d/r)) else 1
      mass <- right-left
      if (any(!is.finite(mass) | mass<=0))
        stop("unrepresentable bounded generalized CDF kernel mass",call.=FALSE)
      values <- (cdf(delta/h)-left)/mass
    }
    values
  }
  if (corrected) 2*one(radius)-one(sqrt(2)*radius) else one(radius)
}

.np_udist_nn_empirical_envelope <- function(state,grid,alpha,B,bands) {
  bounded <- isTRUE(state[["bounded.nn",exact=TRUE]])
  if (!is.data.frame(grid) || !identical(names(grid),names(state$x)) || !nrow(grid) ||
      !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])) ||
      (bounded && any(grid[[1L]]<state$bounds[1L] | grid[[1L]]>state$bounds[2L])))
    stop("bounded nearest-neighbour CDF targets must lie in the fitted support",call.=FALSE)
  domain <- state[["normal.domain",exact=TRUE]]
  if (!is.null(domain) && (!identical(bands,"pointwise") ||
      any(grid[[1L]]<domain[1L] | grid[[1L]]>domain[2L])))
    stop("bounded nearest-neighbour CDF normal-SD requires pointwise targets between the 10th and 90th sample percentiles; use xtrim=.1",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"bounded nearest-neighbour CDF draws")
  if (B<2L || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid bounded nearest-neighbour CDF count or confidence level",call.=FALSE)
  x <- state$x[[1L]]
  g <- grid[[1L]]; m <- length(g)
  plan <- list(sorted=x[state$order],order=state$order,grid=g,kernel=state$kernel,
               rank=state$rank,ann=state$ann,bounds=state$bounds,bounded=bounded,
               kernel.order=state[["kernel.order",exact=TRUE]])
  higher.sd <- !is.null(plan$kernel.order) && state$plot.calibration %in% c("symmetric-sd","asymmetric-sd")
  if ((bounded && identical(state$kernel,"beta")) || higher.sd)
    plan$tail.pivot <- median(x)
  ones <- rep.int(1L,state$n)
  gaussian.point <- identical(state$plot.law,"gaussian") && all(bands=="pointwise")
  space <- .np_marginal_nn_workspace(state$n,m,if (gaussian.point) 1L else B)
  mu <- .np_udist_nn_pairs_value(plan,ones,observed=TRUE)
  original <- .np_udist_nn_pairs_value(plan,ones,corrected=FALSE,observed=TRUE)
  directional <- identical(state$plot.calibration,"asymmetric-sd")
  pilot <- if (bounded && !directional && is.null(domain)) .np_udist_nn_pairs_value(plan,ones,scale=1/sqrt(2),observed=TRUE) else mu
  if (directional || higher.sd || (bounded && isTRUE(state$plot.calibration %in% c("symmetric-sd","tail-envelope","normal-sd"))))
    return(.np_udist_bounded_nn_sd(state,plan,mu,original,pilot,space,alpha,B,bands))
  edges <- if (bounded) state$known & g %in% state$bounds else rep(FALSE,m)
  size <- length(unique(g[!edges]))
  sample <- .np_marginal_nn_pairs_sample(plan,B,alpha,mu,edges,space,family.size=size)
  if (!is.null(plan$tail.pivot)) {
    # Raw maxima and variances were formed on signed CDF differences.
    # Restore probability units before combining absolute endpoints.
    upper <- g > plan$tail.pivot
    mu[upper] <- 1+mu[upper]
    pilot[upper] <- 1+pilot[upper]
    original[upper] <- 1+original[upper]
    sample$cuts[,upper] <- 1+sample$cuts[,upper,drop=FALSE]
  }
  count <- findInterval(g,plan$sorted)
  cp <- .np_orthant_count_limits(count,state$n,alpha/2)
  result <- .np_marginal_nn_pairs_limits(mu,pilot,sample$cuts,sample$raw,bands,alpha,cp,edges)
  result <- .np_udist_scalar_empirical_limits(result,count,state$n,alpha,size,edges)
  list(center=mu,original.center=original,se=sample$se,intervals=result,
       resolution=.np_marginal_nn_resolution(B,size,alpha,bands,"CDF"),
       settings=list(construction=if (bounded) "bounded nearest-neighbour CDF pairs and empirical envelope" else
                       "higher-order nearest-neighbour CDF pairs and empirical envelope",
         corrected=TRUE,calibration="pairs-percentile",law="inid",B=B,alpha=alpha,
         draws=if(size)B else 0L,bwtype=state$type,critical=sample$raw,critical.units="CDF",
         structural.endpoints=which(edges),stochastic.family.size=size,
         endpoint.construction="signed pairs percentiles, marginal binomial and uniform empirical CDF reference",
         bandwidth.procedure=list(rule=if (bounded) "fixed fitted support and rank, recomputed physical radii" else
           "fixed fitted rank, recomputed physical radii; signed higher-order CDF"),
         per.process.bytes=space$budget))
}

.np_udist_dkw_limits <- function(count,n,alpha) {
  fn <- count/n
  radius <- sqrt(log(2/alpha)/(2*n))
  cbind(pmax(0,fn-radius),pmin(1,fn+radius))
}

.np_udist_scalar_empirical_limits <- function(intervals,count,n,alpha,size,edges) {
  if (!size) return(intervals)
  keep <- !edges
  limits <- .np_udist_dkw_limits(count[keep],n,alpha)
  for (scope in intersect(names(intervals),c("simultaneous","bonferroni"))) {
    intervals[[scope]][keep,1L,1L] <- pmin(intervals[[scope]][keep,1L,1L],limits[,1L])
    intervals[[scope]][keep,2L,1L] <- pmax(intervals[[scope]][keep,2L,1L],limits[,2L])
  }
  if ("bonferroni" %in% names(intervals)) {
    bf <- .np_orthant_count_limits(count[keep],n,alpha/(2*size))
    intervals$bonferroni[keep,1L,1L] <- pmin(intervals$bonferroni[keep,1L,1L],bf[,1L])
    intervals$bonferroni[keep,2L,1L] <- pmax(intervals$bonferroni[keep,2L,1L],bf[,2L])
  }
  intervals
}

# The smoothing CDF is fixed at either support face. An empirical face still
# belongs to the population inference family and keeps its count-based limits.
.np_udist_bounded_nn_sd <- function(state, plan, mu, original, pilot, space, alpha, B, bands) {
  grid <- plan$grid
  faces <- grid %in% state$bounds
  structural <- state$known & faces
  size <- length(unique(grid[!structural]))
  gaussian <- identical(state$plot.law,"gaussian")
  has.interior <- any(!faces)
  simulate <- has.interior && (!gaussian || any(bands!="pointwise"))
  used <- if (simulate) B else 0L
  se <- numeric(length(grid))
  roots <- matrix(numeric(),length(grid),0L)
  if (has.interior) {
    if (gaussian) {
      factor <- .np_udist_nn_jackknife(plan)
      factor[faces,] <- 0
      se <- sqrt(rowSums(factor^2))
      if (simulate) roots <- .np_bias_process_draws(factor,B,"gaussian",NULL)
    } else {
      draws <- .np_marginal_nn_pairs_draws(plan,B,space)
      se <- apply(draws,1L,sd)
    }
    if (any(!is.finite(se)) || any(se[!faces] <= 0))
      stop("bounded nearest-neighbour CDF has unresolved interior sampling variation", call. = FALSE)
  }
  if (identical(state$plot.calibration,"normal-sd")) {
    if (any(faces) || any(!is.finite(se) | se<=0))
      stop("bounded nearest-neighbour CDF normal-SD requires positive interior variance at every target",call.=FALSE)
    if (!is.null(plan$tail.pivot)) {
      upper <- grid > plan$tail.pivot
      mu[upper] <- 1 + mu[upper]
      original[upper] <- 1 + original[upper]
    }
    return(list(center=mu,original.center=original,se=se,intervals=list(),resolution=NULL,
      settings=list(construction="bounded nearest-neighbour CDF with resampled radii",corrected=TRUE,
        calibration="normal-sd",law=state$plot.law,alpha=alpha,B=B,draws=used,bwtype=state$type,
        stochastic.family.size=size,per.process.bytes=space$budget,
        bandwidth.procedure=list(rule="fixed fitted support and rank, recomputed physical radii"),
        endpoint.construction=if (gaussian) "pointwise normal quantile with complete delete-one SE"
          else "pointwise normal quantile with independent pairs-bootstrap SD")))
  }
  symmetric <- identical(state$plot.calibration, "symmetric-sd")
  directional <- identical(state$plot.calibration,"asymmetric-sd")
  if (symmetric) {
    if (!gaussian && simulate) roots <- draws-mu
    process <- .np_udist_nn_symmetric_limits(mu,pilot,se,faces,alpha,bands,roots,gaussian,size)
    critical <- process$standardized
    raw <- process$raw
  } else {
    # The asymmetric reducer needs a zero maximum for an all-face grid.
    if (!used) draws <- matrix(0, 0L, 1L)
    process <- .np_udist_nn_sd_intervals(draws,mu,pilot,faces,alpha,bands,size,envelope=!directional)
    critical <- process$critical
    raw <- process$raw.critical
  }
  if (!is.null(plan$tail.pivot)) {
    upper <- grid > plan$tail.pivot
    mu[upper] <- 1+mu[upper]
    original[upper] <- 1+original[upper]
    for (scope in names(process$intervals)) {
      limits <- process$intervals[[scope]]
      limits[upper,,] <- 1+limits[upper,,,drop=FALSE]
      process$intervals[[scope]] <- limits
    }
  }
  count <- findInterval(grid, plan$sorted)
  cp <- .np_orthant_count_limits(count, state$n, alpha/2)
  intervals <- .np_udist_scalar_empirical_limits(process$intervals, count, state$n,
                                                  alpha, size, structural)
  at <- which(!structural)
  empirical.faces <- which(faces & !structural)
  for (scope in names(intervals)) {
    limits <- intervals[[scope]]
    limits[at,1L,1L] <- pmin(limits[at,1L,1L], cp[at,1L])
    limits[at,2L,1L] <- pmax(limits[at,2L,1L], cp[at,2L])
    if (!directional && scope != "pointwise" && length(empirical.faces)) {
      i <- empirical.faces
      limits[i,1L,1L] <- pmin(limits[i,1L,1L], mu[i]-raw)
      limits[i,2L,1L] <- pmax(limits[i,2L,1L], mu[i]+raw)
    }
    if (symmetric) {
      half <- pmax(mu-limits[,1L,1L], limits[,2L,1L]-mu)
      limits[,1L,1L] <- mu-half
      limits[,2L,1L] <- mu+half
    }
    intervals[[scope]] <- limits
  }
  list(center=mu, original.center=original, se=se, intervals=intervals,
       resolution=if (used) {
         if (gaussian) .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),"simultaneous")
         else .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),bands)
       },
       settings=list(construction=if (!is.null(plan$kernel.order)) "higher-order nearest-neighbour CDF paired SD and empirical envelope"
         else if (directional) "nearest-neighbour directional CDF and empirical envelope"
         else "bounded nearest-neighbour CDF SD and empirical envelope",
         corrected=TRUE, calibration=state$plot.calibration, law=if (gaussian) "gaussian" else "inid", B=B,
         draws=used, alpha=alpha, bwtype=state$type, stochastic.family.size=size,
         structural.endpoints=which(structural), critical=critical,
         critical.units=if (symmetric) "standard deviations" else "one-sided root scales",
         raw.critical=raw, raw.critical.units=if (!directional) "CDF", per.process.bytes=space$budget,
         endpoint.construction=if (directional) "directional pairs pivots, marginal binomial and uniform empirical CDF reference"
         else if (!is.null(plan$kernel.order)) "raw and standardized paired maxima, marginal binomial and uniform empirical CDF reference"
         else if (gaussian) "delete-one Gaussian process, pilot sensitivity, binomial marginal and uniform empirical CDF reference" else "paired bootstrap SD pivots, pilot sensitivity, binomial marginal and uniform empirical CDF reference",
         bandwidth.procedure=list(rule=if (!is.null(plan$kernel.order)) "fixed fitted rank, recomputed physical radii; signed higher-order CDF" else
           "fixed fitted support and rank, recomputed physical radii")))
}
