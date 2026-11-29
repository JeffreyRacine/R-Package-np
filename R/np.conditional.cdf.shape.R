# Evaluate shape constraints on complete response curves. Population CDFs are
# bounded and nondecreasing in y for each fixed x.
.np_conditional_cdf_shape_plan <- function(ex, ey, control) {
  if (!identical(control$mode,"grid") || !identical(control$apply,"evaluation"))
    stop("corrected proper CDF inference requires projection on the evaluation grid",call.=FALSE)
  request <- list(xeval=ex,yeval=ey,yndim=1L,yncon=1L,ynord=0L,ynuno=0L)
  plan <- .np_condist_prepare_proper_plan(request,control)
  if (!isTRUE(plan$supported))
    stop(paste("corrected proper CDF requires a common ordered Y grid at each X:",plan$reason),call.=FALSE)
  plan
}

.np_conditional_cdf_shape_draws <- function(center, roots, plan, probs) {
  project <- function(v)
    .np_condist_project_bounded_isotonic(v,plan$weights,tol=plan$proper.control$tol)
  mu <- project(center)
  draws <- roots+center
  for (j in seq_len(ncol(draws))) {
    v <- draws[,j]
    if (v[1L]>=0 && v[length(v)]<=1 && !is.unsorted(v)) next
    draws[,j] <- project(v)
  }
  if (!is.null(plan$response.bounds)) {
    # Every continuous CDF and every resampled curve has these known values.
    face <- match(plan$y.grid, plan$response.bounds, nomatch=0L)
    at <- which(face > 0L)
    mu[at] <- face[at] - 1L
    draws[at, ] <- face[at] - 1L
  }
  cuts <- vapply(seq_along(mu),function(i)
    quantile(draws[i,],probs,type=1L,names=FALSE),numeric(4L))
  list(center=mu,se=apply(draws,1L,sd),cuts=cuts,maximum=apply(abs(draws-mu),2L,max))
}

.np_conditional_cdf_shape_bounds <- function(ans, plan, mu, se, cuts, maximum,
                                             reference = "sharp-score") {
  radius <- quantile(maximum,1-ans$alpha,type=1L,names=FALSE)
  companions <- list(pointwise=t(cuts[2:3,,drop=FALSE]),
                     simultaneous=cbind(mu-radius,mu+radius),
                     bonferroni=t(cuts[c(1L,4L),,drop=FALSE]))
  fixed <- if (is.null(plan$response.bounds)) integer(0) else
    which(ans$grid$y %in% plan$response.bounds)
  if (length(fixed) == length(mu)) ans$resolution.limited <- FALSE
  previous <- NULL
  for (scope in names(companions)) {
    raw <- ans$bands[[scope]]
    lower <- pmax(0,pmin(raw[,1L],companions[[scope]][,1L],mu))
    upper <- pmin(1,pmax(raw[,2L],companions[[scope]][,2L],mu))

    # Intersect each scope with the same known boundary values.
    current <- .np_conditional_cdf_shape_nest(lower,upper,previous,plan$slices)
    if (length(fixed)) current[fixed,] <- mu[fixed]
    ans$bands[[scope]] <- previous <- current
  }
  ans$center <- mu; ans$se <- se
  ans$critical <- radius
  ans$critical.units <- "projected CDF maximum before the endpoint hull"
  ans$endpoint.construction <- paste0("bounded isotonic pairs replicates and ", reference,
    " hull; monotone intersection of simultaneous and Bonferroni limits")
  ans$projection.applied <- TRUE
  ans
}


# Intersect the joint set with CDF ordering and enclose the preceding scope.
.np_conditional_cdf_shape_nest <- function(lower, upper, previous, slices) {
  if (!is.null(previous)) for (i in slices) {
    lower[i] <- pmin(cummax(lower[i]),rev(cummin(rev(previous[i,1L]))))
    upper[i] <- pmax(rev(cummin(rev(upper[i]))),cummax(previous[i,2L]))
  }
  if (any(lower>upper)) stop("empty conditional CDF shape envelope",call.=FALSE)
  cbind(lower=lower,upper=upper)
}

.np_conditional_cdf_shape_local <- function(ans, local, slices) {
  previous <- NULL
  for (scope in names(ans$bands)) {
    band <- ans$bands[[scope]]
    lower <- pmax(0,pmin(band[,1L],local[,1L]))
    upper <- pmin(1,pmax(band[,2L],local[,2L]))
    ans$bands[[scope]] <- previous <- .np_conditional_cdf_shape_nest(lower,upper,previous,slices)
  }
  ans$endpoint.construction <- paste(ans$endpoint.construction,
                                     "with a tie-inclusive local conditional probability reference")
  ans
}

# Preserve the pointwise event at each coordinate and intersect joint confidence
# sets with the ordering of a CDF within each conditioning slice.
.np_conditional_cdf_shape_raw_sd <- function(ans, plan) {
  ans$center <- .np_condist_project_values_with_plan(ans$center, plan)
  ans$original <- .np_condist_project_values_with_plan(ans$original, plan)
  previous <- NULL
  for (scope in c("pointwise", "simultaneous", "bonferroni")) {
    raw <- ans$bands[[scope]]
    lower <- pmax(0, pmin(raw[, 1L], ans$center))
    upper <- pmin(1, pmax(raw[, 2L], ans$center))
    previous <- .np_conditional_cdf_shape_nest(lower, upper, previous, plan$slices)
    ans$bands[[scope]] <- previous
  }
  ans$endpoint.construction <- paste(ans$endpoint.construction,
    "with raw pairs SD and CDF shape constraints on the limits")
  ans$projection.applied <- TRUE
  ans$proper.status <- "center projected; confidence limits constrained using raw pairs SD"
  ans
}
