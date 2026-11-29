# Two continuous density coordinates may share a single fitted factor bandwidth.
.np_udens_nn_factor_profile <- function(bws, x, calibration = NULL) {
  if (ncol(x) != 3L || !isTRUE(bws$ckerorder == 2L) ||
      sum(vapply(x, is.numeric, logical(1))) != 2L ||
      sum(vapply(x, is.factor, logical(1))) != 1L)
    return(FALSE)
  if (identical(bws$ckertype, "beta"))
    return(isTRUE(calibration %in% c("pairs-percentile", "symmetric-sd", "asymmetric-sd")) &&
           bws$ckerbound %in% c("fixed", "range"))
  identical(bws$ckerbound, "none") && bws$ckertype %in% c("gaussian", "epanechnikov", "uniform")
}

.np_udens_joint_nn_prepare <- function(bws,x,center,method,law,calibration,band,blocklen=NULL,automatic=FALSE) {
  if (!inherits(bws,"bandwidth") || !bws$type %in% c("adaptive_nn","generalized_nn") ||
      !identical(center,"bias-corrected") || !identical(method,"bootstrap") ||
      !isTRUE(law %in% c("inid","fixed","geom")) || !isTRUE(calibration %in% c("pairs-percentile","symmetric-sd","asymmetric-sd")) ||
      !band %in% c("pointwise","simultaneous","bonferroni","all"))
    stop("joint nearest-pairs density requires corrected pairs percentile or paired SD bands with fitted nearest-neighbour bandwidths",call.=FALSE)
  mixed <- any(vapply(x,is.factor,logical(1)))
  if (mixed && !identical(law,"inid"))
    stop("mixed nearest-neighbour densities require independent pairs",call.=FALSE)
  .np_udens_joint_nn_state(bws,x,law,calibration,mixed,blocklen,automatic)
}

.np_udens_joint_nn_state <- function(bws,x,law,calibration,mixed,blocklen=NULL,automatic=FALSE) {
  if (ncol(x)==3L && (!mixed || !isTRUE(law %in% c("inid","gaussian")) ||
      (identical(law,"gaussian") && !identical(calibration,"symmetric-sd"))))
    stop("three-variable mixed nearest-neighbour densities require independent pairs or symmetric Gaussian inference",call.=FALSE)
  state <- if (mixed) .np_udist_mixed_nn_prepare(bws,x,calibration,density=TRUE)
           else .np_udist_joint_nn_prepare(bws,x,calibration,measure="density")
  # Allow a sample-selected query and correlated marginal radii. The product
  # needs fourth marginal inverse-radius moments, eighth at a beta support face.
  minimum <- if (identical(state$kernel,"beta")) 9L else 5L
  if (any(state$rank-as.integer(state$ann)<=minimum))
    stop("joint nearest-pairs density requires each fitted neighbour count above ",minimum,call.=FALSE)
  state$joint.nn.cdf <- NULL
  state$joint.nn.density <- TRUE
  state$nn.density <- TRUE
  state$plot.control.version <- 3L
  state$numeric.col <- state$numeric.coordinate
  if (mixed) {
    state$plot.law <- law
    state$cat.col <- which(!state$numeric.col)
    state$groups <- split(seq_len(state$n),x[[state$cat.col]])
    if (any(lengths(state$groups)<8L))
      stop("mixed density spacing requires at least eight observations in each category",call.=FALSE)
    state$scales <- if (sum(state$numeric.col)==1L)
      lapply(state$groups,function(ids) IQR(x[[which(state$numeric.col)]][ids]))
    else lapply(state$groups,function(ids) vapply(x[state$numeric.col],function(v) IQR(v[ids]),0))
    if (any(!is.finite(unlist(state$scales)) | unlist(state$scales)<=0))
      stop("undefined within-category scale for mixed density spacing",call.=FALSE)
    state$half.line <- FALSE
    state$empirical.bounds <- identical(bws$ckerbound, "range")
    return(state)
  }
  state$groups <- list(seq_len(state$n))
  scale <- vapply(x,IQR,0)
  if (any(!is.finite(scale) | scale<=0))
    stop("undefined coordinate scale for the local joint density reference",call.=FALSE)
  state$scales <- list(scale)
  state$plot.law <- law
  if (law %in% c("fixed","geom")) {
    if (state$n < 16L)
      stop("joint density block bands require at least sixteen ordered observations", call. = FALSE)
    request <- .np_udens_block_request(x, law, blocklen)
    request$length <- request$blocklen
    state$plot.block.selection <- request
    state$plot.block.automatic <- isTRUE(automatic) || isTRUE(request$automatic)
  }
  state$half.line <- xor(is.finite(state$lower),is.finite(state$upper))
  state$empirical.bounds <- identical(bws$ckerbound,"range")
  state
}

.np_udens_joint_nn_rows <- function(axis,x,delta,h) {
  if (!identical(axis$kernel, "beta"))
    return(.np_udens_radial_nn_weights(axis, x, delta, h))

  # Evaluate all donor densities in physical units. A balloon radius belongs
  # to a target (matrix row); an adaptive radius belongs to a donor (column).
  span <- diff(axis$bounds)
  precision <- (span/h)^2
  if (any(!is.finite(precision) | precision <= 0))
    stop("beta density concentration is not representable", call. = FALSE)
  left <- (axis$grid - axis$bounds[1L])/span
  right <- (axis$bounds[2L] - axis$grid)/span
  donor <- (x - axis$bounds[1L])/span
  if (axis$ann) {
    a <- outer(left, precision)
    b <- outer(right, precision)
  } else {
    a <- left*precision
    b <- right*precision
  }
  matrix(dbeta(rep(donor, each = length(left)), 1+a, 1+b),
         nrow = length(left), ncol = length(donor))/span
}

.np_udens_joint_nn_inference <- function(state,grid,alpha,B,bands) {
  B <- .np_plot_gaussian_integer(B,"joint NN density draws")
  if (B<2L || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid joint density confidence level or bootstrap count",call.=FALSE)
  if (identical(state$plot.law, "gaussian"))
    return(.np_udens_joint_nn_gaussian(state, grid, alpha, B, bands))
  n <- state$n; m <- nrow(grid); size <- nrow(unique(grid))
  tile <- min(25L,m)
  if (tile<1L) stop("joint density requires a nonempty evaluation grid",call.=FALSE)
  work <- .np_marginal_nn_workspace(n,tile,B)
  if (ncol(state$x)==3L) work$budget <- work$budget + 8*(4*as.double(n)*tile + 4*as.double(n))
  if (work$budget+8*(40*as.double(m)+12*as.double(B))>256*1024^2)
    stop("joint nearest-neighbour density exceeds its per-process workspace",call.=FALSE)
  percentile <- identical(state$plot.calibration,"pairs-percentile")
  directional <- identical(state$plot.calibration,"asymmetric-sd")
  joint <- any(bands!="pointwise")
  ordered <- !identical(state$plot.law, "inid")
  time <- NULL
  if (ordered) {
    span <- as.integer(floor(n^(2/3)))
    time <- list(groups=split(seq_len(n),cut(seq_len(n),breaks=8L,labels=FALSE)),
                 span=span,index=seq_len(n-span+1L))
  }
  point.ref <- .np_udens_profile_window(state,grid,alpha,time)
  global.ref <- if (!ordered && !percentile && joint) .np_udens_profile_window(state,grid,alpha/size) else point.ref
  mixed <- isTRUE(state[["mixed.nn.density",exact=TRUE]])
  make.plan <- if (mixed) .np_udist_mixed_nn_plan else .np_udist_joint_nn_plan
  evaluate <- if (mixed && ncol(state$x)==2L) .np_udist_mixed_nn_value else .np_udist_joint_nn_value
  exterior <- Reduce(`|`,Map(function(g,x) g<=min(x) | g>=max(x),grid[state$numeric.col],state$x[state$numeric.col]))
  point.ref[exterior,1L] <- global.ref[exterior,1L] <- 0
  original <- mu <- pilot <- se <- numeric(m)
  cuts <- matrix(0,m,if (percentile) 4L else 2L)
  scales <- if (!percentile) matrix(0,m,2L)
  maxima <- numeric(B)
  q <- function(v,p) quantile(v,p,type=1L,names=FALSE)
  probs <- c(alpha/(2*size),alpha/2,1-alpha/2,1-alpha/(2*size))
  start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  length.block <- if (ordered) state$plot.block.selection$length else 1L
  .np_bias_replay_check(state$plot.law,length.block,m>tile,retained=FALSE,seed=start)
  end <- NULL
  ones <- rep.int(1L,n); probability <- rep.int(1/n,n)
  counts <- if (ordered) .np_block_counts_drawer(n,B,length.block,state$plot.law)
            else function(first,last) rmultinom(last-first+1L,n,probability)
  raw.max <- if (ordered && !percentile && joint) numeric(B)
  for (i in seq.int(1L,m,by=tile)) {
    at <- seq.int(i,min(m,i+tile-1L))
    plan <- make.plan(state,grid[at,,drop=FALSE])
    original[at] <- evaluate(plan,ones,corrected=FALSE)
    mu[at] <- evaluate(plan,ones)
    pilot[at] <- evaluate(plan,ones,scale=1/sqrt(2))
    draw <- .np_udist_joint_nn_check_draw(state,plan,counts)
    stream <- .np_bias_stream(start,.np_marginal_nn_pairs_draws(plan,B,work,block.draw=draw,n=n)-mu[at])
    if (!is.null(end) && !identical(end,stream$end)) stop("joint density tile count streams diverged",call.=FALSE)
    end <- stream$end; root <- stream$value
    if (any(!is.finite(c(original[at],mu[at],pilot[at],root))))
      stop("nonfinite bivariate nearest-neighbour density process",call.=FALSE)
    if (percentile) {
      se[at] <- apply(root,1L,sd)
      cuts[at,] <- t(vapply(seq_along(at),function(j) q(root[j,],probs),numeric(4L)))
      if (joint) maxima <- pmax(maxima,apply(abs(root),2L,max))
    } else {
      stat <- .np_plot_ordered_pairs_sd(root,alpha,size,directional,joint,"joint NN density")
      se[at] <- stat$se
      cuts[at,] <- stat$cuts
      scales[at,] <- stat$scales
      if (joint) {
        maxima <- pmax(maxima,stat$maximum)
        if (ordered) raw.max <- pmax(raw.max, apply(abs(root),2L,max))
      }
    }
  }
  assign(".Random.seed",end,envir=.GlobalEnv)
  critical <- if (joint) q(maxima,1-alpha) else NA_real_
  if (percentile) {
    point <- cbind(pmin(mu,pmin(mu,pilot)+cuts[,2L]),pmax(mu,pmax(mu,pilot)+cuts[,3L]))
    if (joint) {
      sim <- cbind(pmin(point[,1L],pmin(mu,pilot)-critical),pmax(point[,2L],pmax(mu,pilot)+critical))
      bon <- cbind(pmin(sim[,1L],mu+cuts[,1L]),pmax(sim[,2L],mu+cuts[,4L]))
    }
  } else {
    gap <- abs(mu-pilot)
    bound <- function(cut) cbind(mu-gap-cut*scales[,1L],mu+gap+cut*scales[,2L])
    point <- bound(cuts[,1L])
    if (joint) {
      sim <- bound(critical)
      if (ordered) {
        raw <- q(raw.max,1-alpha)
        sim <- cbind(pmin(sim[,1L],mu-gap-raw),pmax(sim[,2L],mu+gap+raw))
      }
      sim <- cbind(pmin(point[,1L],sim[,1L]),pmax(point[,2L],sim[,2L]))
      bon <- bound(cuts[,2L])
      bon <- cbind(pmin(sim[,1L],bon[,1L]),pmax(sim[,2L],bon[,2L]))
    }
  }
  enclose <- function(v,ref) {
    lo <- pmin(v[,1L],ref[,1L]); hi <- pmax(v[,2L],ref[,2L])
    if (!percentile && !directional) {half <- pmax(mu-lo,hi-mu); lo <- mu-half; hi <- mu+half}
    array(c(lo,hi),c(m,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha)))
  }
  values <- list(pointwise=enclose(point,point.ref))
  if (joint) {
    values$simultaneous <- enclose(sim,global.ref)
    values$bonferroni <- enclose(bon,global.ref)
  }
  resolution <- if (percentile) .np_marginal_nn_resolution(B,size,alpha,bands,"density")
                else .np_band_resolution(B,rep("density",size),alpha,rep(TRUE,size),bands)
  result <- list(center=mu,original.center=original,se=se,bands=values[bands],intervals=values[bands],resolution=resolution,
       settings=list(construction="bivariate nearest-neighbour density with local probability per volume",
         corrected=TRUE,law=state$plot.law,calibration=state$plot.calibration,B=B,draws=B,alpha=alpha,
         critical=critical,critical.units=if (percentile) "density" else "standardized paired deviations",
         stochastic.family.size=size,endpoint.construction="joint pairs with pilot displacement and local rectangular probability per volume"))
  if (mixed) {
    result$settings$construction <- "joint density per continuous unit and categorical level"
    result$settings$endpoint.construction <- "iid pairs with pilot displacement and within-category local probability per volume"
  }
  if (ordered) {
    result$settings$block.selection <- state$plot.block.selection
    result$settings$endpoint.construction <- "physical pairs bands with pilot displacement and local time-block probability per volume"
    if (!is.null(raw.max)) result$settings$raw.critical <- q(raw.max,1-alpha)
  }
  result
}

# Each deletion uses the same observation on the continuous and categorical axes.
.np_udens_joint_nn_gaussian <- function(state, grid, alpha, B, bands) {
  n <- state$n
  m <- nrow(grid)
  family <- nrow(unique(grid))
  if (!m) stop("joint nearest-neighbour density requires a nonempty evaluation grid", call.=FALSE)
  joint <- any(bands != "pointwise")
  tile <- max(1L, min(32L, m, floor(16*1024^2/(8*40*n))))
  wave <- if (joint) min(B, max(32L, 32L*floor(8*1024^2/(8*32*m)))) else 0L
  bytes <- 8*(if (joint) 3*as.double(n)*m else 0) +
    8*(40*as.double(n)*tile + 6*as.double(m)*wave + 64*as.double(n) + 40*as.double(m) + if (joint) 8*as.double(B) else 0)
  if (ncol(state$x)==3L) bytes <- bytes+8*(3*as.double(n)*tile+4*as.double(n))
  if (!is.finite(bytes) || bytes > 256*1024^2)
    stop("joint nearest-neighbour Gaussian density exceeds 256 MiB per process", call.=FALSE)
  original <- center <- pilot <- se <- numeric(m)
  factor <- if (joint) matrix(0, m, n)
  unit <- rep.int(1L, n)
  mixed <- isTRUE(state[["mixed.nn.density", exact=TRUE]])
  make.plan <- if (mixed) .np_udist_mixed_nn_plan else .np_udist_joint_nn_plan
  one.continuous <- mixed && ncol(state$x)==2L
  evaluate <- if (one.continuous) .np_udist_mixed_nn_value else .np_udist_joint_nn_value
  covariance <- if (one.continuous) .np_udist_mixed_nn_jackknife else .np_udist_joint_nn_jackknife
  for (start in seq.int(1L, m, by=tile)) {
    i <- seq.int(start, min(start+tile-1L, m))
    plan <- make.plan(state, grid[i,,drop=FALSE])
    original[i] <- evaluate(plan, unit, corrected=FALSE)
    center[i] <- evaluate(plan, unit)
    pilot[i] <- evaluate(plan, unit, scale=1/sqrt(2))
    block <- covariance(plan)
    se[i] <- sqrt(rowSums(block^2))
    if (joint) factor[i,] <- block
  }
  if (any(!is.finite(c(original,center,pilot,se))))
    stop("nonfinite joint nearest-neighbour Gaussian density", call.=FALSE)
  outside <- rep(FALSE, m)
  for (coordinate in which(state$numeric.col)) {
    sample.range <- range(state$x[[coordinate]])
    outside <- outside | grid[[coordinate]] <= sample.range[1L] | grid[[coordinate]] >= sample.range[2L]
  }
  width <- function(cut, reference) {
    reference[outside,1L] <- 0
    pmax(abs(center-pilot) + cut*se, center-reference[,1L], reference[,2L]-center)
  }
  interval <- function(w)
    array(c(center-w,center+w), c(m,2L,1L), dimnames=list(NULL,c("lower","upper"),as.character(alpha)))
  point <- width(qnorm(1-alpha/2), .np_udens_profile_window(state,grid,alpha))
  values <- list(pointwise=interval(point))
  critical <- 0
  if (joint) {
    critical <- .np_udist_joint_nn_gaussian_maximum(factor,se,B,wave,alpha)[["standardized"]]
    simultaneous <- pmax(point,width(critical,.np_udens_profile_window(state,grid,alpha/family)))
    values$simultaneous <- interval(simultaneous)
    values$bonferroni <- interval(pmax(simultaneous,abs(center-pilot)+qnorm(1-alpha/(2*family))*se))
  }
  resolution <- if (joint)
    .np_band_resolution(B,rep("density",family),alpha,rep(TRUE,family),"simultaneous")
  list(center=center,original.center=original,se=se,bands=values[bands],intervals=values[bands],
       resolution=resolution,settings=list(construction=if (mixed) "joint density per continuous unit and categorical level" else "bivariate density per unit area",
         corrected=TRUE,law="gaussian",calibration="symmetric-sd",B=B,draws=if (joint) B else 0L,
         alpha=alpha,critical=critical,critical.units="standardized Gaussian deviations",
         stochastic.family.size=family,endpoint.construction=if (mixed) "Gaussian delete-one process with pilot displacement and within-category local probability per volume"
         else "Gaussian delete-one process with pilot displacement and local probability per unit area"))
}
