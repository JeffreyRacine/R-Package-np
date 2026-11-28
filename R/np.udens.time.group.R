# Scalar fixed density uses the same contiguous group and block-process machinery
# as the CDF. The auxiliary here is a pilot density in physical units.
.np_udens_time_group_prepare <- function(bws,x,center,law,calibration,band,blocklen,automatic) {
  if (is.data.frame(x) && ncol(x)==2L && identical(bws$type,"fixed")) {
    if (nrow(x)<16L) stop("joint density block bands need eight groups with two or more rows",call.=FALSE)
    if (!all(vapply(x,is.numeric,logical(1))) && (is.null(blocklen) || isTRUE(automatic)))
      stop("mixed joint density block envelopes require an explicit block length",call.=FALSE)
    state <- .np_udens_profile_prepare(bws,x,center,"bootstrap",law,calibration,band)
    request <- .np_udens_block_request(x,law,blocklen)
    request$length <- request$blocklen
    state$time.group.density <- state$time.joint.density <- TRUE
    state$bounded.reference <- TRUE
    state$plot.block.selection <- request
    state$plot.block.automatic <- isTRUE(automatic) || isTRUE(request$automatic)
    return(state)
  }
  beta <- identical(bws$ckertype,"beta")
  if (isTRUE(bws$type %in% c("adaptive_nn","generalized_nn"))) {
    ann <- identical(bws$type,"adaptive_nn")
    normal <- identical(band,"pmzsd") && (is.null(calibration) || identical(calibration,"default")) &&
      isTRUE(bws$ckerorder==2L) &&
      ((ann && identical(bws$ckerbound,"none") && bws$ckertype %in% c("gaussian","epanechnikov","uniform")) ||
       (identical(bws$ckertype,"uniform") && identical(bws$ckerbound,"fixed") &&
        all(is.finite(c(bws$ckerlb,bws$ckerub)))))
    beta.range <- beta && identical(bws$ckerbound,"range")
    bounded <- !beta && bws$ckerbound %in% c("fixed","range") &&
      any(is.finite(c(bws$ckerlb,bws$ckerub)))
    radial.gnn <- !ann && !beta && identical(bws$ckerbound,"none")
    signed <- bws$ckertype %in% c("gaussian","epanechnikov") && identical(bws$ckerbound,"none") &&
      bws$ckerorder %in% c(4L,6L,8L)
    if (!identical(center,"bias-corrected") || !(ann || beta || bounded || radial.gnn) || !inherits(bws,"bandwidth") ||
        (!normal && (!isTRUE(calibration %in% c("pairs-percentile","symmetric-sd","asymmetric-sd")) ||
                     identical(band,"pmzsd"))) || (!signed && !isTRUE(bws$ckerorder==2L)) ||
        !isTRUE(bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta")) ||
        (!bounded && !beta.range && !identical(bws$ckerbound,if(beta)"fixed" else "none")) ||
        !is.data.frame(x) || ncol(x)!=1L || nrow(x)<16L ||
        !is.numeric(x[[1L]]) || any(!is.finite(x[[1L]])) || anyDuplicated(x[[1L]]))
      stop("ordered nearest-neighbour density requires untied scalar data, qualified second-order radial or beta nearest-neighbour smoothing, and ordered pairs percentile or SD intervals",call.=FALSE)
    geometry <- .np_udens_nn_density_geometry(bws,x,ann,beta)
    if (bounded) {
      limits <- c(bws$ckerlb,bws$ckerub)
      if (length(limits)!=2L || anyNA(limits) || limits[1L]>=limits[2L] ||
          any(x[[1L]]<limits[1L] | x[[1L]]>limits[2L]))
        stop("invalid fitted support for ordered nearest-neighbour density",call.=FALSE)
      geometry$bounds <- limits
      geometry$bounded.reference <- TRUE
      geometry$empirical.bounds <- identical(bws$ckerbound,"range")
    }
    if (beta.range) {
      geometry$bounded.reference <- TRUE
      geometry$empirical.bounds <- TRUE
    }
    request <- .np_udens_block_request(x,law,blocklen)
    request$length <- request$blocklen
    if (radial.gnn || signed) {
      state <- c(geometry,list(x=x, n=nrow(x), kernel=bws$ckertype, ann=ann, two.scale=FALSE,
        nn.density=TRUE, ordered.radial=TRUE, plot.control.version=3L, plot.calibration=calibration,
        plot.law=law, plot.block.selection=request,
        plot.block.automatic=isTRUE(automatic) || isTRUE(request$automatic)))
      if (signed) state$kernel.order <- bws$ckerorder
      return(state)
    }
    return(c(geometry,if (normal) list(block.point=TRUE),list(x=x,n=nrow(x),kernel=bws$ckertype,ann=ann,
      time.group.density=TRUE,time.group.nn=TRUE,plot.control.version=3L,
      plot.calibration=calibration,plot.law=law,plot.block.selection=request,
      plot.block.automatic=isTRUE(automatic) || isTRUE(request$automatic))))
  }
  if (!identical(center,"bias-corrected") || !isTRUE(calibration %in% c("pairs-percentile","symmetric-sd","asymmetric-sd")) ||
      identical(band,"pmzsd") || !inherits(bws,"bandwidth") || !identical(bws$type,"fixed") ||
      !isTRUE(bws$ckerorder==2L) || !bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta") ||
      !bws$ckerbound %in% (if(beta)c("fixed","range")else c("none","fixed","range")) || !is.data.frame(x) || ncol(x)!=1L ||
      nrow(x)<16L || !is.numeric(x[[1L]]) || any(!is.finite(x[[1L]])))
    stop("density time-group reference requires a corrected scalar fixed-bandwidth second-order density and explicit fixed or geometric pairs percentiles or paired SD intervals",call.=FALSE)
  h <- .np_physical_bandwidth(bws)
  if(length(h)!=1L || !is.finite(h) || h<=0)
    stop("invalid time-group density bandwidth",call.=FALSE)
  limits <- if(!identical(bws$ckerbound,"none")) c(bws$ckerlb,bws$ckerub)
  if (length(limits) && (length(limits)!=2L || anyNA(limits) || limits[1L]>=limits[2L] ||
      any(x[[1L]]<limits[1L] | x[[1L]]>limits[2L])))
    stop("invalid fitted support for the ordered density",call.=FALSE)
  if(beta && (length(limits)!=2L || any(!is.finite(limits)) || !is.finite(diff(limits)) ||
              diff(limits)<=0 || any(x[[1L]]<=limits[1L] | x[[1L]]>=limits[2L])))
    stop("time-group beta density requires a finite fitted interval and interior observations",call.=FALSE)
  if (identical(bws$ckertype,"gaussian") && npLogicalOption("np.largeh",TRUE) &&
      diff(range(x[[1L]]))<=h*sqrt(-2*log1p(-npLargehRelTol())))
    stop("near-constant Gaussian time-group density needs a matching fitted contribution",call.=FALSE)
  request <- .np_udens_block_request(x,law,blocklen)
  request$length <- request$blocklen
  make <- function(scale) .np_retained_uniform_constructor(kbandwidth.numeric,
    bw=h*scale,bwscaling=FALSE,bwtype="fixed",ckertype=bws$ckertype,ckerorder=2L,
    ckerbound=bws$ckerbound,ckerlb=bws$ckerlb,ckerub=bws$ckerub,nobs=nrow(x),xdati=untangle(x),xnames=names(x))
  list(x=x,n=nrow(x),bounds=limits,bounded.reference=length(limits)>0L && !(beta && identical(bws$ckerbound,"fixed")),
       empirical.bounds=identical(bws$ckerbound,"range"),kernels=lapply(c(1,1/sqrt(2),.5),make),
       time.group.density=TRUE,plot.control.version=3L,plot.calibration=calibration,
       plot.law=law,plot.block.selection=request,plot.block.automatic=isTRUE(automatic) || isTRUE(request$automatic))
}

.np_udens_time_group_rows <- function(state,grid) {
  rows <- if (isTRUE(state[["time.joint.density",exact=TRUE]])) {
    op <- rep("normal",ncol(grid))
    function(k) .np_udens_profile_donor(state$kernels[[k]],state$x,grid,op)
  } else function(k) .np_plot_density_matrix(state$kernels[[k]],state$x,grid,"normal")
  original <- rows(1L)
  mid <- rows(2L)
  main <- 2*mid-original
  pilot <- 2*rows(3L)-mid
  center <- rowMeans(main)
  if(any(!is.finite(c(center,pilot))))stop("nonfinite density time-group contribution",call.=FALSE)
  list(center=center,original.center=rowMeans(original),factor=(main-center)/state$n,pilot=pilot)
}


# The count in a physical neighbourhood supplies an independent local density
# reference. Preserve time order in both estimates of its sampling variability.
.np_udens_ordered_spacing <- function(x,target,bounds,groups,index,span,alpha,empirical=FALSE) {
  n <- length(x)
  k <- max(3L,ceiling(sqrt(n)))
  d <- abs(x-target)
  radius <- sort(d,partial=k)[k]
  volume <- if(length(bounds))
    min(bounds[2L],target+radius)-max(bounds[1L],target-radius) else 2*radius
  if(!is.finite(volume) || volume<=0)
    stop("density ordered-pairs reference has unresolved local spacing",call.=FALSE)
  member <- d<=radius
  prob <- mean(member)
  cs <- c(0,cumsum(as.double(member)))
  windows <- (cs[index+span]-cs[index])/span
  by.group <- vapply(groups,function(i)mean(member[i]),0.)
  half <- max(quantile(abs(windows-prob),1-alpha,type=1L,names=FALSE)*sqrt(span/(n-span)),
              qt(1-alpha/2,length(groups)-1L)*sd(by.group)/sqrt(length(groups)))
  face <- length(bounds)==2L && xor(is.finite(bounds[1L]),is.finite(bounds[2L])) &&
    (target-radius<=bounds[1L] || target+radius>=bounds[2L])
  lower.volume <- if(empirical)2*radius else volume
  c(if(face || target<=min(x) || target>=max(x))0 else max(0,prob-half)/lower.volume,
    min(1,prob+half)/volume)
}

# Compute bands using the same local density and neighbour count under both
# block laws. Estimate local mass uncertainty in the original time order.
.np_udens_ordered_gnn_inference <- function(state, plan, mu, observed, pilot,
                                            alternative, workspace, alpha, B, bands) {
  n <- state$n
  grid <- plan$grid
  size <- length(unique(grid))
  groups <- split(seq_len(n), cut(seq_len(n), breaks=8L, labels=FALSE))
  span <- floor(n^(2/3))
  index <- seq_len(n-span+1L)
  reference <- function(level) {
    limits <- t(vapply(grid, function(t)
      .np_udens_ordered_spacing(state$x[[1L]], t, NULL, groups, index, span, level),
      numeric(2L)))
    cbind(pmin(limits[,1L], alternative), pmax(limits[,2L], alternative))
  }
  local <- reference(alpha)
  gap <- abs(mu-pilot)
  choice <- state$plot.block.selection
  law <- state$plot.law
  calibration <- state$plot.calibration
  draw <- .np_block_counts_drawer(n, B, choice$length, law)
  percentile <- identical(calibration, "pairs-percentile")
  if (percentile) {
    sample <- .np_marginal_nn_pairs_sample(plan, B, alpha, mu, rep(FALSE,length(mu)),
      workspace, standardized=TRUE, family.size=size, block.draw=draw)
    half <- pmax(sample$raw, sample$standardized*sample$se)
    limits <- .np_marginal_nn_pairs_limits(mu, mu, sample$cuts, half, bands, alpha, score=local)
    limits <- lapply(limits, function(v) {
      v[,1L,1L] <- v[,1L,1L]-gap
      v[,2L,1L] <- v[,2L,1L]+gap
      v
    })
    resolution <- .np_marginal_nn_resolution(B, size, alpha, bands, "density")
  } else {
    draws <- .np_marginal_nn_pairs_draws(plan, B, workspace, block.draw=draw)
    sample <- .np_udens_nn_sd_limits(draws, mu, pilot, local, alpha, bands,
      asymmetric=identical(calibration,"asymmetric-sd"), size=size)
    limits <- sample$widths
    resolution <- .np_band_resolution(B, rep("density",size), alpha, rep(TRUE,size), bands)
    resolution$calibration <- calibration
  }
  if ("bonferroni" %in% bands) {
    adjusted <- reference(alpha/size)
    limits$bonferroni[,1L,1L] <- pmin(limits$bonferroni[,1L,1L], adjusted[,1L]-gap)
    limits$bonferroni[,2L,1L] <- pmax(limits$bonferroni[,2L,1L], adjusted[,2L]+gap)
  }
  if (identical(calibration,"symmetric-sd")) {
    limits <- lapply(limits, function(v) {
      half <- pmax(mu-v[,1L,1L], v[,2L,1L]-mu)
      v[,1L,1L] <- mu-half
      v[,2L,1L] <- mu+half
      v
    })
  }
  .np_band_resolution_warn(resolution)
  list(center=mu, original.center=observed, se=sample$se, bands=limits,
       resolution=resolution, settings=list(
         construction=paste(state$kernel,if (plan$ann) "adaptive-NN" else "generalized-NN","density with ordered pairs"),
         correction=if (!is.null(plan[["kernel.order",exact=TRUE]])) {
           if (plan$kernel.order==8L) "signed two-scale eighth-order density" else "next even-order density at fitted radii"
         } else switch(state$kernel, gaussian="Gaussian local log-quadratic density",
           epanechnikov="Epanechnikov local log-linear density",
           uniform="fourth-order uniform equivalent density"),
         calibration=calibration, law=law, block.selection=choice,
         alpha=alpha, B=B, draws=B, critical=sample$raw, critical.units="density",
         standardized.critical=sample$standardized, family="requested finite univariate density grid",
         endpoint.construction="ordered pairs, pilot displacement and time-ordered local mass",
         bandwidth.procedure=list(rule="fitted neighbour count, physical radii recomputed within each block sample")))
}
