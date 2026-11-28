# Ordered pairs are drawn once per replicate. Tiles replay the same draws to
# accumulate the maximum over every returned coordinate within the memory cap.
.np_conditional_nn_time_sd <- function(plan, grid, h, B, alpha, band, selection,
                                        donor, layer, family, asymmetric, boundary.bytes=0, percentile=FALSE) {
  scaled.maximum <- identical(plan$kernel,"beta") &&
    (!plan$cdf || identical(plan$conditioning.kernel,"beta"))
  n <- length(plan$x)
  m <- nrow(grid)
  size <- nrow(unique(grid))
  generalized <- identical(family, "generalized-pairs")
  joint <- band != "pointwise"
  limit <- 256 * 1024^2
  base <- boundary.bytes + 8 * (40*as.double(m) + 24*as.double(n) + 12*as.double(B))
  wave <- min(B, 128L, floor((limit-base)/(8*8*as.double(n))))
  per <- 8 * (40*as.double(n) + 8*as.double(B) + 8*wave)
  tile <- floor(min(128L, (limit-base-8*4*as.double(n)*wave)/per))
  if (!is.finite(tile) || tile < 1L || wave < 1L)
    stop("conditional time-block nearest-neighbour SD exceeds the 256 MiB workspace", call. = FALSE)

  draw <- .np_block_counts_drawer(n, B, selection$length, selection$law)
  initial <- get(".Random.seed", .GlobalEnv, inherits=FALSE)
  .np_bias_replay_check(selection$law, selection$length, m > tile, seed=initial)
  ending <- NULL
  pivot <- if (plan$cdf) median(plan$y)
  shift <- if (plan$cdf) as.double(grid$y > pivot) else numeric(m)
  main <- center <- pilot <- se <- numeric(m)
  scales <- cuts <- matrix(0, m, 2L)
  maximum <- raw <- numeric(B)
  if (percentile) {
    signed <- matrix(0,m,4L)
    probs <- c(alpha/(2*size),alpha/2,1-alpha/2,1-alpha/(2*size))
  }
  ones <- rep.int(1L,n)
  for (first in seq.int(1L, m, by=tile)) {
    at <- seq.int(first, min(m, first+tile-1L))
    p <- .np_conditional_range_tile(plan,at,generalized)
    if (plan$cdf) p$survival <- which(p$gy > pivot)
    d <- donor(p,ones)
    main[at] <- layer(p,d,1)
    center[at] <- 2*main[at]-layer(p,d,sqrt(2))
    pilot[at] <- 2*layer(p,d,1/sqrt(2))-main[at]
    sample <- .np_conditional_range_sample(p,n,B,wave,family,generalized,initial,draw)
    if (!is.null(ending) && !identical(ending,sample$end))
      stop("conditional time-block count stream diverged between SD tiles", call. = FALSE)
    ending <- sample$end
    roots <- sample$value-center[at]
    if (percentile) {
      if (any(!is.finite(roots))) stop("nonfinite ordered beta deviations", call.=FALSE)
      se[at] <- apply(roots,1L,sd)
      signed[at,] <- t(vapply(seq_along(at),function(j)
        quantile(roots[j,],probs,type=1L,names=FALSE),numeric(4L)))
      if (joint) {
        mag <- abs(roots)
        # RMS about the original center uses every paired draw. Normalize
        # before squaring to retain scale for very small or very large roots.
        peak <- apply(mag,1L,max)
        active <- peak>0
        mag[active,] <- mag[active,,drop=FALSE]/peak[active]
        unit <- sqrt(rowMeans(mag*mag))
        radius <- peak*unit
        if (any(active & radius==0))
          stop("ordered beta RMS scale is not representable", call.=FALSE)
        mag[active,] <- mag[active,,drop=FALSE]/unit[active]
        scales[at,] <- radius
        maximum <- pmax(maximum,apply(mag,2L,max))
      }
    } else {
      z <- .np_plot_ordered_pairs_sd(roots,alpha,size,asymmetric,joint,"conditional time-block")
      se[at] <- z$se
      cuts[at,] <- z$cuts
      scales[at,] <- z$scales
      if (joint) {
        maximum <- pmax(maximum,z$maximum)
        if (!scaled.maximum) raw <- pmax(raw,apply(abs(roots),2L,max))
      }
    }
  }
  assign(".Random.seed",ending,.GlobalEnv)
  ref <- .np_conditional_nn_time_reference(plan,grid,selection,alpha,alpha/(2*size),joint,generalized)
  lo <- pmin(center,pilot)
  hi <- pmax(center,pilot)
  interval <- function(lower, upper) {
    if (!asymmetric && !percentile) {
      half <- pmax(center-lower,upper-center)
      return(cbind(lower=shift+(center-half),upper=shift+(center+half)))
    }
    if (plan$cdf) {
      lower <- pmax(pmin(-shift,center),lower)
      upper <- pmin(pmax(1-shift,center),upper)
    }
    cbind(lower=shift+lower,upper=shift+upper)
  }
  if (percentile) {
    pl <- pmin(lo+pmin(0,signed[,2L]),ref$point[,1L]-shift)
    pu <- pmax(hi+pmax(0,signed[,3L]),ref$point[,2L]-shift)
  } else {
    pl <- pmin(lo-cuts[,1L]*scales[,1L],ref$point[,1L]-shift)
    pu <- pmax(hi+cuts[,1L]*scales[,2L],ref$point[,2L]-shift)
  }
  out <- list(pointwise=interval(pl,pu))
  crit <- raw.crit <- NULL
  if (joint) {
    crit <- unname(quantile(maximum,1-alpha,type=1L))
    sl <- pmin(pl,lo-crit*scales[,1L],ref$joint[,1L]-shift)
    su <- pmax(pu,hi+crit*scales[,2L],ref$joint[,2L]-shift)
    if (!scaled.maximum) {
      raw.crit <- unname(quantile(raw,1-alpha,type=1L))
      sl <- pmin(sl,lo-raw.crit)
      su <- pmax(su,hi+raw.crit)
    }
    out$simultaneous <- interval(sl,su)
    if (percentile) out$bonferroni <- interval(pmin(sl,lo+pmin(0,signed[,1L])),
                                                pmax(su,hi+pmax(0,signed[,4L])))
    else out$bonferroni <- interval(pmin(sl,lo-cuts[,2L]*scales[,1L]),
                                    pmax(su,hi+cuts[,2L]*scales[,2L]))
  }
  list(center=shift+center,original=shift+main,se=se,bands=out,
       critical=crit,critical.units=if (percentile) "paired deviations scaled by marginal root mean squares" else "standardized paired deviations",raw.critical=raw.crit,
       raw.critical.units=if (plan$cdf) "CDF" else "density",
       B=B,alpha=alpha,law=selection$law,grid=grid,physical.bandwidth=h,
       correction="block-reference",block.selection=selection,
       calibration=if (percentile) "pairs-percentile" else if (asymmetric) "asymmetric-sd" else "symmetric-sd",
       conditioning="fitted neighbour counts held fixed, radii recomputed on each ordered pairs resample",
       scope="experimental finite-panel weak-dependence conditional nearest-neighbour bands",
       endpoint.construction=if (scaled.maximum && plan$cdf) "coordinate-scaled ordered pairs maxima, local time-block probabilities and bandwidth sensitivity" else if (scaled.maximum) "coordinate-scaled ordered pairs maxima, local block probabilities per physical response width and bandwidth sensitivity" else "standardized ordered-pairs errors, local time-block reference and bandwidth sensitivity; joint scopes also enclose the unstandardized finite-grid maximum",
       estimated.numerical.bytes=base+8*4*as.double(n)*wave+min(m,tile)*per,
       resolution.limited=band %in% c("all","bonferroni") && B*alpha/size<1)
}
