# Ordered pairs are drawn once per replicate. Tiles replay the same draws to
# accumulate the maximum over every returned coordinate within the memory cap.
.np_conditional_nn_time_sd <- function(plan, grid, h, B, alpha, band, selection,
                                        donor, layer, family, asymmetric, boundary.bytes=0) {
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
    z <- .np_plot_ordered_pairs_sd(roots,alpha,size,asymmetric,joint,"conditional time-block")
    se[at] <- z$se
    cuts[at,] <- z$cuts
    scales[at,] <- z$scales
    if (joint) {
      maximum <- pmax(maximum,z$maximum)
      raw <- pmax(raw,apply(abs(roots),2L,max))
    }
  }
  assign(".Random.seed",ending,.GlobalEnv)
  ref <- .np_conditional_nn_time_reference(plan,grid,selection,alpha,alpha/(2*size),joint,generalized)
  lo <- pmin(center,pilot)
  hi <- pmax(center,pilot)
  interval <- function(lower, upper) {
    if (!asymmetric) {
      half <- pmax(center-lower,upper-center)
      return(cbind(lower=shift+(center-half),upper=shift+(center+half)))
    }
    if (plan$cdf) {
      lower <- pmax(pmin(-shift,center),lower)
      upper <- pmin(pmax(1-shift,center),upper)
    }
    cbind(lower=shift+lower,upper=shift+upper)
  }
  pl <- pmin(lo-cuts[,1L]*scales[,1L],ref$point[,1L]-shift)
  pu <- pmax(hi+cuts[,1L]*scales[,2L],ref$point[,2L]-shift)
  out <- list(pointwise=interval(pl,pu))
  crit <- raw.crit <- NULL
  if (joint) {
    crit <- unname(quantile(maximum,1-alpha,type=1L))
    raw.crit <- unname(quantile(raw,1-alpha,type=1L))
    sl <- pmin(pl,lo-crit*scales[,1L],lo-raw.crit,ref$joint[,1L]-shift)
    su <- pmax(pu,hi+crit*scales[,2L],hi+raw.crit,ref$joint[,2L]-shift)
    out$simultaneous <- interval(sl,su)
    out$bonferroni <- interval(pmin(sl,lo-cuts[,2L]*scales[,1L]),
                               pmax(su,hi+cuts[,2L]*scales[,2L]))
  }
  list(center=shift+center,original=shift+main,se=se,bands=out,
       critical=crit,critical.units="standardized paired deviations",raw.critical=raw.crit,
       raw.critical.units=if (plan$cdf) "CDF" else "density",
       B=B,alpha=alpha,law=selection$law,grid=grid,physical.bandwidth=h,
       correction="block-reference",block.selection=selection,
       calibration=if (asymmetric) "asymmetric-sd" else "symmetric-sd",
       conditioning="fitted neighbour counts held fixed, radii recomputed on each ordered pairs resample",
       scope="experimental finite-panel weak-dependence conditional nearest-neighbour bands",
       endpoint.construction="standardized ordered-pairs errors, local time-block reference and bandwidth sensitivity; joint scopes also enclose the unstandardized finite-grid maximum",
       estimated.numerical.bytes=base+8*4*as.double(n)*wave+min(m,tile)*per,
       resolution.limited=band %in% c("all","bonferroni") && B*alpha/size<1)
}
