# A paired-process CDF and an empirical lower-orthant reference use the same
# observations. The binomial calculation is exact for a fixed threshold.
.np_udist_orthant_prepare <- function(bws, x, center, method, law, calibration, band = "all") {
  percentile <- identical(method,"bootstrap") && identical(law,"inid") &&
    identical(calibration,"pairs-percentile")
  gaussian <- identical(method,"asymptotic") &&
    (is.null(calibration) || identical(calibration,"default"))
  symmetric <- identical(method,"bootstrap") && identical(law,"inid") &&
    identical(calibration,"symmetric-sd")
  asymmetric <- identical(method,"bootstrap") && identical(law,"inid") &&
    identical(calibration,"asymmetric-sd")
  if (gaussian && identical(center,"bias-corrected") &&
      inherits(bws,"dbandwidth") && bws$type %in% c("generalized_nn","adaptive_nn") &&
      bws$ckertype %in% c("gaussian","epanechnikov","uniform") &&
      isTRUE(bws$ckerorder==2L) && identical(bws$ckerbound,"none") &&
      is.data.frame(x) && ncol(x) %in% 3:5 && all(vapply(x,is.numeric,logical(1)))) {
    state <- .np_udist_dimension_nn_prepare(bws,x)
    if (identical(band,"pmzsd"))
      state$normal.domain <- vapply(x, quantile, numeric(3L), probs=c(.1, .5, .9), names=FALSE)
    return(state)
  }
  if ((percentile || symmetric || asymmetric) && !identical(band,"pmzsd") &&
      identical(center,"bias-corrected") && inherits(bws,"dbandwidth") &&
      identical(bws$type,"generalized_nn") && identical(bws$ckerbound,"none") &&
      isTRUE(bws$ckerorder==2L) && bws$ckertype %in% c("gaussian","epanechnikov","uniform") &&
      is.data.frame(x) && ncol(x) %in% 3:5 && all(vapply(x,is.numeric,logical(1))))
    return(.np_udist_joint_nn_prepare(bws,x,calibration,dimension.pairs=TRUE))
  if ((percentile || symmetric || asymmetric || gaussian) && !identical(band, "pmzsd") &&
      identical(center, "bias-corrected") && inherits(bws, "dbandwidth") &&
      is.data.frame(x) && ncol(x) == 3L && .np_udist_two_cont_ordered_profile(bws, x, gaussian))
    return(.np_udist_mixed_nn_prepare(bws, x, if (gaussian) "symmetric-sd" else calibration,
                                      gaussian = gaussian))
  if (identical(band, "pmzsd") && identical(center, "bias-corrected") &&
      (gaussian || (identical(method, "bootstrap") && identical(law, "inid") && is.null(calibration))) &&
      inherits(bws, "dbandwidth") && identical(bws$type, "adaptive_nn") &&
      identical(bws$ckertype, "uniform") && is.data.frame(x) && ncol(x) == 3L &&
      .np_udist_two_cont_ordered_profile(bws, x, gaussian)) {
    ordered.axis <- which(vapply(x, is.ordered, logical(1)))
    if (!nlevels(x[[ordered.axis]]) %in% 2:3)
      stop("mixed uniform adaptive normal-SD is qualified for two or three ordered categories", call. = FALSE)
    state <- .np_udist_mixed_nn_prepare(bws, x, "symmetric-sd", gaussian = gaussian)
    state$normal.domain <- list(
      continuous = vapply(x[state$numeric.coordinate], quantile, numeric(3L),
                          probs = c(.1, .5, .9), names = FALSE),
      ordered = uocquantile(x[[ordered.axis]], .5))
    return(state)
  }
  mixed.normal <- identical(band,"pmzsd") && gaussian && is.data.frame(x) &&
    ncol(x)==2L && any(vapply(x,is.ordered,logical(1)))
  if (inherits(bws,"dbandwidth") && bws$type %in% c("adaptive_nn","generalized_nn") &&
      is.data.frame(x) && ncol(x)==2L && identical(center,"bias-corrected") &&
      (!identical(band,"pmzsd") || mixed.normal)) {
    if (any(vapply(x,is.ordered,logical(1))) && (gaussian || percentile || symmetric || asymmetric)) {
      if (mixed.normal && identical(bws$ckertype, "beta") && identical(bws$ckerbound, "range"))
        stop("mixed beta CDF normal-SD intervals require declared support bounds", call. = FALSE)
      value <- .np_udist_mixed_nn_prepare(bws,x,if (gaussian) "symmetric-sd" else if (percentile) "pairs-percentile" else calibration)
      if (gaussian) value$plot.law <- "gaussian"
      if (mixed.normal)
        value$normal.domain <- quantile(x[[which(value$numeric.coordinate)]], c(.05,.95), names=FALSE)
      return(value)
    }
    if (gaussian && all(vapply(x,is.numeric,logical(1)))) {
      value <- .np_udist_joint_nn_prepare(bws,x,"symmetric-sd")
      value$plot.law <- "gaussian"
      value$gaussian.joint.nn <- TRUE
      return(value)
    }
    if (percentile || symmetric || asymmetric)
      return(.np_udist_joint_nn_prepare(bws,x,calibration))
  }
  if (asymmetric && identical(center,"bias-corrected") && band != "pmzsd" &&
      inherits(bws,"dbandwidth") && bws$type %in% c("adaptive_nn","generalized_nn") &&
      is.data.frame(x) && ncol(x)==1L && isTRUE(bws$ckerorder==2L)) {
    bounded <- bws$ckerbound %in% c("fixed","range")
    state <- .np_udist_nn_percentile_prepare(bws,x,bounded=bounded)
    state$bounded.nn <- bounded
    state$plot.calibration <- "asymmetric-sd"
    state$known <- identical(bws$ckerbound,"fixed")
    return(state)
  }
  if (identical(band, "pmzsd") && identical(center, "bias-corrected") &&
      (gaussian || (identical(method, "bootstrap") && identical(law, "inid") && is.null(calibration))) &&
      inherits(bws, "dbandwidth") && identical(bws$type, "fixed") &&
      (identical(bws$ckerbound, "none") ||
       (identical(bws$ckerbound, "fixed") && isTRUE(bws$ckerorder == 2L))) &&
      ((bws$ckertype %in% c("gaussian", "epanechnikov") && bws$ckerorder %in% c(2L,4L,6L,8L)) ||
       (identical(bws$ckertype, "uniform") && isTRUE(bws$ckerorder == 2L))) &&
      is.data.frame(x) && ncol(x) == 1L && is.numeric(x[[1L]])) {
    state <- .np_udist_orthant_fixed_geometry(bws, x, normal = TRUE)
    state$normal.domain <- quantile(x[[1L]], c(.1, .9), names = FALSE)
    state$orthant <- TRUE
    state$plot.law <- if (gaussian) "gaussian" else "inid"
    state$plot.calibration <- "normal-sd"
    return(state)
  }
  fixed.sd <- (gaussian || symmetric || asymmetric) && identical(bws$type,"fixed") && ncol(x) %in% 1:5
  beta.range <- identical(bws$ckertype,"beta") && identical(bws$ckerbound,"range")
  beta.known <- identical(bws$ckertype,"beta") && identical(bws$ckerbound,"fixed")
  normal.nn <- identical(band,"pmzsd") && identical(center,"bias-corrected") &&
    (gaussian || (identical(method,"bootstrap") && identical(law,"inid") && is.null(calibration))) &&
    inherits(bws,"dbandwidth") && bws$type %in% c("adaptive_nn","generalized_nn") &&
    bws$ckerbound %in% c("fixed","range") && isTRUE(bws$ckerorder==2L) &&
    bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta") && is.data.frame(x) && ncol(x)==1L
  bounded.sd <- normal.nn || (gaussian || (identical(method,"bootstrap") && identical(law,"inid") &&
    isTRUE(calibration %in% c("symmetric-sd","tail-envelope")))) &&
    inherits(bws,"dbandwidth") && bws$type %in% c("generalized_nn","adaptive_nn") &&
    bws$ckerbound %in% c("fixed","range") && bws$ckerorder == 2L &&
    (bws$ckertype %in% c("gaussian","epanechnikov","uniform") || beta.range ||
     (beta.known && (gaussian || symmetric))) && ncol(x)==1L
  higher.sd <- (symmetric || asymmetric) && inherits(bws,"dbandwidth") &&
    bws$type %in% c("adaptive_nn","generalized_nn") && is.data.frame(x) && ncol(x)==1L &&
    identical(bws$ckerbound,"none") && bws$ckertype %in% c("gaussian","epanechnikov") &&
    bws$ckerorder %in% c(4L,6L,8L)
  if (!identical(center,"bias-corrected") || (identical(band,"pmzsd") && !normal.nn) || !(percentile || fixed.sd || bounded.sd || higher.sd))
    stop("orthant-envelope supports corrected iid percentile bands, fixed-bandwidth Gaussian, symmetric SD or directional paired SD bands, and bounded nearest-neighbour SD envelopes",call.=FALSE)
  if (inherits(bws,"dbandwidth") && bws$type %in% c("generalized_nn","adaptive_nn")) {
    mode <- bws[["ckerbound",exact=TRUE]]
    if (identical(mode,"none") && bws$ckerorder %in% c(4L,6L,8L) &&
        bws$ckertype %in% c("gaussian","epanechnikov")) {
      state <- .np_udist_nn_percentile_prepare(bws,x,higher=TRUE)
      state$kernel.order <- bws$ckerorder
      if (higher.sd) {
        state$plot.calibration <- calibration
        state$known <- FALSE
      }
      return(state)
    }
    if (!mode %in% c("fixed","range") ||
        !(bws$ckertype %in% c("gaussian","epanechnikov","uniform") || beta.range || beta.known))
      stop("nearest-neighbour orthant-envelope requires a bounded second-order radial scalar CDF",call.=FALSE)
    state <- .np_udist_nn_percentile_prepare(bws,x,bounded=TRUE)
    state$bounded.nn <- TRUE
    if (bounded.sd) {
      state$plot.calibration <- if (gaussian) "symmetric-sd" else calibration
      if (gaussian) state$plot.law <- "gaussian"
    }
    if (normal.nn) {
      state$plot.calibration <- "normal-sd"
      state$normal.domain <- quantile(x[[1L]],c(.1,.9),names=FALSE)
    }
    state$known <- identical(mode,"fixed")
    return(state)
  }
  state <- .np_udist_orthant_fixed_geometry(bws,x)
  c(state,list(orthant=TRUE,plot.law=if (gaussian) "gaussian" else "inid",
    plot.calibration=if (asymmetric) "asymmetric-sd" else if (fixed.sd) "symmetric-sd" else "pairs-percentile"))
}

.np_udist_orthant_fixed_geometry <- function(bws,x,block.cdf=FALSE,normal=FALSE) {
  numeric.coordinate <- vapply(x, is.numeric, logical(1))
  ordered.coordinate <- vapply(x, is.ordered, logical(1))
  scalar <- is.data.frame(x) && ncol(x) == 1L && is.numeric(x[[1L]])
  if (!inherits(bws,"dbandwidth") || !identical(bws$type,"fixed") ||
      !is.data.frame(x) || (!scalar && !(ncol(x) %in% 2:5)) || !any(numeric.coordinate) ||
      !all(numeric.coordinate | ordered.coordinate) || anyNA(x) ||
      !(isTRUE(bws$ckerorder==2L) || (scalar && bws$ckertype != "uniform" &&
        bws$ckerorder %in% c(4L,6L,8L))) || !bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta"))
    stop("orthant-envelope requires one continuous coordinate with an available fixed kernel order, or two through five coordinates with fixed second-order smoothing", call. = FALSE)
  lo <- bws[["ckerlb",exact=TRUE]]; hi <- bws[["ckerub",exact=TRUE]]
  lo <- lo[numeric.coordinate]; hi <- hi[numeric.coordinate]
  beta <- identical(bws$ckertype,"beta")
  mode <- bws[["ckerbound",exact=TRUE]]
  if (scalar) {
    if (!mode %in% c("fixed","range","none") || length(lo)!=1L || length(hi)!=1L ||
        is.na(lo) || is.na(hi) || lo >= hi || (beta && any(!is.finite(c(lo,hi)))))
      stop("invalid scalar CDF support for the selected kernel", call.=FALSE)
    if (identical(mode,"fixed") && xor(is.finite(lo),is.finite(hi)) &&
        identical(bws$ckertype,"gaussian") && bws$ckerorder %in% c(6L,8L))
      stop("one-sided fixed support is unavailable for the order-six and order-eight Gaussian scalar CDF envelope",call.=FALSE)
    if (identical(mode,"fixed") && any(x[[1L]] <= lo | x[[1L]] >= hi))
      stop("known scalar CDF bounds require continuous observations strictly inside the declared support", call.=FALSE)
  } else {
    if (!mode %in% c("none","fixed","range") || length(lo)!=sum(numeric.coordinate) ||
        length(hi)!=length(lo) || anyNA(c(lo,hi)) || any(lo>=hi) ||
        (beta && (!(mode %in% c("fixed","range")) || any(!is.finite(c(lo,hi))))))
      stop("invalid joint CDF support for the selected kernel",call.=FALSE)
    if (!beta && identical(mode,"fixed") && any(vapply(seq_along(lo),function(j) {
      col <- x[[which(numeric.coordinate)[j]]]
      any(col<=lo[j] | col>=hi[j])
    },logical(1))))
      stop("known joint CDF bounds require continuous observations strictly inside the declared support",call.=FALSE)
  }
  h <- .np_physical_bandwidth(bws)
  if (normal && identical(bws$ckertype, "uniform") && identical(mode, "fixed") &&
      is.finite(lo) && is.finite(hi)) {
    # Each normalized donor equals the uniform CDF at both smoothing scales.
    span <- range(x[[1L]])
    if (h >= max(hi - span[1L], span[2L] - lo))
      stop("fixed CDF normal-SD intervals require positive variance at each requested target", call. = FALSE)
  }
  if (block.cdf)
    return(list(x=x,n=nrow(x),kernel=bws$ckertype,bandwidth=unname(h),
                known=identical(mode,"fixed"),bounds=c(lo,hi),pivot=median(x[[1L]])))
  make <- function(multiplier) .np_retained_uniform_constructor(kbandwidth.numeric,
    bw=h*ifelse(numeric.coordinate,sqrt(multiplier),multiplier), bwscaling=FALSE, bwtype="fixed",
    ckertype=bws$ckertype,ckerorder=bws$ckerorder,ckerbound=bws$ckerbound,ckerlb=bws$ckerlb,ckerub=bws$ckerub,
    ukertype=bws$ukertype,okertype=.np_density_okertype(bws$okertype),nobs=nrow(x),
    xdati=untangle(x),xnames=names(x))
  scales <- if (normal) c(1,2) else if (scalar) c(1,2,.5) else c(1,.5,.25)
  list(x=x,n=nrow(x),kernels=lapply(scales,make),scalar=scalar,
       multiplier=if (scalar) 2^(bws$ckerorder/2),
       known=identical(mode,"fixed"),lower=lo,upper=hi,
       numeric.coordinate=numeric.coordinate)
}

.np_orthant_count_limits <- function(count, n, tail) {
  l <- numeric(length(count)); u <- rep.int(1,length(count))
  j <- count>0; l[j] <- qbeta(tail,count[j],n-count[j]+1)
  j <- count<n; u[j] <- qbeta(1-tail,count[j]+1,n-count[j])
  cbind(l,u)
}

# For independent observations with continuous margins, either tail beyond its
# sample extreme has a Beta(1,n) law. Allocate across both tails and coordinates.
.np_udist_orthant_extreme_limits <- function(limits, x, grid, alpha) {
  dimensions <- ncol(x)
  lower.face <- rep(FALSE, nrow(grid))
  upper.corner <- rep(TRUE, nrow(grid))
  for (j in seq_along(x)) {
    values <- x[[j]]
    bounds <- range(values)
    at.lower <- grid[[j]] == bounds[1L]
    at.upper <- grid[[j]] == bounds[2L]
    if (any(at.lower) && sum(values == bounds[1L]) == 1L)
      lower.face <- lower.face | at.lower
    upper.corner <- upper.corner & at.upper
    if (any(upper.corner) && sum(values == bounds[2L]) != 1L)
      upper.corner[] <- FALSE
  }
  if (any(lower.face) || any(upper.corner)) {
    tail.mass <- -expm1(log(alpha / (2 * dimensions)) / nrow(x))
    limits[lower.face, 1L] <- 0
    limits[lower.face, 2L] <- pmax(limits[lower.face, 2L], tail.mass)
    limits[upper.corner, 1L] <- pmin(limits[upper.corner, 1L],
                                      max(0, 1 - dimensions * tail.mass))
    limits[upper.corner, 2L] <- 1
  }
  limits
}

.np_udist_orthant_faces <- function(state,grid,alpha) {
  x <- state$x; m <- nrow(grid)
  if (!is.data.frame(grid) || !m || !identical(names(grid),names(x)) || anyNA(grid) ||
      any(!vapply(seq_along(x),function(j) if (is.numeric(x[[j]])) is.numeric(grid[[j]]) &&
        all(is.finite(grid[[j]])) else is.ordered(grid[[j]]) && identical(levels(grid[[j]]),levels(x[[j]])),logical(1))) ||
      length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid orthant-envelope target, level or confidence probability",call.=FALSE)
  fixed.zero <- rep(FALSE,m); fixed.one <- rep(TRUE,m); k <- 0L
  for (j in seq_along(x)) {
    if (state$numeric.coordinate[j]) {
      k <- k+1L
      if (state$known) {
        if (any(grid[[j]]<state$lower[k] | grid[[j]]>state$upper[k]))
          stop("orthant-envelope targets must lie within the declared support",call.=FALSE)
        fixed.zero <- fixed.zero | grid[[j]]==state$lower[k]
        fixed.one <- fixed.one & grid[[j]]==state$upper[k]
      } else fixed.one[] <- FALSE
    } else fixed.one <- fixed.one & as.integer(grid[[j]])==nlevels(x[[j]])
  }
  list(edge=fixed.zero | fixed.one,one=fixed.one)
}

# Return per-observation contributions with the original training order.
.np_udist_orthant_donors <- function(state,grid,k) {
  b <- state$kernels[[k]]
  x <- state$x
  op <- rep.int("integral",ncol(x))
  .np_plot_density_factor_weights(.np_plot_density_matrix(b,x,grid,op),b,x,grid,op)
}

.np_udist_orthant_inference <- function(state, grid, alpha, B, bands) {
  x <- state$x; n <- state$n; m <- nrow(grid)
  faces <- .np_udist_orthant_faces(state,grid,alpha)
  B <- .np_plot_gaussian_integer(B,"orthant-envelope draws")
  if (B<2) stop("orthant-envelope requires at least two draws",call.=FALSE)
  domain <- state[["normal.domain", exact = TRUE]]
  normal <- !is.null(domain)
  if (normal && (!identical(bands, "pointwise") ||
      any(grid[[1L]] < domain[1L] | grid[[1L]] > domain[2L])))
    stop("fixed CDF normal-SD intervals require pointwise targets between the 10th and 90th sample percentiles; use xtrim=.1 for an interior plot", call. = FALSE)
  edges <- faces$edge; fixed.one <- faces$one
  size <- nrow(unique(grid[!edges,,drop=FALSE]))
  # Tile targets and replay the identical count stream so no grid-by-B
  # or full grid-by-sample arrays are needed. Keep one raw maximum per draw.
  cap <- 256*1024^2
  work.B <- if (normal && identical(state$plot.law, "gaussian")) 0L else B
  base <- 8*(12*as.double(work.B)+8*as.double(n)*min(128,work.B)+20*m)
  per.row <- 8*(16*as.double(n)+8*as.double(work.B))
  tile <- as.integer(min(128,m,floor((cap-base)/per.row)))
  if (!is.finite(tile) || tile<1L) stop("orthant-envelope workspace exceeds 256 MiB per process",call.=FALSE)
  symmetric <- identical(state$plot.calibration,"symmetric-sd")
  asymmetric <- identical(state$plot.calibration,"asymmetric-sd")
  gaussian <- identical(state$plot.law,"gaussian")
  simulate <- size > 0L && (!gaussian || any(bands %in% c("simultaneous","bonferroni")))
  if (simulate) {
    start <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
    .np_bias_replay_check(state$plot.law,1L,m>tile,retained=FALSE,seed=start)
    end <- NULL
  }
  mu <- orig <- se <- pilot <- numeric(m); counts <- integer(m)
  cuts <- matrix(0,4L,m); maxima <- numeric(work.B)
  prob <- c(alpha/(2*max(1L,size)),alpha/2,1-alpha/2,1-alpha/(2*max(1L,size)))
  marginal <- adjusted <- numeric(m)
  if (asymmetric) directions <- matrix(0,m,2L)
  sorted <- if (state$scalar && !normal) sort(x[[1L]])
  for (i in seq.int(1L,m,by=tile)) {
    ii <- seq.int(i,min(m,i+tile-1L)); g <- grid[ii,,drop=FALSE]
    first <- .np_udist_orthant_donors(state,g,1L)
    mid <- .np_udist_orthant_donors(state,g,2L)
    if (!normal) fine <- .np_udist_orthant_donors(state,g,3L)
    if (state$scalar) {
      w <- state$multiplier
      A <- (w*first-mid)/(w-1)
      if (!normal) pilot[ii] <- rowMeans((w*fine-first)/(w-1))
    } else {
      A <- 2*mid-first
      pilot[ii] <- rowMeans(2*fine-mid)
    }
    orig[ii] <- rowMeans(first); mu[ii] <- rowMeans(A)
    if (!normal) counts[ii] <- if (state$scalar) findInterval(g[[1L]],sorted) else vapply(seq_len(nrow(g)),function(v) {
      hit <- rep(TRUE,n)
      for (j in seq_along(x)) hit <- hit & x[[j]] <= g[[j]][v]
      sum(hit)
    },integer(1))
    F <- (A-mu[ii])/n
    se[ii] <- sqrt(rowSums(F^2)*n/(n-1))
    if (any(!is.finite(c(mu[ii],pilot[ii],se[ii])))) stop("nonfinite orthant-envelope donor",call.=FALSE)
    jj <- which(!edges[ii])
    if (length(jj) && simulate) {
      at <- ii[jj]
      factors <- F[jj,,drop=FALSE]
      if (gaussian) factors <- factors*sqrt(n/(n-1))
      stream <- .np_bias_stream(start,.np_bias_process_draws(factors,B,state$plot.law,1L))
      if (!is.null(end) && !identical(end,stream$end)) stop("orthant-envelope count stream mismatch",call.=FALSE)
      end <- stream$end; Z <- stream$value
      if (normal) {
        se[at] <- .np_plot_bootstrap_col_sds(t(Z))
      } else if (asymmetric) {
        paired <- .np_plot_ordered_pairs_sd(Z,alpha,size,TRUE,TRUE,"fixed CDF")
        directions[at,] <- paired$scales
        se[at] <- paired$se
        marginal[at] <- paired$cuts[,1L]
        adjusted[at] <- paired$cuts[,2L]
        maxima <- pmax(maxima,paired$maximum)
      } else if (symmetric) {
        if (!gaussian) {
          se[at] <- apply(Z,1L,sd)
          tails <- vapply(seq_along(at),function(v)
            quantile(abs(Z[v,]),c(1-alpha,1-alpha/size),type=1L,names=FALSE),numeric(2L))
          marginal[at] <- tails[1L,]; adjusted[at] <- tails[2L,]
        }
        varying <- which(se[at]>0)
        if (length(varying))
          maxima <- pmax(maxima,apply(abs(Z[varying,,drop=FALSE]/se[at[varying]]),2L,max))
      } else {
        maxima <- pmax(maxima,apply(abs(Z),2L,max))
        cuts[,at] <- vapply(seq_along(jj),function(j) mu[at[j]]+
          quantile(Z[j,],prob,type=1L,names=FALSE),numeric(4L))
      }
    }
  }
  if (simulate) assign(".Random.seed",end,envir=.GlobalEnv)
  if (normal) {
    if (any(!is.finite(se) | se <= 0))
      stop("fixed CDF normal-SD intervals require positive variance at each requested target", call. = FALSE)
    return(list(center=mu, original.center=orig, se=se, intervals=list(), resolution=NULL,
      settings=list(construction="fixed scalar CDF with a two-scale signed donor", corrected=TRUE,
        calibration="normal-sd", law=state$plot.law, alpha=alpha, B=B, draws=if (gaussian) 0L else B,
        stochastic.family.size=size, endpoint.construction=if (gaussian)
          "pointwise normal quantile with the empirical signed-donor SE" else
          "pointwise normal quantile with the iid pairs-bootstrap SD")))
  }
  mu[edges] <- pilot[edges] <- as.numeric(fixed.one[edges]); se[edges] <- 0
  cuts[,edges] <- rep(mu[edges],each=4L)
  raw <- unname(quantile(maxima,1-alpha,type=1L))
  cp <- .np_orthant_count_limits(counts,n,alpha/2)
  if (!state$scalar && all(state$numeric.coordinate))
    cp <- .np_udist_orthant_extreme_limits(cp, x, grid, alpha)
  if (asymmetric) {
    gap <- abs(mu-pilot)
    adj.cp <- .np_orthant_count_limits(counts,n,alpha/(2*max(1L,size)))
    guard <- if (state$scalar) .np_udist_dkw_limits(counts,n,alpha) else adj.cp
    lower <- directions[,1L]
    upper <- directions[,2L]
    point <- cbind(pmin(mu-marginal*lower-gap,cp[,1L]),pmax(mu+marginal*upper+gap,cp[,2L]))
    joint <- cbind(pmin(point[,1L],mu-raw*lower-gap,guard[,1L]),
                   pmax(point[,2L],mu+raw*upper+gap,guard[,2L]))
    bonf <- cbind(pmin(joint[,1L],mu-adjusted*lower-gap,adj.cp[,1L]),
                  pmax(joint[,2L],mu+adjusted*upper+gap,adj.cp[,2L]))
    intervals <- lapply(list(pointwise=point,simultaneous=joint,bonferroni=bonf)[bands],function(v) {
      v[edges,] <- mu[edges]
      array(v,dim=c(m,2L,1L))
    })
    resolution <- if (simulate) .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),bands)
    return(list(center=mu,original.center=orig,se=se,intervals=intervals,resolution=resolution,
      settings=list(construction="directional paired CDF envelope",corrected=TRUE,
        calibration="asymmetric-sd",law=state$plot.law,B=B,draws=if (simulate) B else 0L,
        alpha=alpha,critical=raw,critical.units="directional standard deviations",sample.size=n,
        stochastic.family.size=size,structural.endpoints=which(edges),
        endpoint.construction=if (state$scalar) "directional signed pairs, pilot displacement, binomial and uniform CDF limits"
          else "directional signed pairs, pilot displacement and multiplicity-adjusted orthant count limits")))
  }
  if (symmetric) {
    if (gaussian) {
      marginal <- qnorm(1-alpha/2)*se
      adjusted <- qnorm(1-alpha/(2*max(1L,size)))*se
    }
    shift <- abs(mu-pilot)
    point <- pmax(marginal+shift,mu-cp[,1L],cp[,2L]-mu)
    joint <- pmax(point,raw*se+shift)
    if (state$scalar && any(bands != "pointwise")) {
      dkw <- .np_udist_dkw_limits(counts,n,alpha)
      joint <- pmax(joint,mu-dkw[,1L],dkw[,2L]-mu)
    }
    adj.cp <- .np_orthant_count_limits(counts,n,alpha/(2*max(1L,size)))
    bonf <- pmax(joint,adjusted+shift,mu-adj.cp[,1L],adj.cp[,2L]-mu)
    widths <- list(pointwise=point,simultaneous=joint,bonferroni=bonf)
    intervals <- lapply(widths[bands],function(half) {
      half[edges] <- 0
      array(c(mu-half,mu+half),dim=c(m,2L,1L))
    })
    resolution <- if (simulate) .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),
      if (gaussian) "simultaneous" else bands)
    return(list(center=mu,original.center=orig,se=se,intervals=intervals,resolution=resolution,
      settings=list(construction=if (state$scalar) "symmetric scalar CDF and DKW envelope" else "symmetric lower-orthant CDF envelope",corrected=TRUE,
        calibration="symmetric-sd",law=state$plot.law,B=B,draws=if (simulate) B else 0L,
        alpha=alpha,critical=raw,critical.units="standard deviations",sample.size=n,
        stochastic.family.size=size,structural.endpoints=which(edges),
        endpoint.construction=if (state$scalar) "signed donor process, pilot displacement, binomial marginal and uniform empirical CDF limits" else "signed donor process, pilot displacement and empirical lower-orthant count limits")))
  }
  # Zero observed variation is legitimate in an empty orthant. Its count
  # interval then supplies a positive upper endpoint unless support is exact.
  ints <- .np_marginal_nn_pairs_limits(mu,pilot,cuts,raw,bands,alpha,cp,edges)
  if (state$scalar) {
    ints <- .np_udist_scalar_empirical_limits(ints,counts,n,alpha,size,edges)
  } else if ("bonferroni" %in% bands && size) {
    ci <- .np_orthant_count_limits(counts,n,alpha/(2*size)); a <- !edges
    ints$bonferroni[a,1L,1L] <- pmin(ints$bonferroni[a,1L,1L],ci[a,1L])
    ints$bonferroni[a,2L,1L] <- pmax(ints$bonferroni[a,2L,1L],ci[a,2L])
  }
  list(center=mu,original.center=orig,se=se,intervals=ints,
    resolution=.np_marginal_nn_resolution(B,size,alpha,bands,"CDF"),
    settings=list(construction=if (state$scalar) "scalar CDF pairs and DKW envelope" else "mixed lower-orthant CDF envelope",corrected=TRUE,calibration="pairs-percentile",
      law="inid",B=B,draws=if(size)B else 0L,alpha=alpha,critical=raw,critical.units="CDF",
      structural.endpoints=which(edges),sample.size=n,stochastic.family.size=size,
      endpoint.construction=if (state$scalar) "signed pairs percentiles with binomial marginal and uniform DKW reference" else "signed pairs percentiles with orthant count limits and raw process maximum"))
}
