# A single displayed family. Each block returns its corrected center and
# donor influence rows. Reuse one innovation stream across all blocks.
.np_plot_joint_scale <- function(n, m, rows, law, B, alpha, band, tile=64L) {
  gaussian <- identical(law,"gaussian")
  normal <- identical(band,"pmzsd")
  scopes <- if (band=="all") c("pointwise","simultaneous","bonferroni") else band
  simulate <- !gaussian || "simultaneous" %in% scopes
  groups <- rep.int("grid",m)
  center <- se <- numeric(m)
  # Limit both the donor and replicate working arrays. No full grid of
  # training weights is requested when the displayed coordinates are data.
  size <- min(tile,max(1,floor(2^20/max(n,if(simulate) B else 1))))
  if (simulate) {
    rng <- get(".Random.seed",.GlobalEnv,inherits=FALSE)
    .np_rng_scope_check(rng)
    .np_bias_replay_check(law,NULL,m>size,seed=rng)
    if (!normal) state <- .np_bias_limits_prepare(groups,alpha,gaussian,B)
  }
  for (first in seq.int(1L,m,by=size)) {
    ii <- seq.int(first,min(m,first+size-1L))
    part <- rows(ii)
    F <- part$factor
    if (!is.matrix(F) || nrow(F)!=length(ii) || ncol(F)!=n ||
        length(part$center)!=length(ii) || any(!is.finite(part$center)))
      stop("invalid corrected influence rows",call.=FALSE)
    if (law=="inid") F <- F-rowMeans(F)
    s <- sqrt(rowSums(F^2))
    if (any(!is.finite(s) | s<=0))
      .np_bias_unavailable("the corrected process requires positive joint variance", "scale")
    center[ii] <- part$center
    se[ii] <- s
    if (simulate) {
      draw <- .np_bias_stream(rng,.np_bias_process_draws(F/s,B,law,NULL))
      if (first==1L) end <- draw$end
      else if (!identical(end,draw$end)) stop("inconsistent corrected draw stream",call.=FALSE)
      if (normal) {
        se[ii] <- s*.np_plot_bootstrap_col_sds(t(draw$value))
        if (any(!is.finite(se[ii]) | se[ii]<=0))
          stop("normal-SD intervals require positive simulated variation",call.=FALSE)
      } else state <- .np_bias_limits_update(state,abs(draw$value),ii)
    }
    .np_plot_progress_notify(stage="Constructing bias-corrected intervals",
                             done=max(ii),total=m,unit="grid")
  }
  if (simulate) assign(".Random.seed",end,.GlobalEnv)
  resolution <- NULL
  if (normal || !simulate) {
    divisor <- if (band=="bonferroni") m else 1L
    half <- se*stats::qnorm(alpha/(2*divisor),lower.tail=FALSE)
    widths <- setNames(list(cbind(lower=half,upper=half)),band)
  } else {
    limits <- .np_bias_limits_finish(state)$limits
    widths <- lapply(limits[scopes],function(z)
      cbind(lower=-se*z[,1L,1L],upper=se*z[,2L,1L]))
    if (!gaussian) {
      resolution <- .np_band_resolution(B,groups,alpha,se>0,scopes,signed=FALSE)
      .np_band_resolution_warn(resolution)
    }
  }
  chosen <- if (band=="all") "simultaneous" else band
  list(err=cbind(widths[[chosen]],center=center),all.err=widths,se=se,
       draws=if(simulate) B else 0L,resolution=resolution)
}

# Share one innovation sequence across the finite family. The percentile
# branch reproduces the public type-7 marginals and two-sided mean-tie
# SCS ranks. Only a multi-tile simultaneous percentile needs a second pass.
.np_plot_joint_resample <- function(n,m,rows,law,blocklen,B,alpha,band,interval,tile=64L) {
  size <- min(tile,max(1,floor(2^20/max(n,B))))
  parts <- split(seq_len(m),ceiling(seq_len(m)/size))
  seed <- get(".Random.seed",globalenv(),inherits=FALSE)
  .np_bias_replay_check(law,blocklen,length(parts)>1L,seed=seed)
  scopes <- if (band=="all") c("pointwise","simultaneous","bonferroni") else band
  normal <- band=="pmzsd"
  percentile <- !normal && interval=="percentile"
  joint <- percentile && "simultaneous" %in% scopes
  groups <- rep.int("grid",m)
  widths <- setNames(lapply(scopes,function(s) matrix(NA_real_,m,2L,
    dimnames=list(NULL,c("lower","upper")))),scopes)
  center <- se <- numeric(m)
  state <- if (!normal && !percentile) .np_bias_limits_prepare(groups,alpha,FALSE,B)
  if (joint) worst <- numeric(B)
  replay <- joint && length(parts)>1L
  total <- if (replay) 2*m else m
  generate <- function(ii) {
    part <- rows(ii)
    F <- part$factor
    if (!identical(dim(F),c(length(ii),as.integer(n))) ||
        length(part$center)!=length(ii) || any(!is.finite(part$center)) || any(!is.finite(F)))
      stop("Invalid joint response rows.",call.=FALSE)
    if (law %in% c("inid","fixed","geom")) F <- F-rowMeans(F)
    z <- .np_bias_stream(seed,.np_bias_process_draws(F,B,law,blocklen))
    list(mu=part$center,value=z$value,end=z$end)
  }
  for (ii in parts) {
    part <- generate(ii)
    if (ii[1L]==1L) end <- part$end
    else if (!identical(end,part$end)) stop("Inconsistent joint resampling stream.",call.=FALSE)
    center[ii] <- part$mu
    se[ii] <- .np_plot_bootstrap_col_sds(t(part$value))
    if (any(!is.finite(se[ii]) | se[ii]<=0))
      stop("Joint resampling requires positive variation.",call.=FALSE)
    if (normal) {
      half <- stats::qnorm(alpha/2,lower.tail=FALSE)*se[ii]
      widths[[band]][ii,] <- cbind(half,half)
    } else if (percentile) {
      draw <- t(part$mu + part$value)
      for (s in intersect(scopes,c("pointwise","bonferroni"))) {
        p <- alpha/(2*if(s=="pointwise") 1L else m)
        q <- .np_plot_quantile_bounds_single(draw,c(p,1-p))
        widths[[s]][ii,] <- cbind(part$mu-q[,1L],q[,2L]-part$mu)
      }
      if (joint) for (j in seq_along(ii)) {
        r <- rank(draw[,j])
        worst <- pmax(worst,r,B+1-r)
      }
    } else state <- .np_bias_limits_update(state,abs(part$value/se[ii]),ii)
    .np_plot_progress_notify(stage="Constructing bias-corrected intervals",done=max(ii),total=total,unit="grid")
  }
  if (joint) {
    k <- round(sort.int(worst)[round((1-alpha)*B)])
    if (!isTRUE(k>=(B+1)/2 && k<=B)) stop("Insufficient rank resolution.",call.=FALSE)
    for (ii in parts) {
      if (replay) {
        part <- generate(ii)
        if (!identical(end,part$end) || !isTRUE(all.equal(center[ii],part$mu,check.attributes=FALSE)))
          stop("Inconsistent percentile replay.",call.=FALSE)
        draw <- t(part$mu + part$value)
      }
      for (j in seq_along(ii)) {
        x <- sort.int(draw[,j])
        widths$simultaneous[ii[j],] <- c(part$mu[j]-x[B+1L-k],x[k]-part$mu[j])
      }
      if (replay) .np_plot_progress_notify(stage="Constructing bias-corrected intervals",
        done=m+max(ii),total=total,unit="grid")
    }
  }
  resolution <- NULL
  if (!normal) {
    if (!percentile) {
      lim <- .np_bias_limits_finish(state)$limits
      widths <- lapply(lim[scopes],function(z)cbind(lower=-se*z[,1L,1L],upper=se*z[,2L,1L]))
    }
    resolution <- .np_band_resolution(B,groups,alpha,se>0,scopes,signed=percentile,
      simultaneous.index=if(joint) matrix(B+1L-k,1L))
    .np_band_resolution_warn(resolution)
  }
  assign(".Random.seed",end,globalenv())
  key <- if (band=="all") "simultaneous" else band
  list(err=cbind(widths[[key]],center=center),all.err=widths,se=se,draws=B,resolution=resolution)
}
