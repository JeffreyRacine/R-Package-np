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
