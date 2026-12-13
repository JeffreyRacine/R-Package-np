.np_plot_quantile_compact_nn <- function(type, kernel, degree, tau) {
  if (!type %in% c("adaptive_nn", "generalized_nn") ||
      !kernel %in% c("epanechnikov", "uniform") || !degree %in% 1:2)
    return(FALSE)
  if (type == "generalized_nn" && kernel == "epanechnikov")
    return(all(tau == 0.5))
  if (kernel == "uniform" && (type == "generalized_nn" || degree == 2L))
    return(all(tau %in% c(0.25, 0.5)))
  all(tau %in% c(0.25, 0.5, 0.75))
}

# Hold both selected bandwidths and polynomial degree fixed in each pairs fit.
# The wider response bandwidth scales by sqrt(2); the predictor scaling also
# accounts for the leading even interior order of the local polynomial.
.np_plot_quantile_polynomial_bw <- function(job, h) {
  do.call(npcdistbw, c(list(xdat=job$x, ydat=job$y, bws=h,
    bwscaling=FALSE, bandwidth.compute=FALSE), job$recipe))
}

.np_plot_quantile_polynomial_fit <- function(job, bw, ix) {
  if (isTRUE(job$slope) || isTRUE(job$root)) {
    x <- job$x[ix,,drop=FALSE]
    y <- job$y[ix,,drop=FALSE]
    q <- .npqreg_invert_selected_cdf(bw, x, y, job$ex, job$tau,
      min(1e-12, job$controls$tol), min(1e-13, job$controls$small), job$controls$itmax)
    if (length(q)!=nrow(job$ex) || any(!is.finite(q)) || any(.npqreg_quantile_clamp(q)!="none"))
      stop("a refitted quantile requires a finite interior root",call.=FALSE)
    delta <- .npqreg_quantile_delta_from_conditional(bw, x, y, job$ex, q,
      gradients=isTRUE(job$slope), tau=job$tau, se=FALSE)
    gradient <- if (isTRUE(job$slope)) {
      if (is.null(job$component)) as.numeric(delta$quantgrad) else as.matrix(delta$quantgrad)[,job$component]
    }
    if (length(delta$cdf$condist)!=nrow(job$ex) || length(delta$dens$condens)!=nrow(job$ex) ||
        any(!is.finite(delta$cdf$condist)) || any(abs(delta$cdf$condist-job$tau)>1e-5) ||
        any(!is.finite(delta$dens$condens) | delta$dens$condens<=0) ||
        (isTRUE(job$slope) && (length(gradient)!=nrow(job$ex) || any(!is.finite(gradient)))))
      stop("a refitted quantile requires an interior root with positive conditional density",call.=FALSE)
    return(if(isTRUE(job$slope)) gradient else as.numeric(q))
  }
  a <- .np_conditional_eval_selected(bw, job$x[ix,,drop=FALSE], job$y[ix,,drop=FALSE],
    job$ex, job$ey, cdf=TRUE, gradients=FALSE, categorical.effects=FALSE, se=FALSE)
  z <- as.numeric(a$condist)
  if (length(z)!=nrow(job$ex) || any(!is.finite(z)))
    stop("a native polynomial conditional CDF row is unavailable", call. = FALSE)
  z
}

# Frozen counts imply different realized widening ratios in Y and X.
# Correct each direction separately for NN; fixed fits retain their joint step.
.np_plot_quantile_polynomial_correct <- function(job, bw, wider, ix) {
  main <- .np_plot_quantile_polynomial_fit(job, bw, ix)
  if (identical(job$recipe$bwtype, "fixed")) {
    wide <- .np_plot_quantile_polynomial_fit(job, wider[[1L]], ix)
    return(list(center=2*main-wide, allowance=abs(main-wide)))
  }
  change.y <- (main - .np_plot_quantile_polynomial_fit(job, wider[[1L]], ix))/job$ratio[1L]
  change.x <- (main - .np_plot_quantile_polynomial_fit(job, wider[[2L]], ix))/job$ratio[2L]
  list(center=main+change.x+change.y, allowance=abs(change.x)+abs(change.y))
}

.np_plot_quantile_polynomial_chunk <- function(size, job) {
  n <- nrow(job$x)
  counts <- .np_plot_lsq_counts(size,n,"inid",NULL)
  bw <- .np_plot_quantile_polynomial_bw(job,job$h)
  wider <- lapply(job$wide, function(h) .np_plot_quantile_polynomial_bw(job,h))
  rows <- vapply(seq_len(size), function(j) {
    ix <- rep(seq_len(n),counts[,j])
    .np_plot_quantile_polynomial_correct(job,bw,wider,ix)$center
  },numeric(nrow(job$ex)))
  matrix(rows,nrow=nrow(job$ex),ncol=size)
}

.np_plot_quantile_polynomial_draws <- function(B,job) {
  n <- nrow(job$x)
  .npRmpi_bootstrap_fanout_enabled(n=n,B=B,chunk.size=32L,what="polynomial quantile bands")
  tasks <- .npRmpi_bootstrap_chunk_tasks(B,32L,with.seeds=FALSE)
  tasks <- .npRmpi_bootstrap_attach_rng_stream(tasks,function(task)
    invisible(.np_plot_lsq_counts(task$bsz,n,"inid",NULL)),normal.draws=FALSE)
  worker <- function(task,job) {
    .npRmpi_bootstrap_use_task_rng(task)
    .npRmpi_with_local_bootstrap(t(.np_plot_quantile_polynomial_chunk(task$bsz,job)))
  }
  t(.npRmpi_bootstrap_run_fanout(tasks,worker,ncol.out=nrow(job$ex),
    what="polynomial quantile bands",profile.where="mpi.applyLB:quantile-polynomial",
    progress.label=if(isTRUE(job$slope)) "Resampling fitted quantile derivatives" else if(isTRUE(job$root)) "Resampling fitted quantile roots" else "Resampling fitted conditional CDFs",job=job))
}

# For larger families retain disjoint blocks of draws and reduce one
# predictor at a time. Every draw still evaluates the entire response grid.
# No second fit, RNG rewind or change to the 32-draw stream boundaries.
.np_plot_quantile_polynomial_reduce <- function(B, job, center, ny, batch) {
  .np_plot_corrected_activity_run("Resampling conditional CDFs",
    .np_plot_quantile_polynomial_blocks(B, job, center, ny, batch))
}

.np_plot_quantile_polynomial_blocks <- function(B, job, center, ny, batch) {
  # One public target, even for a short last batch. Restore the previous
  # display context on error as well as on ordinary completion.
  collect <- function() {
    context <- .np_plot_progress_runtime$context
    if (!is.null(context)) {
      previous <- context$draw.batch
      on.exit(context$draw.batch <- previous, add = TRUE)
    }
    lapply(seq.int(1L,B,by=batch), function(first) {
      count <- as.integer(min(batch,B-first+1L))
      if (!is.null(context))
        context$draw.batch <- list(offset = first-1L, count = count, total = B)
      .np_plot_quantile_polynomial_draws(count,job)
    })
  }
  groups <- collect()
  m <- length(center) %/% ny
  se <- numeric(length(center))
  mx <- matrix(0,B,m)
  for (i in seq_len(m)) {
    jj <- (i-1L)*ny+seq_len(ny)
    draws <- if (length(groups)==1L) groups[[1L]][jj,,drop=FALSE] else
      do.call(cbind,lapply(groups,function(g) g[jj,,drop=FALSE]))
    s <- apply(draws,1L,sd)
    if (any(!is.finite(s))) stop("nonfinite uncertainty for a polynomial conditional CDF",call.=FALSE)
    zero <- s == 0
    mu <- center[jj]
    if (any(zero) && any(abs(draws[zero,1L]-mu[zero]) >
        64*.Machine$double.eps*pmax(1,abs(mu[zero]))))
      stop("a constant resampled CDF ordinate differs from the observed center",call.=FALSE)
    if (all(zero)) stop("a predictor has no conditional CDF variation",call.=FALSE)
    se[jj] <- s
    mx[,i] <- apply(abs((draws[!zero,,drop=FALSE]-mu[!zero])/s[!zero]),2L,max)
  }
  list(se=se,maximum=mx)
}

.np_plot_quantile_polynomial <- function(bws,x,y,grid,tau,B,alpha,band) {
  m <- nrow(grid)
  n <- nrow(x)
  limit <- 128*1024^2
  roots <- 8*as.double(B)*m*25
  fit <- 8*as.double(n)*m*25*4
  if (max(roots,fit) > limit)
    stop("polynomial CDF inversion exceeds the bounded plot workspace", call. = FALSE)
  batch <- if (5*roots+fit <= limit) B else 512L
  ry <- range(y[[1L]])
  yy <- seq(ry[1L]-.15*diff(ry),ry[2L]+.15*diff(ry),length.out=25L)
  recipe <- bws[c("degree","regtype","basis","bernstein.basis","cxkertype","cykertype")]
  local.constant <- identical(bws$regtype,"lc") || isTRUE(bws$degree == 0L)
  if (local.constant) recipe$cxkerorder <- bws$cxkerorder
  # LC and LL fix their own degree and basis in the public constructor.
  if (bws$regtype != "lp") recipe[c("basis", "degree", "bernstein.basis")] <- NULL
  recipe$bwtype <- bws$type
  h <- vapply(c("y","x"),function(k).npcdhat_physical_bandwidth(bws,k),numeric(1L))
  power <- c(2, if (local.constant) bws$cxkerorder else 2*ceiling((bws$degree+1)/2))
  wide <- h * 2^(1/power)
  ratio <- NULL
  if (bws$type == "fixed") {
    pilots <- list(wide)
  } else {
    wide <- ceiling(wide)
    if (any(h != round(h)) || any(wide >= n | wide <= h))
      stop("wider quantile neighbour counts exceed the available donor ranks",call.=FALSE)
    ratio <- (wide/h)^power - 1
    pilots <- list(c(wide[1L],h[2L]), c(h[1L],wide[2L]))
  }
  job <- list(x=x,y=y,recipe=recipe,ex=grid[rep(seq_len(m),each=length(yy)),,drop=FALSE],
      ey=y[rep(1L,length(yy)*m),,drop=FALSE],h=h,wide=pilots,ratio=ratio)
  job$ey[[1L]] <- rep(yy,m)
  wider <- lapply(pilots,function(h) .np_plot_quantile_polynomial_bw(job,h))
  observed <- .np_plot_quantile_polynomial_correct(job,bws,wider,seq_len(n))
  center <- observed$center
  reduced <- .np_plot_quantile_polynomial_reduce(B,job,center,length(yy),batch)
  se <- reduced$se
  mx <- reduced$maximum
  support <- c(-Inf,Inf)
  mu <- matrix(center,length(yy),m)
  scopes <- if(band=="all") c("pointwise","simultaneous","bonferroni") else band
  one <- function(scope) {
    cut <- if(scope=="simultaneous")
      rep(unname(quantile(apply(mx,1L,max),1-alpha,type=1)),m)
    else apply(mx,2L,quantile,probs=1-alpha/(if(scope=="bonferroni")m else 1L),names=FALSE,type=1)
    radius <- matrix(rep(cut,each=length(yy))*se+observed$allowance,length(yy),m)
    lapply(tau,function(t)t(.np_plot_quantile_parent_rows(yy,mu,mu-radius,mu+radius,t,support)))
  }
  resolution <- .np_band_resolution(B, rep("quantile",m), alpha,
    rep(TRUE,m), scopes, signed=FALSE)
  .np_band_resolution_warn(resolution)
  construction <- if (bws$cxkerorder > 2L) "higher-order-conditional-CDF-band-inversion"
    else if (local.constant) "local-constant-conditional-CDF-band-inversion"
    else "polynomial-conditional-CDF-band-inversion"
  inf <- list(resolution=resolution,construction=construction,calibration.method="cdf-inversion",
    law="inid",draws=B,target="conditional quantile",conditioning="selected bandwidths and polynomial degree",
    scope="displayed predictors and response grid within each quantile panel",coverage.status="experimental",
    settings=list(critical.components=list(parent=if (bws$cxkerorder > 2L) "refitted higher-order predictor CDF" else if (local.constant) "refitted local-constant CDF" else "refitted polynomial CDF",ordinates=yy,
      support=support,wide.bandwidth=if (bws$type=="fixed") pilots[[1L]] else pilots,
      neighbour.bias.ratios=ratio)))
  .np_plot_quantile_parent_pack(lapply(setNames(scopes,scopes),one),band,tau,m,inf)
}
