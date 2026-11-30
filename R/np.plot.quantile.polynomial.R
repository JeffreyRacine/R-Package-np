# Hold both selected bandwidths and polynomial degree fixed in each pairs fit.
# The wider response bandwidth scales by sqrt(2); the predictor scaling also
# accounts for the leading even interior order of the local polynomial.
.np_plot_quantile_polynomial_bw <- function(job, h) {
  do.call(npcdistbw, c(list(xdat=job$x, ydat=job$y, bws=h,
    bwscaling=FALSE, bandwidth.compute=FALSE), job$recipe))
}

.np_plot_quantile_polynomial_fit <- function(job, bw, ix) {
  a <- .np_conditional_eval_selected(bw, job$x[ix,,drop=FALSE], job$y[ix,,drop=FALSE],
    job$ex, job$ey, cdf=TRUE, gradients=FALSE, categorical.effects=FALSE, se=FALSE)
  z <- as.numeric(a$condist)
  if (length(z)!=nrow(job$ex) || any(!is.finite(z)))
    stop("a native polynomial conditional CDF row is unavailable", call. = FALSE)
  z
}

.np_plot_quantile_polynomial_chunk <- function(size, job) {
  n <- nrow(job$x)
  counts <- .np_plot_lsq_counts(size,n,"inid",NULL)
  bw <- .np_plot_quantile_polynomial_bw(job,job$h)
  wide <- .np_plot_quantile_polynomial_bw(job,job$wide)
  vapply(seq_len(size), function(j) {
    ix <- rep(seq_len(n),counts[,j])
    2*.np_plot_quantile_polynomial_fit(job,bw,ix) - .np_plot_quantile_polynomial_fit(job,wide,ix)
  },numeric(nrow(job$ex)))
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
    progress.label="Resampling fitted conditional CDFs",job=job))
}

.np_plot_quantile_polynomial <- function(bws,x,y,grid,tau,B,alpha,band) {
  m <- nrow(grid)
  n <- nrow(x)
  if (8*(as.double(B)*m*25*5 + as.double(n)*m*25*4) > 128*1024^2)
    stop("polynomial CDF inversion exceeds the bounded plot workspace", call. = FALSE)
  ry <- range(y[[1L]])
  yy <- seq(ry[1L]-.15*diff(ry),ry[2L]+.15*diff(ry),length.out=25L)
  recipe <- bws[c("degree","regtype","basis","bernstein.basis","cxkertype","cykertype")]
  recipe$bwtype <- "fixed"
  h <- vapply(c("y","x"),function(k).npcdhat_physical_bandwidth(bws,k),numeric(1L))
  job <- list(x=x,y=y,recipe=recipe,ex=grid[rep(seq_len(m),each=length(yy)),,drop=FALSE],
      ey=y[rep(1L,length(yy)*m),,drop=FALSE],h=h,
      wide=h*c(sqrt(2),2^(1/(2*ceiling((bws$degree+1)/2)))))
  job$ey[[1L]] <- rep(yy,m)
  ix <- seq_len(n)
  main <- .np_plot_quantile_polynomial_fit(job,bws,ix)
  wide <- .np_plot_quantile_polynomial_fit(job,.np_plot_quantile_polynomial_bw(job,job$wide),ix)
  center <- 2*main-wide
  draws <- .np_plot_quantile_polynomial_draws(B,job)
  se <- apply(draws,1L,sd)
  if(any(!is.finite(se))) stop("nonfinite uncertainty for a polynomial conditional CDF",call.=FALSE)
  # Keep deterministic response ordinates in the inversion. Each predictor
  # must have at least one stochastic ordinate to calibrate its family.
  mx <- vapply(seq_len(m),function(i) {
    jj <- (i-1L)*length(yy)+seq_along(yy)
    pos <- jj[se[jj]>0]
    if(!length(pos)) stop("a predictor has no conditional CDF variation",call.=FALSE)
    apply(abs((draws[pos,,drop=FALSE]-center[pos])/se[pos]),2L,max)
  },numeric(B))
  support <- c(-Inf,Inf)
  mu <- matrix(center,length(yy),m)
  scopes <- if(band=="all") c("pointwise","simultaneous","bonferroni") else band
  one <- function(scope) {
    cut <- if(scope=="simultaneous")
      rep(unname(quantile(apply(mx,1L,max),1-alpha,type=1)),m)
    else apply(mx,2L,quantile,probs=1-alpha/(if(scope=="bonferroni")m else 1L),names=FALSE,type=1)
    radius <- matrix(rep(cut,each=length(yy))*se+abs(main-wide),length(yy),m)
    lapply(tau,function(t)t(.np_plot_quantile_parent_rows(yy,mu,mu-radius,mu+radius,t,support)))
  }
  inf <- list(construction="polynomial-conditional-CDF-band-inversion",calibration.method="cdf-inversion",
    law="inid",draws=B,target="conditional quantile",conditioning="selected bandwidths and polynomial degree",
    scope="displayed predictors and response grid within each quantile panel",coverage.status="experimental",
    settings=list(critical.components=list(parent="refitted polynomial CDF",ordinates=yy,
      support=support,wide.bandwidth=job$wide)))
  .np_plot_quantile_parent_pack(lapply(setNames(scopes,scopes),one),band,tau,m,inf)
}
