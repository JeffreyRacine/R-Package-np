# A paired-process CDF and an empirical lower-orthant reference use the same
# observations. The binomial calculation is exact for a fixed threshold.
.np_udist_orthant_prepare <- function(bws, x, center, method, law, calibration) {
  if (!identical(center,"bias-corrected") || !identical(method,"bootstrap") ||
      !identical(law,"inid") || !identical(calibration,"pairs-percentile"))
    stop("orthant-envelope requires corrected iid percentile bands", call. = FALSE)
  numeric.coordinate <- vapply(x, is.numeric, logical(1))
  ordered.coordinate <- vapply(x, is.ordered, logical(1))
  if (!inherits(bws,"dbandwidth") || !identical(bws$type,"fixed") ||
      !is.data.frame(x) || ncol(x)!=2L || !any(numeric.coordinate) ||
      !all(numeric.coordinate | ordered.coordinate) || anyNA(x) ||
      !isTRUE(bws$ckerorder==2L) || !bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta"))
    stop("orthant-envelope requires two ordered or continuous coordinates, at least one continuous, and fixed second-order smoothing", call. = FALSE)
  lo <- bws[["ckerlb",exact=TRUE]]; hi <- bws[["ckerub",exact=TRUE]]
  lo <- lo[numeric.coordinate]; hi <- hi[numeric.coordinate]
  beta <- identical(bws$ckertype,"beta")
  if (if (beta) !identical(bws$ckerbound,"fixed") || length(lo)!=sum(numeric.coordinate) ||
      length(hi)!=length(lo) || any(!is.finite(c(lo,hi))) || any(hi<=lo)
      else any(is.finite(c(lo,hi))) || !identical(bws$ckerbound,"none"))
    stop("orthant-envelope supports unbounded radial kernels or beta on known finite support",call.=FALSE)
  h <- .np_physical_bandwidth(bws)
  make <- function(multiplier) .np_retained_uniform_constructor(kbandwidth.numeric,
    bw=h*ifelse(numeric.coordinate,sqrt(multiplier),multiplier), bwscaling=FALSE, bwtype="fixed",
    ckertype=bws$ckertype,ckerorder=bws$ckerorder,ckerbound=bws$ckerbound,ckerlb=bws$ckerlb,ckerub=bws$ckerub,
    ukertype=bws$ukertype,okertype=.np_density_okertype(bws$okertype),nobs=nrow(x),
    xdati=untangle(x),xnames=names(x))
  list(x=x,n=nrow(x),kernels=lapply(c(1,.5,.25),make),beta=beta,lower=lo,upper=hi,
       numeric.coordinate=numeric.coordinate,orthant=TRUE,plot.law="inid",plot.calibration="pairs-percentile")
}

.np_orthant_count_limits <- function(count, n, tail) {
  l <- numeric(length(count)); u <- rep.int(1,length(count))
  j <- count>0; l[j] <- qbeta(tail,count[j],n-count[j]+1)
  j <- count<n; u[j] <- qbeta(1-tail,count[j]+1,n-count[j])
  cbind(l,u)
}

.np_udist_orthant_inference <- function(state, grid, alpha, B, bands) {
  x <- state$x; n <- state$n; m <- nrow(grid)
  if (!is.data.frame(grid) || !m || !identical(names(grid),names(x)) || anyNA(grid) ||
      any(!vapply(seq_along(x),function(j) if (is.numeric(x[[j]])) is.numeric(grid[[j]]) &&
        all(is.finite(grid[[j]])) else is.ordered(grid[[j]]) && identical(levels(grid[[j]]),levels(x[[j]])),logical(1))) ||
      length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid orthant-envelope target, level or confidence probability",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"orthant-envelope draws")
  if (B<2) stop("orthant-envelope requires at least two draws",call.=FALSE)
  fixed.zero <- rep(FALSE,m); fixed.one <- rep(TRUE,m); k <- 0L
  for (j in seq_along(x)) {
    if (state$numeric.coordinate[j]) {
      k <- k+1L
      if (state$beta) {
        if (any(grid[[j]]<state$lower[k] | grid[[j]]>state$upper[k]))
          stop("orthant-envelope targets must lie within the declared beta support",call.=FALSE)
        fixed.zero <- fixed.zero | grid[[j]]==state$lower[k]
        fixed.one <- fixed.one & grid[[j]]==state$upper[k]
      } else fixed.one[] <- FALSE
    } else fixed.one <- fixed.one & as.integer(grid[[j]])==nlevels(x[[j]])
  }
  edges <- fixed.zero | fixed.one
  size <- nrow(unique(grid[!edges,,drop=FALSE]))
  # Tile targets and replay the identical count stream so no grid-by-B
  # or full grid-by-sample arrays are needed. Keep one raw maximum per draw.
  cap <- 256*1024^2
  base <- 8*(12*as.double(B)+8*as.double(n)*min(128,B)+20*m)
  per.row <- 8*(16*as.double(n)+8*as.double(B))
  tile <- as.integer(min(128,m,floor((cap-base)/per.row)))
  if (!is.finite(tile) || tile<1L) stop("orthant-envelope workspace exceeds 256 MiB per process",call.=FALSE)
  if (size) {
    start <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
    .np_bias_replay_check("inid",1L,m>tile,retained=FALSE,seed=start)
    end <- NULL
  }
  mu <- orig <- se <- pilot <- numeric(m); counts <- integer(m)
  cuts <- matrix(0,4L,m); maxima <- numeric(B)
  prob <- c(alpha/(2*max(1L,size)),alpha/2,1-alpha/2,1-alpha/(2*max(1L,size)))
  op <- rep.int("integral",ncol(x))
  for (i in seq.int(1L,m,by=tile)) {
    ii <- seq.int(i,min(m,i+tile-1L)); g <- grid[ii,,drop=FALSE]
    donor <- function(b) .np_plot_density_factor_weights(.np_plot_density_matrix(b,x,g,op),b,x,g,op)
    first <- donor(state$kernels[[1L]]); mid <- donor(state$kernels[[2L]])
    A <- 2*mid-first
    orig[ii] <- rowMeans(first); mu[ii] <- rowMeans(A)
    pilot[ii] <- rowMeans(2*donor(state$kernels[[3L]])-mid)
    counts[ii] <- vapply(seq_len(nrow(g)),function(v) {
      hit <- rep(TRUE,n)
      for (j in seq_along(x)) hit <- hit & x[[j]] <= g[[j]][v]
      sum(hit)
    },integer(1))
    F <- (A-mu[ii])/n
    se[ii] <- sqrt(rowSums(F^2)*n/(n-1))
    if (any(!is.finite(c(mu[ii],pilot[ii],se[ii])))) stop("nonfinite orthant-envelope donor",call.=FALSE)
    jj <- which(!edges[ii])
    if (length(jj)) {
      stream <- .np_bias_stream(start,.np_bias_process_draws(F[jj,,drop=FALSE],B,"inid",1L))
      if (!is.null(end) && !identical(end,stream$end)) stop("orthant-envelope count stream mismatch",call.=FALSE)
      end <- stream$end; Z <- stream$value
      maxima <- pmax(maxima,apply(abs(Z),2L,max))
      cuts[,ii[jj]] <- vapply(seq_along(jj),function(j) mu[ii[jj[j]]]+
        quantile(Z[j, ],prob,type=1L,names=FALSE),numeric(4L))
    }
  }
  if (size) assign(".Random.seed",end,envir=.GlobalEnv)
  mu[edges] <- pilot[edges] <- as.numeric(fixed.one[edges]); se[edges] <- 0
  cuts[,edges] <- rep(mu[edges],each=4L)
  raw <- unname(quantile(maxima,1-alpha,type=1L))
  cp <- .np_orthant_count_limits(counts,n,alpha/2)
  # Zero observed variation is legitimate in an empty orthant. Its count
  # interval then supplies a positive upper endpoint unless support is exact.
  ints <- .np_marginal_nn_pairs_limits(mu,pilot,cuts,raw,bands,alpha,cp,edges)
  if ("bonferroni" %in% bands && size) {
    ci <- .np_orthant_count_limits(counts,n,alpha/(2*size)); a <- !edges
    ints$bonferroni[a,1L,1L] <- pmin(ints$bonferroni[a,1L,1L],ci[a,1L])
    ints$bonferroni[a,2L,1L] <- pmax(ints$bonferroni[a,2L,1L],ci[a,2L])
  }
  list(center=mu,original.center=orig,se=se,intervals=ints,
    resolution=.np_marginal_nn_resolution(B,size,alpha,bands,"CDF"),
    settings=list(construction="mixed lower-orthant CDF envelope",corrected=TRUE,calibration="pairs-percentile",
      law="inid",B=B,draws=if(size)B else 0L,alpha=alpha,critical=raw,critical.units="CDF",
      structural.endpoints=which(edges),sample.size=n,stochastic.family.size=size,
      endpoint.construction="signed pairs percentiles with exact-binomial marginal reference and raw process maximum"))
}
