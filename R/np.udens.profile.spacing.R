# Fixed joint density. At a fixed profile, an enclosed continuous probability
# divided by physical window volume describes a local average density.
.np_udens_two_continuous_profile <- function(bws, x, method, law, calibration) {
  is.data.frame(x) && ncol(x) == 3L && identical(bws$type, "fixed") &&
    ((identical(method, "asymptotic") && is.null(calibration)) ||
     (identical(method, "bootstrap") && identical(law, "inid") &&
      isTRUE(calibration %in% c("pairs-percentile", "symmetric-sd", "asymmetric-sd")))) &&
    sum(vapply(x, is.numeric, logical(1))) == 2L &&
    sum(vapply(x, is.factor, logical(1))) == 1L &&
    (if (identical(bws$ckertype, "beta")) identical(bws$ckerbound, "fixed")
     else identical(bws$ckerbound, "none"))
}

.np_udens_profile_prepare <- function(bws,x,center,method,law,calibration,band,two.scales=FALSE) {
  numeric.col <- vapply(x,is.numeric,logical(1))
  gaussian <- identical(method,"asymptotic") && is.null(calibration)
  pairs <- identical(method,"bootstrap") && isTRUE(law %in% c("inid","fixed","geom")) && isTRUE(calibration %in% c("pairs-percentile","symmetric-sd","asymmetric-sd"))
  beta <- identical(bws$ckertype,"beta")
  literal <- identical(band,"pmzsd")
  literal.pairs <- literal && identical(method,"bootstrap") && identical(law,"inid") && is.null(calibration)
  if (!identical(center,"bias-corrected") || !(gaussian || pairs || literal.pairs) ||
      (literal && !((gaussian || literal.pairs) && is.data.frame(x) && ncol(x)==1L && isTRUE(numeric.col[[1L]]) &&
                    !beta && (identical(bws$ckerbound,"none") ||
                     (bws$ckerbound %in% c("fixed","range") &&
                      length(bws$ckerlb)==1L && length(bws$ckerub)==1L &&
                      is.finite(bws$ckerlb) && is.finite(bws$ckerub))))) ||
      !inherits(bws,"bandwidth") || !identical(bws$type,"fixed") || !is.data.frame(x) ||
      !(ncol(x) %in% 1:2 || .np_udens_two_continuous_profile(bws, x, method, law, calibration)) ||
      (ncol(x)==1L && !(gaussian || identical(law,"inid") || two.scales)) || !any(numeric.col) || anyNA(x) ||
      !all(numeric.col | vapply(x,is.factor,logical(1))) ||
      !all(vapply(x[numeric.col],function(v) all(is.finite(v)),logical(1))) ||
      !bws$ckerbound %in% (if(beta) c("fixed","range") else c("none","fixed","range")) || !isTRUE(bws$ckerorder==2L) ||
      !bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta"))
    stop("pilot-range requires one or two fixed-bandwidth coordinates, a supported second-order continuous density and corrected Gaussian or paired bands",call.=FALSE)
  lower <- bws$ckerlb[numeric.col]
  upper <- bws$ckerub[numeric.col]
  if (length(lower)!=sum(numeric.col) || length(upper)!=sum(numeric.col) ||
      anyNA(c(lower,upper)) || any(lower>=upper))
    stop("invalid fitted bounds for joint density",call.=FALSE)
  h <- .np_physical_bandwidth(bws)
  if (any(!is.finite(h)) || any(h[numeric.col]<=0))
    stop("invalid joint density physical bandwidth",call.=FALSE)
  cat.col <- which(!numeric.col)
  groups <- if (length(cat.col)) split(seq_len(nrow(x)),x[[cat.col]],drop=FALSE) else list(seq_len(nrow(x)))
  if (min(lengths(groups))<6L) stop("joint density needs at least six observations per declared profile",call.=FALSE)
  near.pool <- FALSE
  if (length(cat.col)) {
    group <- x[[cat.col]]
    if ((!is.ordered(group) && !identical(bws$ukertype,"aitchisonaitken")) ||
        (is.ordered(group) && !identical(bws$okertype,"liracine")))
      stop("joint density profile kernel is unqualified",call.=FALSE)
    max.smoothing <- if (is.ordered(group)) 1 else 1-1/nlevels(group)
    near.pool <- abs(h[cat.col]-max.smoothing) <= max(npDiscUpperRelTol()*max.smoothing,16*.Machine$double.eps)
    if (is.ordered(group) && h[cat.col] >= 1)
      stop("joint density needs a finite ordered response kernel below unit smoothing",call.=FALSE)
  }
  if (beta) {
    limits <- Map(c,bws$ckerlb[numeric.col],bws$ckerub[numeric.col])
    if (any(vapply(seq_along(limits),function(j) {
      v<-x[[which(numeric.col)[j]]]; b<-limits[[j]]
      any(!is.finite(b)) || !is.finite(diff(b)) || diff(b)<=0 || any(v<=b[1L] | v>=b[2L])
    },logical(1)))) stop("joint beta density needs finite fitted bounds and interior observations",call.=FALSE)
  }
  # The native near-constant owner can differ from literal matrix rows.
  # Keep that capability on the ordinary fit and decline this new construction.
  if (identical(bws$ckertype,"gaussian") && npLogicalOption("np.largeh",TRUE)) {
    threshold <- sqrt(-2*log1p(-npFastpathTolerance("np.largeh.rel.tol",1e-3,0,.1)))
    if (any(vapply(x[numeric.col],function(v) diff(range(v)),0) <= h[numeric.col]*threshold))
      stop("near-constant Gaussian density requires a matching fitted donor",call.=FALSE)
  }
  scales <- lapply(groups,function(ids) {
    v<-vapply(x[ids,numeric.col,drop=FALSE],IQR,0)
    if(any(!is.finite(v)) || any(v<=0))stop("zero continuous scale in a density profile",call.=FALSE)
    v
  })
  make <- function(a) .np_retained_uniform_constructor(kbandwidth.numeric,
    bw=h*ifelse(numeric.col,sqrt(a),a), bwscaling=FALSE,bwtype="fixed",
    ckertype=bws$ckertype,ckerorder=2L,ckerbound=bws$ckerbound,ckerlb=bws$ckerlb,ckerub=bws$ckerub,
    ukertype=bws$ukertype,okertype=.np_density_okertype(bws$okertype),nobs=nrow(x),xdati=untangle(x),xnames=names(x))
  scalar.hull <- if (ncol(x)==1L && identical(bws$ckerbound,"range")) range(x[[1L]])
  normal.domain <- if (literal) quantile(x[[1L]],c(.1,.9),names=FALSE)
  list(x=x,normal.domain=normal.domain,groups=groups,scales=scales,scalar.hull=scalar.hull,numeric.col=numeric.col,cat.col=cat.col,n=nrow(x),
    lower=lower,upper=upper,half.line=xor(is.finite(lower),is.finite(upper)),
    empirical.bounds=identical(bws$ckerbound,"range"),kernels=lapply(if (literal || two.scales) c(1,.5) else c(1,.5,.25),make),
    profile.density=TRUE,near.pool=near.pool,plot.control.version=3L,plot.law=if(gaussian)"gaussian" else law,
    plot.calibration=if(literal)"normal-sd" else if(gaussian)"symmetric-sd" else calibration)
}

.np_udens_profile_window <- function(state,grid,alpha,time=NULL) {
  x <- state$x
  if (!is.data.frame(grid) || !nrow(grid) || !identical(names(grid),names(x)) || anyNA(grid) ||
      !all(vapply(seq_along(x),function(j) {
        if (state$numeric.col[j]) is.numeric(grid[[j]]) && all(is.finite(grid[[j]])) else
          is.factor(grid[[j]]) && identical(levels(x[[j]]),levels(grid[[j]])) &&
          identical(is.ordered(x[[j]]),is.ordered(grid[[j]]))
      },logical(1)))) stop("invalid joint density evaluation grid",call.=FALSE)
  xx <- as.matrix(x[state$numeric.col]); gg <- as.matrix(grid[state$numeric.col])
  if(any(sweep(gg,2L,state$lower,"<") | sweep(gg,2L,state$upper,">")))
    stop("density grid is outside the fitted support",call.=FALSE)
  scalar.hull <- state[["scalar.hull",exact=TRUE]]
  cats <- state$cat.col; n <- state$n
  group <- if(length(cats))as.integer(grid[[cats]]) else rep.int(1L,nrow(grid))
  result <- matrix(0,nrow(grid),2L)
  for (id in unique(group)) {
    at <- state$groups[[id]]; size <- length(at); scale <- state$scales[[id]]
    observations <- xx[at,,drop=FALSE]
    if (is.null(time)) {
      k <- max(3L,floor(sqrt(size)))
      tail <- if(length(cats)) alpha/4 else alpha/2
      fraction <- if(length(cats)) as.numeric(.np_orthant_count_limits(size,n,tail)) else c(1,1)
      prob <- qbeta(c(tail,1-tail),k,size-k+1L)*fraction
    } else {
      k <- max(3L,ceiling(sqrt(size)))
      minimum <- apply(observations,2L,min)
      maximum <- apply(observations,2L,max)
    }
    for (i in which(group==id)) {
      g <- gg[i,]
      delta <- abs(sweep(sweep(observations,2L,g,"-"),2L,scale,"/"))
      dist <- if(ncol(delta)==1L)delta[,1L] else pmax(delta[,1L],delta[,2L])
      r <- sort.int(dist,partial=k)[k]
      volume <- prod(pmin(state$upper,g+r*scale)-pmax(state$lower,g-r*scale))
      if(!is.finite(volume) || volume<=0)stop("undefined physical density reference volume",call.=FALSE)
      if (!is.null(time)) {
        # Count the full joint event in original row order, including the profile.
        member <- logical(n)
        member[at] <- dist<=r
        freq <- mean(member)
        group.mass <- vapply(time$groups,function(j)mean(member[j]),0.)
        cs <- c(0,cumsum(as.double(member)))
        windows <- (cs[time$index+time$span]-cs[time$index])/time$span
        half <- max(quantile(abs(windows-freq),1-alpha,type=1L,names=FALSE)*sqrt(time$span/(n-time$span)),
                    qt(1-alpha/2,7L)*sd(group.mass)/sqrt(8))
        prob <- c(if(any(g<=minimum | g>=maximum))0 else max(0,freq-half),min(1,freq+half))
      }
      result[i,] <- prob/volume
      if (state$empirical.bounds) {
        full.volume <- prod(2*r*scale)
        if (!is.finite(full.volume) || full.volume<=0)
          stop("undefined untruncated density reference volume",call.=FALSE)
        result[i,1L] <- prob[1L]/full.volume
        if (!is.null(scalar.hull) &&
            (g-r*scale<=scalar.hull[1L] || g+r*scale>=scalar.hull[2L]))
          result[i,1L] <- 0
      } else if (any(state$half.line & (g-r*scale<=state$lower | g+r*scale>=state$upper))) {
        # Window-average mass cannot establish a positive density on a support face.
        result[i,1L] <- 0
      }
    }
  }
  result
}

# Both iid and ordered pairs retain the fitted categorical pooling rule.
.np_udens_profile_donor <- function(kernel,x,grid,operator) {
  rows <- .np_plot_density_matrix(kernel,x,grid,operator)
  if (identical(kernel$ckertype,"beta")) return(rows)
  .np_plot_density_factor_weights(rows,kernel,x,grid,operator)
}

.np_udens_profile_inference <- function(state,grid,alpha,B,bands) {
  if(length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid density confidence probability",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"profile density draws")
  if(B<2L)stop("profile density needs at least two draws",call.=FALSE)
  domain <- state[["normal.domain",exact=TRUE]]
  literal <- !is.null(domain)
  if (literal) {
    if (!identical(bands,"pointwise") || !is.data.frame(grid) || !nrow(grid) ||
        !identical(names(grid),names(state$x)) || !is.numeric(grid[[1L]]) ||
        any(!is.finite(grid[[1L]])) || any(grid[[1L]]<domain[1L] | grid[[1L]]>domain[2L]))
      stop("fixed density normal-SD intervals require pointwise targets between the 10th and 90th sample percentiles; use xtrim=.1 for an interior plot",call.=FALSE)
  } else local <- .np_udens_profile_window(state,grid,alpha)
  n <- state$n; m <- nrow(grid); family <- nrow(unique(grid))
  gaussian <- identical(state$plot.law,"gaussian")
  paired.sd <- !gaussian && state$plot.calibration %in% c("symmetric-sd","asymmetric-sd")
  directional <- identical(state$plot.calibration,"asymmetric-sd")
  beta.profile <- paired.sd && ncol(state$x) == 3L &&
    identical(state$kernels[[1L]]$ckertype, "beta")
  raw.guard <- beta.profile || (directional && !length(state$cat.col))
  simulate <- !gaussian || any(bands!="pointwise")
  fixed <- 8*(20*as.double(m)+if(simulate) 10*as.double(B)+8*as.double(n)*min(B,128L) else 0)
  per <- 8*(18*as.double(n)+if(simulate) 12*as.double(B) else 0)
  tile <- as.integer(min(m,128L,floor((256*1024^2-fixed)/per)))
  if (!is.finite(tile) || tile<1L)stop("joint density workspace exceeds 256 MiB per process",call.=FALSE)
  if (simulate) {
    start <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    .np_bias_replay_check(state$plot.law,1L,m>tile,retained=FALSE,seed=start)
  }
  end <- NULL
  peak <- standard <- if(simulate)numeric(B) else 0
  mu <- original <- pilot <- se <- numeric(m)
  cuts <- matrix(0,m,4L)
  if (paired.sd) directions <- matrix(0,m,2L)
  prob <- c(alpha/(2*family),alpha/2,1-alpha/2,1-alpha/(2*family))
  for (i in seq.int(1L,m,by=tile)) {
    ii <- seq.int(i,min(m,i+tile-1L))
    g <- grid[ii,,drop=FALSE]; op <- rep("normal",ncol(g))
    donor <- function(kernel) .np_udens_profile_donor(kernel,state$x,g,op)
    original.rows <- donor(state$kernels[[1L]])
    mid <- donor(state$kernels[[2L]])
    A <- 2*mid-original.rows
    original[ii] <- rowMeans(original.rows);mu[ii] <- rowMeans(A)
    if (!literal) pilot[ii] <- rowMeans(2*donor(state$kernels[[3L]])-mid)
    F <- sweep(A,1L,mu[ii],"-")
    se[ii] <- sqrt(rowSums(F^2)/(n*(as.double(n)-1)))
    if (literal) {
      # Subtracting the computed row mean can leave roundoff even for identical donors.
      limits <- matrixStats::rowRanges(A, useNames = FALSE)
      if (any(!is.finite(mu[ii]) | !is.finite(se[ii]) | se[ii]<=0 |
              limits[, 1L] == limits[, 2L]))
        stop("fixed density normal-SD intervals require positive empirical donor variance at each requested target",call.=FALSE)
      if (gaussian) next
    }
    if(any(!is.finite(c(mu[ii],pilot[ii],se[ii]))))stop("nonfinite joint density donor",call.=FALSE)
    if(gaussian)cuts[ii,] <- outer(se[ii],qnorm(prob))
    if(simulate) {
      F <- F/(if(gaussian)sqrt(n*(as.double(n)-1)) else n)
      z <- .np_bias_stream(start,.np_bias_process_draws(F,B,state$plot.law,1L))
      if(!is.null(end) && !identical(z$end,end))stop("joint density grid count streams diverged",call.=FALSE)
      end <- z$end; Z <- z$value
      if (literal) {
        se[ii] <- .np_plot_bootstrap_col_sds(t(Z))
        if (any(!is.finite(se[ii]) | se[ii]<=0))
          stop("fixed density normal-SD intervals require positive bootstrap variance at each requested target",call.=FALSE)
        next
      }
      if (paired.sd) {
        pair <- .np_plot_ordered_pairs_sd(Z,alpha,family,directional,TRUE,"joint density")
        se[ii] <- pair$se
        cuts[ii,1:2] <- pair$cuts
        directions[ii,] <- pair$scales
        standard <- pmax(standard,pair$maximum)
        if (raw.guard) peak <- pmax(peak,apply(abs(Z),2L,max))
      } else {
        peak <- pmax(peak,apply(abs(Z),2L,max))
        moving <- which(se[ii]>0)
        if(length(moving))standard <- pmax(standard,apply(abs(Z[moving,,drop=FALSE]/se[ii[moving]]),2L,max))
        if(!gaussian) for(j in seq_along(ii))cuts[ii[j],] <- quantile(Z[j,],prob,type=1L,names=FALSE)
      }
    }
  }
  if(simulate)assign(".Random.seed",end,.GlobalEnv)
  if (literal)
    return(list(center=mu,original.center=original,se=se,bands=list(),resolution=NULL,
      settings=list(construction="fixed scalar density with a two-scale signed donor",corrected=TRUE,
                    calibration="normal-sd",law=state$plot.law,alpha=alpha,B=B,draws=if (gaussian) 0L else B,
                    stochastic.family.size=family,endpoint.construction=if (gaussian)
                      "pointwise normal quantile with the empirical signed-donor SE" else
                      "pointwise normal quantile with the iid pairs-bootstrap SD")))
  raw <- quantile(peak,1-alpha,type=1L,names=FALSE)
  crit <- quantile(standard,1-alpha,type=1L,names=FALSE)
  if (paired.sd) {
    l <- directions[,1L]; u <- directions[,2L]
    lower <- pmin(mu,pilot); upper <- pmax(mu,pilot)
    bounds <- function(lo,hi) {
      if (directional) return(cbind(lo,hi))
      half <- pmax(mu-lo,hi-mu)
      cbind(mu-half,mu+half)
    }
    point <- bounds(pmin(lower-cuts[,1L]*l,local[,1L]),pmax(upper+cuts[,1L]*u,local[,2L]))
    joint <- bounds(pmin(point[,1L],lower-pmax(crit*l,raw)),pmax(point[,2L],upper+pmax(crit*u,raw)))
    bon <- bounds(pmin(joint[,1L],lower-cuts[,2L]*l),pmax(joint[,2L],upper+cuts[,2L]*u))
  } else {
    point <- cbind(pmin(mu+pmin(0,cuts[,2L])+pmin(0,pilot-mu),local[,1L]),
                   pmax(mu+pmax(0,cuts[,3L])+pmax(0,pilot-mu),local[,2L]))
    hw <- pmax(raw,crit*se)
    joint <- cbind(pmin(point[,1L],pmin(mu,pilot)-hw),pmax(point[,2L],pmax(mu,pilot)+hw))
    bon <- cbind(pmin(joint[,1L],mu+cuts[,1L]),pmax(joint[,2L],mu+cuts[,4L]))
  }
  ints <- lapply(list(pointwise=point,simultaneous=joint,bonferroni=bon)[bands],function(v) {
    if(gaussian){half<-pmax(mu-v[,1L],v[,2L]-mu);v<-cbind(mu-half,mu+half)}
    array(v,c(m,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha)))
  })
  resolution <- if((gaussian || paired.sd) && simulate).np_band_resolution(B,rep("density",family),alpha,rep(TRUE,family),bands)
                else if(!gaussian).np_marginal_nn_resolution(B,family,alpha,bands,"density")
  list(center=mu,original.center=original,se=se,bands=ints,intervals=ints,resolution=resolution,
    settings=list(construction=if(ncol(state$x)==1L) "fixed scalar density with a local spacing reference" else "fixed joint density with a local profile probability per volume",corrected=TRUE,
      calibration=state$plot.calibration,law=state$plot.law,alpha=alpha,B=B,draws=if(simulate)B else 0L,
      critical=if (paired.sd) crit else raw,critical.units=if (paired.sd) "standardized paired deviations" else "joint density",standardized.critical=crit,stochastic.family.size=family,
      endpoint.construction=if (beta.profile) "paired SD with local volume, pilot displacement and joint raw and standardized maxima" else if (paired.sd && raw.guard) "directional pairs, pilot displacement, local volume and raw and standardized maxima" else if (paired.sd) "standardized pairs, pilot displacement and local probability per volume" else "signed donor process, scale sensitivity, local probability per volume and joint raw and standardized maxima"))
}
