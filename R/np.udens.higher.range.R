# Dimensionless bounds for the six native signed density kernels, rounded
# outwards after evaluating zero, the support limits, and every stationary
# point in squared distance. The stationary-point test checks this table.
.np_udens_signed_range <- function(kernel, order) {
  i <- match(order, c(4L,6L,8L))
  if (identical(kernel, "gaussian"))
    c(c(-.03274718,-.06812440,-.09987039)[i],c(.59841343,.74801678,.87268624)[i])
  else c(c(-.11978936,-.18968172,-.25471005)[i],c(.62889412,.91713726,1.20374265)[i])
}

.np_udens_range_prepare <- function(bws, x, center, method, law, calibration, band) {
  if (inherits(bws,"bandwidth") && bws$type %in% c("adaptive_nn","generalized_nn") &&
      is.data.frame(x) && ncol(x)==1L && identical(method,"asymptotic") &&
      identical(center,"bias-corrected") && is.null(calibration) &&
      (!identical(band,"pmzsd") || (identical(bws$type,"adaptive_nn") &&
        bws$ckerbound %in% c("none","fixed") && identical(bws$ckertype,"uniform"))) &&
      bws$ckertype %in% c("gaussian","epanechnikov","uniform","beta") && isTRUE(bws$ckerorder==2L) &&
      ((bws$ckerbound %in% c("fixed","range") && any(is.finite(c(bws$ckerlb,bws$ckerub)))) ||
       (identical(bws$ckerbound,"none") && bws$ckertype!="beta")))
    return(.np_udens_nn_gaussian_prepare(bws,x))
  if (inherits(bws,"bandwidth") && bws$type %in% c("adaptive_nn","generalized_nn") &&
      is.data.frame(x) && ((ncol(x)==2L && (all(vapply(x,is.numeric,logical(1))) ||
      sum(vapply(x,is.factor,logical(1)))==1L)) || .np_udens_nn_factor_profile(bws,x,"symmetric-sd")) &&
      identical(center,"bias-corrected") && identical(method,"asymptotic") && is.null(calibration) &&
      band %in% c("pointwise","simultaneous","bonferroni","all"))
    return(.np_udens_joint_nn_state(bws,x,"gaussian","symmetric-sd",mixed=any(vapply(x,is.factor,logical(1)))))
  if (is.data.frame(x) && (ncol(x)==2L ||
      .np_udens_two_continuous_profile(bws, x, method, law, calibration) ||
      (ncol(x)==1L && inherits(bws,"bandwidth") && identical(bws$type,"fixed") &&
       isTRUE(bws$ckerorder==2L))))
    return(.np_udens_profile_prepare(bws,x,center,method,law,calibration,band))
  if (!identical(center,"bias-corrected") || !(method %in% c("asymptotic","bootstrap")) ||
      (method == "bootstrap" && (!identical(law,"inid") || !identical(calibration,"pairs-percentile"))) ||
      (method == "asymptotic" && !is.null(calibration)) || identical(band,"pmzsd") ||
      !inherits(bws,"bandwidth") || !identical(bws$type,"fixed") || !identical(bws$ckerbound,"none") ||
      !bws$ckertype %in% c("gaussian","epanechnikov") || !bws$ckerorder %in% c(4L,6L,8L) ||
      !is.data.frame(x) || ncol(x)!=1L || !is.numeric(x[[1L]]) || nrow(x)<3L || any(!is.finite(x[[1L]])))
    stop("pilot-range requires scalar unbounded fixed Gaussian or Epanechnikov order 4, 6 or 8, with corrected Gaussian bands or iid percentiles",call.=FALSE)
  h <- .np_physical_bandwidth(bws)
  if (length(h)!=1L || !is.finite(h) || h<=0) stop("invalid pilot-range physical bandwidth",call.=FALSE)
  mult <- 2^(bws$ckerorder/2)
  r <- .np_udens_signed_range(bws$ckertype,bws$ckerorder)
  span <- diff(r)*(mult+1/sqrt(2))/((mult-1)*h)
  make <- function(scale) kbandwidth.numeric(bw=h*scale,bwscaling=FALSE,bwtype="fixed",
    ckertype=bws$ckertype,ckerorder=bws$ckerorder,nobs=nrow(x),xdati=untangle(x),xnames=names(x))
  list(x=x,n=nrow(x),kernels=lapply(c(1,sqrt(2),1/sqrt(2),.5),make),mult=mult,span=span,
       higher.density=TRUE,plot.law=if(method=="bootstrap") "inid" else "gaussian",
       plot.calibration=if(method=="bootstrap") "pairs-percentile" else "symmetric-sd")
}

.np_udens_range_inference <- function(state, grid, alpha, B, bands) {
  if (!is.data.frame(grid) || !nrow(grid) || !identical(names(grid),names(state$x)) ||
      !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])) || length(alpha)!=1L ||
      !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid higher-order density targets or confidence level",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"pilot-range draws")
  if (B<2L) stop("pilot-range requires at least two draws",call.=FALSE)
  n <- state$n; m <- nrow(grid); family <- length(unique(grid[[1L]]))
  gaussian <- identical(state$plot.law,"gaussian")
  simulate <- !gaussian || any(bands!="pointwise")
  base <- 8*(12*as.double(m) + if(simulate) 12*as.double(B)+8*as.double(n)*min(B,128L) else 0)
  per.row <- 8*(18*as.double(n)+if(simulate) 12*as.double(B) else 0)
  tile <- as.integer(min(m,128L,floor((256*1024^2-base)/per.row)))
  if (!is.finite(tile) || tile<1L) stop("pilot-range exceeds 256 MiB per process",call.=FALSE)
  if (simulate) {
    start <- get(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
    .np_bias_replay_check(state$plot.law,1L,m>tile,retained=FALSE,seed=start)
  }
  stop.state <- NULL; mult <- state$mult
  prob <- c(alpha/(2*family),alpha/2,1-alpha/2,1-alpha/(2*family))
  original <- mu <- pilot <- level <- se <- numeric(m)
  main.cuts <- matrix(0,m,4L); aux.cuts <- matrix(0,m,2L)
  peak <- aux.peak <- if (simulate) numeric(B) else 0
  for (i in seq.int(1L,m,by=tile)) {
    ii <- seq.int(i,min(m,i+tile-1L)); g <- grid[ii,,drop=FALSE]; size <- length(ii)
    donor <- function(k) .np_plot_density_matrix(state$kernels[[k]],state$x,g,"normal")
    a <- donor(1L); mid <- donor(3L)
    original[ii] <- rowMeans(a)
    main <- (mult*a-donor(2L))/(mult-1)
    aux <- (mult*donor(4L)-mid)/(mult-1)
    pilot[ii] <- rowMeans((mult*mid-a)/(mult-1))
    mu[ii] <- rowMeans(main); level[ii] <- rowMeans(aux)
    main <- main-mu[ii]; aux <- aux-level[ii]
    se[ii] <- sqrt(rowSums(main^2)/(n*(as.double(n)-1)))
    aux.se <- sqrt(rowSums(aux^2)/(n*(as.double(n)-1)))
    if (any(!is.finite(c(mu[ii],level[ii],pilot[ii],se[ii],aux.se))))
      stop("nonfinite higher-order density donor calculation",call.=FALSE)
    if (gaussian) {
      main.cuts[ii,] <- mu[ii]+outer(se[ii],qnorm(prob))
      aux.cuts[ii,] <- level[ii]+outer(aux.se,qnorm(prob[2:3]))
    }
    if (simulate) {
      factor <- rbind(main,aux)/(if(gaussian) sqrt(n*(as.double(n)-1)) else n)
      roots <- .np_bias_stream(start,.np_bias_process_draws(factor,B,state$plot.law,1L))
      if (!is.null(stop.state) && !identical(roots$end,stop.state))
        stop("higher-order density process replay did not preserve the selected draws",call.=FALSE)
      stop.state <- roots$end
      z <- roots$value[seq_len(size),,drop=FALSE]
      v <- roots$value[size+seq_len(size),,drop=FALSE]
      peak <- pmax(peak,apply(abs(z),2L,max)); aux.peak <- pmax(aux.peak,apply(abs(v),2L,max))
      if (!gaussian) for (j in seq_len(size)) {
        main.cuts[ii[j],] <- mu[ii[j]]+quantile(z[j,],prob,type=1L,names=FALSE)
        aux.cuts[ii[j],] <- level[ii[j]]+quantile(v[j,],prob[2:3],type=1L,names=FALSE)
      }
    }
  }
  if (simulate) assign(".Random.seed",stop.state,.GlobalEnv)
  raw <- unname(quantile(peak,1-alpha,type=1L))
  aux.raw <- unname(quantile(aux.peak,1-alpha,type=1L))
  bern <- sqrt(2*log(4/alpha))*se + 7*state$span*log(4/alpha)/(3*(n-1))
  point <- cbind(pmin(pmin(mu,main.cuts[,2L])+pmin(0,pilot-mu),mu-bern,aux.cuts[,1L]),
                 pmax(pmax(mu,main.cuts[,3L])+pmax(0,pilot-mu),mu+bern,aux.cuts[,2L]))
  joint <- cbind(pmin(point[,1L],mu-raw,pilot-raw,level-aux.raw),
                 pmax(point[,2L],mu+raw,pilot+raw,level+aux.raw))
  bon <- cbind(pmin(joint[,1L],main.cuts[,1L]),pmax(joint[,2L],main.cuts[,4L]))
  ints <- lapply(list(pointwise=point,simultaneous=joint,bonferroni=bon)[bands],function(v) {
    if (gaussian) {half <- pmax(mu-v[,1L],v[,2L]-mu);v <- cbind(mu-half,mu+half)}
    array(v,c(m,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha)))
  })
  resolution <- if (!gaussian) .np_marginal_nn_resolution(B,family,alpha,bands,"density")
    else if (simulate) .np_band_resolution(B,rep("density",family),alpha,rep(TRUE,family),bands)
  list(center=mu,original.center=original,se=se,bands=ints,intervals=ints,resolution=resolution,
    settings=list(construction="higher-order signed density with a half-bandwidth pilot",corrected=TRUE,
       calibration=state$plot.calibration,law=state$plot.law,alpha=alpha,B=B,draws=if(simulate) B else 0L,
       critical=raw,critical.units="density",pilot.critical=aux.raw,stochastic.family.size=family,
       endpoint.construction="bounded signed main donors, observed pilot displacement and a paired half-bandwidth density process"))
}
