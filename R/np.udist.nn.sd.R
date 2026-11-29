# Positive bootstrap estimation errors determine the lower confidence limit.
# The two one-sided scales need not agree even when the marginal SD is finite.
.np_udist_nn_sd_intervals <- function(draws, mu, pilot, edges, alpha, bands, size, envelope=TRUE) {
  ngrid <- length(mu)
  B <- ncol(draws)
  lower.scale <- upper.scale <- point.cut <- bonf.cut <- numeric(ngrid)
  pivot.max <- numeric(B)
  if (envelope) raw.max <- numeric(B)
  for (i in which(!edges)) {
    root <- draws[i, ]-mu[i]
    positive <- sqrt(2*mean(pmax(root,0)^2))
    negative <- sqrt(2*mean(pmin(root,0)^2))
    if (!all(is.finite(c(positive,negative))) || min(positive,negative)<=0)
      stop("nearest-pairs CDF envelope has an unresolved one-sided interior scale",call.=FALSE)
    pivot <- pmax(root/positive,-root/negative)
    pivot.max <- pmax(pivot.max,pivot)
    if (envelope) raw.max <- pmax(raw.max,abs(root))
    cut <- quantile(pivot,c(1-alpha,1-alpha/size),type=1L,names=FALSE)
    lower.scale[i] <- positive
    upper.scale[i] <- negative
    point.cut[i] <- cut[1L]
    bonf.cut[i] <- cut[2L]
  }
  joint.cut <- unname(quantile(pivot.max,1-alpha,type=1L))
  point <- cbind(mu-lower.scale*point.cut,mu+upper.scale*point.cut)
  raw <- NULL
  if (envelope) {
    raw <- unname(quantile(raw.max,1-alpha,type=1L))
    point[,1L] <- point[,1L]+pmin(0,pilot-mu)
    point[,2L] <- point[,2L]+pmax(0,pilot-mu)
    joint <- cbind(pmin(point[,1L],mu-joint.cut*lower.scale,mu-raw,pilot-raw),
                   pmax(point[,2L],mu+joint.cut*upper.scale,mu+raw,pilot+raw))
  } else {
    joint <- cbind(pmin(point[,1L],mu-joint.cut*lower.scale),
                   pmax(point[,2L],mu+joint.cut*upper.scale))
  }
  bonf <- cbind(pmin(joint[,1L],mu-bonf.cut*lower.scale),
                pmax(joint[,2L],mu+bonf.cut*upper.scale))
  as.interval <- function(z) {
    if (any(edges)) z[edges, ] <- cbind(mu[edges],mu[edges])
    array(z,c(ngrid,2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha)))
  }
  list(intervals=lapply(list(pointwise=point,simultaneous=joint,bonferroni=bonf)[bands],as.interval),
       critical=joint.cut,raw.critical=raw)
}

.np_udist_nn_sd <- function(state, grid, alpha, B, bands, normal) {
  if (!is.data.frame(grid) || !identical(names(grid),names(state$x)) || !nrow(grid) ||
      !is.numeric(grid[[1L]]) || any(!is.finite(grid[[1L]])) ||
      (!is.null(state$bounds) && any(grid[[1L]]<state$bounds[1L] | grid[[1L]]>state$bounds[2L])))
    stop("invalid nearest-pairs CDF target",call.=FALSE)
  B <- .np_plot_gaussian_integer(B,"nearest-pairs CDF draws")
  if (B<2L || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=.5)
    stop("invalid nearest-pairs CDF count or confidence level",call.=FALSE)
  t <- grid[[1L]]
  edges <- t %in% state$bounds
  size <- length(unique(t[!edges]))
  space <- .np_marginal_nn_workspace(state$n,length(t),B)
  plan <- list(sorted=state$x[[1L]][state$order], order=state$order, grid=t,
               kernel=state$kernel,rank=state$rank,ann=state$ann,bounds=state$bounds)
  ones <- rep.int(1L,state$n)
  mu <- .np_udist_nn_pairs_value(plan,ones,observed=TRUE)
  original <- .np_udist_nn_pairs_value(plan,ones,corrected=FALSE,observed=TRUE)
  se <- numeric(length(t))
  if (size) {
    draws <- .np_marginal_nn_pairs_draws(plan,B,space)
    se <- apply(draws,1L,sd)
    if (any(!is.finite(se)) || any(se[!edges]<=0))
      stop("nearest-pairs CDF has unresolved interior variation",call.=FALSE)
  }
  common <- list(construction="nearest-neighbour CDF pairs standard errors", corrected=TRUE,
    law="inid",alpha=alpha,B=B,draws=if(size) B else 0L,bwtype=state$type,
    structural.endpoints=which(edges),stochastic.family.size=size,per.process.bytes=space$budget,
    bandwidth.procedure=list(rule="fitted neighbour count, recomputed physical radii in each pairs draw"))
  if (normal) {
    # The plot reducer constructs the normal endpoints directly from this SD.
    common$calibration <- "normal-quantile"
    return(list(center=mu,original.center=original,se=se,intervals=list(),settings=common))
  }
  pilot <- .np_udist_nn_pairs_value(plan,ones,scale=1/sqrt(2),observed=TRUE)
  if (!size) draws <- matrix(0,0L,1L)
  result <- .np_udist_nn_sd_intervals(draws,mu,pilot,edges,alpha,bands,size)
  common$calibration <- "tail-envelope"
  common$critical <- result$critical
  common$critical.units <- "one-sided root scales"
  common$raw.critical <- result$raw.critical
  common$raw.critical.units <- "CDF"
  common$endpoint.construction <- "inverted one-sided bootstrap errors, pilot displacement, and raw grid maximum"
  resolution <- if (size) .np_band_resolution(B,rep("CDF",size),alpha,rep(TRUE,size),bands)
  list(center=mu,original.center=original,se=se,intervals=result$intervals,
       resolution=resolution,settings=common)
}
