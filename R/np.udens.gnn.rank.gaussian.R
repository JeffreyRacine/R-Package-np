# Generalized-neighbour calculations on the real line. The selected rank is
# fixed, while perturbing the original observations changes its physical radius.
.np_udens_compact_rank_gaussian <- function(plan, alpha, B, bands) {
  x <- plan$sorted
  g <- plan$grid
  n <- length(x)
  k <- plan$rank
  span <- min(ceiling(sqrt(min(k, n-k))), k-1L, n-k)
  if (span < 1L)
    stop("the fitted density rank has no two-sided interior window", call.=FALSE)
  epa <- identical(plan$kernel, "epanechnikov")
  ones <- rep.int(1L, n)
  at.rank <- function(rank) {
    subplan <- plan
    subplan$rank <- rank
    if (epa) {
      moments <- .np_udens_epa_gnn_moments(subplan, ones)
      .np_udens_epa_intercept(moments[,1L], moments[,2L])
    } else .np_udens_uniform_nn_value(subplan, ones)
  }
  if (epa) {
    fit <- .np_udens_epa_gnn_moments(plan, ones, observed=TRUE)
    pilot <- .np_udens_epa_gnn_moments(plan, ones, scale=1/sqrt(2), observed=TRUE)
    mu <- fit$center
    original <- fit$original
    radius <- fit$radius
    gap <- abs(pilot$center-mu)
  } else {
    mu <- .np_udens_uniform_nn_value(plan, ones)
    original <- .np_udens_uniform_nn_value(plan, ones, corrected=FALSE)
    radius <- .np_marginal_nn_radius(x, g, k)
    gap <- abs(.np_udens_uniform_nn_value(plan, ones, scale=1/sqrt(2))-mu)
  }
  rank.slope <- (at.rank(k+span)-at.rank(k-span))/(2*span/n)
  factor <- matrix(0, length(g), n)
  for (i in seq_along(g)) {
    dist <- x-g[i]
    member <- abs(dist) <= radius[i]
    if (sum(member) != k)
      stop("generalized density rank sensitivity is unresolved at a tied distance", call.=FALSE)
    if (epa) {
      u <- dist/radius[i]/sqrt(5)
      inside <- abs(u)<1
      u[!inside] <- 0
      w <- (.75/sqrt(5))*(1-u^2)*inside
      mass <- sum(w)
      remaining <- mass-w
      if (any(!is.finite(remaining)) || any(remaining<=0))
        stop("unresolved compact density mass after observation deletion", call.=FALSE)
      # Deleting a donor outside the compact window changes only 1/n.
      leave <- rep.int(mu[i]*(n/(n-1L)), n)
      moment <- (sum(w*u)-(w*u)[inside])/remaining[inside]
      leave[inside] <- .np_udens_epa_intercept(moment,
                         (remaining[inside]/(n-1L))/radius[i])
      direct <- (n-1L)*(mu[i]-leave)
    } else {
      inside <- abs(dist)<radius[i]
      direct <- numeric(n)
      direct[inside] <- ((9-15*(dist[inside]/radius[i])^2)/8)/radius[i]
    }
    factor[i,] <- (direct-mean(direct)+rank.slope[i]*(k/n-member))/sqrt(n*(n-1))
  }
  # Draws follow the supplied data order, including when ranks divide the work.
  factor <- factor[,order(plan$order),drop=FALSE]
  se <- .np_plot_four_factor_se(factor)
  if (any(!is.finite(se)) || any(se<=0))
    stop("unresolved generalized density rank variation", call.=FALSE)
  joint <- any(bands!="pointwise")
  size <- length(unique(g))
  critical <- c(raw=0, standardized=0)
  if (joint) {
    draws <- .np_bias_process_draws(factor, B, "gaussian", NULL)
    peak <- function(z) unname(quantile(apply(abs(z),2L,max),1-alpha,type=1L))
    critical <- c(raw=peak(draws), standardized=peak(draws/se))
  }
  reference <- function(level) {
    if (epa) return(.np_udens_epa_reference(fit,pilot,n,k,level))
    outer(1/(2*radius), qbeta(c(level/2,1-level/2), k, n+1L-k))
  }
  guard <- function(level) {
    limits <- reference(level)
    pmax(mu-limits[,1L],limits[,2L]-mu)+gap
  }
  point <- pmax(qnorm(1-alpha/2)*se+gap,guard(alpha))
  widths <- list(pointwise=point)
  if (joint) {
    panel <- pmax(point,critical[["raw"]]+gap,critical[["standardized"]]*se+gap,guard(alpha/size))
    widths$simultaneous <- panel
    widths$bonferroni <- pmax(panel,qnorm(1-alpha/(2*size))*se+gap)
  }
  intervals <- lapply(widths[bands], function(v)
    array(c(mu-v,mu+v),c(length(g),2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  list(center=mu,original.center=original,se=se,bands=intervals,
       settings=list(construction="compact generalized-neighbour Gaussian density",
         correction=if(epa) "Epanechnikov local log-linear density" else "fourth-order uniform equivalent density",
         calibration="symmetric-sd", law="gaussian", alpha=alpha, B=if(joint) B else 0L,
         draws=if(joint) B else 0L, critical=critical,
         critical.units=c(raw="density",standardized="standard deviations"),
         support=plan$bounds,support.source="whole real line",rank.span=span,
         family="requested finite univariate density grid",
         endpoint.construction="fixed-radius deletion, local rank sensitivity, Gaussian maxima and density references"))
}
