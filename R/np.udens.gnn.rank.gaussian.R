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

# Covariance of two normalized translates and dilations of (3-u^2) phi(u)/2.
# Integrating their product is an expectation under another Gaussian density.
.np_udens_gnn_kernel_factor <- function(grid, radius) {
  m <- length(grid)
  gram <- matrix(0, m, m)
  squared.integral <- 27 / (32 * sqrt(pi))
  for (i in seq_len(m)) {
    scale <- pmax(radius[i], radius)
    ri <- radius[i] / scale
    rj <- radius / scale
    hyp <- sqrt(ri^2 + rj^2)
    delta <- grid[i] - grid
    distance <- delta / scale
    overflow <- !is.finite(delta)
    if (any(overflow))
      distance[overflow] <- grid[i]/scale[overflow] - grid[overflow]/scale[overflow]
    z <- distance / hyp
    density <- dnorm(z)
    active <- which(density > 0)
    u <- (ri/hyp)[active]
    v <- (rj/hyp)[active]
    a <- -z[active]*u
    b <- z[active]*v
    a2 <- a^2 + v^2
    b2 <- b^2 + u^2
    paired <- u*v
    moment <- 9 - 3*(a2+b2) + a2*b2 + 4*a*b*paired + 2*paired^2
    gram[i,active] <- sqrt(paired)*density[active]*moment/(4*squared.integral)
  }
  dec <- eigen(gram, symmetric=TRUE)
  rounding <- 32*.Machine$double.eps*m*max(dec$values)
  if (min(dec$values) < -rounding)
    stop("Gaussian equivalent-kernel covariance is not positive semidefinite",call.=FALSE)
  tcrossprod(sweep(dec$vectors,2L,sqrt(pmax(0,dec$values)),`*`),dec$vectors)
}

.np_udens_gnn_logquad_gaussian <- function(plan,alpha,B,bands) {
  g <- plan$grid
  n <- length(plan$sorted)
  k <- plan$rank
  ones <- rep.int(1L,n)
  fit <- .np_udens_gaussian_nn_value(plan,ones,components=TRUE)
  mu <- fit$quadratic
  pilot <- .np_udens_gaussian_nn_value(plan,ones,scale=1/sqrt(2))
  gap <- abs(mu-pilot)
  radius <- .np_marginal_nn_radius(plan$sorted,g,k)
  # Leading relative variance in the homogeneous interior is 2 int L^2 / k.
  se <- mu * sqrt(27/(16*sqrt(pi)*k))
  if (any(!is.finite(se)) || any(se<=0))
    stop("unresolved Gaussian generalized-neighbour log-density scale",call.=FALSE)
  unique.grid <- sort(unique(g))
  size <- length(unique.grid)
  joint <- any(bands!="pointwise")
  critical <- c(raw=0,standardized=0)
  if (joint) {
    bytes <- 8*(14*as.double(size)^2 + 7*as.double(size)*B + 12*n + 12*length(g))
    if (!is.finite(bytes) || bytes>256*1024^2)
      stop("Gaussian equivalent-kernel process exceeds the 256 MiB workspace",call.=FALSE)
    at <- match(unique.grid,g)
    factor <- .np_udens_gnn_kernel_factor(unique.grid,radius[at])
    z <- .np_bias_process_draws(factor,B,"gaussian",NULL)
    peak <- function(v) unname(quantile(apply(abs(v),2L,max),1-alpha,type=1L))
    critical <- c(raw=peak(z*se[at]),standardized=peak(z))
  }
  guard <- function(level) {
    p <- qbeta(c(level/2,1-level/2), k,n+1L-k)
    pmax(mu-pmin((.5*p[1L])/radius,fit$linear),pmax((.5*p[2L])/radius,fit$linear)-mu)+gap
  }
  point <- pmax(qnorm(1-alpha/2)*se+gap,guard(alpha))
  widths <- list(pointwise=point)
  if (joint) {
    panel <- pmax(point,critical[["raw"]]+gap,critical[["standardized"]]*se+gap,guard(alpha/size))
    widths$simultaneous <- panel
    widths$bonferroni <- pmax(panel,qnorm(1-alpha/(2*size))*se+gap)
  }
  intervals <- lapply(widths[bands],function(v)
    array(c(mu-v,mu+v),c(length(g),2L,1L),dimnames=list(NULL,c("lower","upper"),as.character(alpha))))
  list(center=mu,original.center=fit$original,se=se,bands=intervals,
       settings=list(construction="Gaussian generalized-neighbour density",
         correction="Gaussian local log-quadratic density", calibration="symmetric-sd", law="gaussian",
         alpha=alpha,B=if(joint) B else 0L,draws=if(joint) B else 0L,critical=critical,
         critical.units=c(raw="density",standardized="standard deviations"),
         support=plan$bounds,support.source="whole real line",family="requested finite univariate density grid",
         endpoint.construction="local equivalent-kernel working scale, Gaussian maxima, local probability content and pilot displacement"))
}
