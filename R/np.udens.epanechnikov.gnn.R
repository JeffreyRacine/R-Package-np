# Epanechnikov kernel tilted by exp(s * u), with u in [-1,1].
# Near zero the moment series avoids cancellation in the analytic integral.
.np_udens_epa_tilt_moments <- function(s) {
  small <- s < .75
  log.mass <- mean <- numeric(length(s))
  if (any(small)) {
    u <- s[small]; term <- mass <- rep.int(1,length(u)); slope <- numeric(length(u))
    for (j in seq_len(9L)) {
      a <- 2*j
      moment <- 3/((a+1)*(a+3))
      slope <- slope + moment*term*u/(a-1)
      term <- term*u^2/(a*(a-1))
      mass <- mass + moment*term
    }
    log.mass[small] <- log(mass)
    mean[small] <- slope/mass
  }
  if (any(!small)) {
    u <- s[!small]; e <- exp(-2*u)
    denominator <- (u-1)+(u+1)*e
    log.mass[!small] <- log(1.5)+u+log(denominator)-3*log(u)
    mean[!small] <- u*(1-e)/denominator-3/u
  }
  list(log.mass=log.mass,mean=mean)
}

.np_udens_epa_intercept <- function(moment, original) {
  target <- abs(moment)
  if (any(!is.finite(target)) || any(target>=1) || any(!is.finite(original)) || any(original<=0))
    stop("Epanechnikov local likelihood has no finite interior tilt",call.=FALSE)
  # The first moment is strictly increasing. Its root is bracketed for
  # every interior target by zero and 4/(1-target).
  lower <- numeric(length(target)); upper <- 4/(1-target)
  for (j in seq_len(45L)) {
    mid <- (lower+upper)/2
    up <- .np_udens_epa_tilt_moments(mid)$mean >= target
    upper[up] <- mid[up]; lower[!up] <- mid[!up]
  }
  m <- .np_udens_epa_tilt_moments((lower+upper)/2)
  result <- exp(log(original)-m$log.mass)
  if (any(abs(m$mean-target)>2e-12) || any(!is.finite(result)) || any(result<=0))
    stop("Epanechnikov local likelihood is not numerically resolved",call.=FALSE)
  result
}

.np_udens_epa_gnn_moments <- function(plan, counts, scale=1, observed=FALSE) {
  counts <- counts[plan$order]; keep <- counts>0L
  x <- plan$sorted[keep]; weights <- counts[keep]
  n <- sum(weights)
  radius <- scale*.np_marginal_nn_radius(rep.int(x,weights),plan$grid,plan$rank)
  if (any(!is.finite(radius)) || any(radius<=0))
    stop("Epanechnikov local likelihood requires positive physical radii",call.=FALSE)
  # Zero the excluded elements before evaluating the polynomial.
  u <- outer(plan$grid,x,function(t,xi) xi-t)/radius/sqrt(5)
  inside <- abs(u)<1
  u[!inside] <- 0
  kernel <- (.75/sqrt(5))*(1-u^2)*inside
  mass <- drop(kernel %*% weights)
  if (any(!is.finite(mass)) || any(mass<=0))
    stop("Epanechnikov local likelihood requires positive kernel mass",call.=FALSE)
  moment <- drop((kernel*u) %*% weights)/mass
  original <- (mass/n)/radius
  if (!observed) return(cbind(moment,original))
  equivalent <- ((45-150*u^2+105*u^4)/(32*sqrt(5)))*inside/radius
  signed <- drop(equivalent %*% weights)/n
  list(center=.np_udens_epa_intercept(moment,original),original=original,
       signed=signed,signed.se=sqrt(drop(((equivalent-signed)^2) %*% weights)/(n*(n-1))),radius=radius)
}

.np_udens_epa_gnn_block <- function(task,plan) {
  m <- length(plan$grid)
  moments <- vapply(seq_len(task$bsz),function(i)
    .np_udens_epa_gnn_moments(plan,task$value[,i]),matrix(0,m,2L))
  t(matrix(.np_udens_epa_intercept(as.vector(moments[,1L,]),as.vector(moments[,2L,])),
           m,task$bsz))
}

.np_udens_epa_reference <- function(fit, pilot, n, rank, alpha) {
  half <- qnorm(1-alpha/2)*fit$signed.se + abs(pilot$signed-fit$signed)
  probability <- qbeta(c(alpha/2,1-alpha/2),rank,n+1-rank)
  cbind(pmin(fit$signed-half,probability[1L]/(2*fit$radius)),
        pmax(fit$signed+half,probability[2L]/(2*fit$radius)))
}

