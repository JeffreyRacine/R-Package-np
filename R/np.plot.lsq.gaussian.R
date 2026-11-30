# The intercept and its derivative with respect to donor frequencies. Removing
# one occurrence from the training fit reproduces the fitted check-loss owner.
.np_plot_lsq_linear_derivative <- function(x, y, h, leave.one.out=FALSE, local.constant=FALSE) {
  u <- outer(x,x,function(at,donor) (donor-at)/h)
  kernel <- exp(-0.5*u^2)
  weights <- kernel
  if (leave.one.out) diag(weights) <- diag(weights)-1
  mass <- rowSums(weights)
  if (local.constant) {
    if (any(!is.finite(mass) | mass <= 0))
      stop("the fitted Gaussian shift requires positive local-constant mass", call.=FALSE)
    H <- weights / mass
    value <- drop(H %*% y)
    residual <- matrix(y,length(y),length(y),byrow=TRUE) - value
    return(list(value=value, H=H, derivative=(kernel / mass) * residual))
  }
  first <- rowSums(weights*u)
  second <- rowSums(weights*u^2)
  det <- mass*second-first^2
  if (any(!is.finite(det) | mass<=0 | det<=128*.Machine$double.eps*abs(mass*second)))
    stop("the fitted Gaussian shift requires identified local-linear rows",call.=FALSE)
  row <- (second-first*u)/det
  H <- weights*row
  value <- drop(H%*%y)
  slope <- (mass*drop((weights*u)%*%y)-first*drop(weights%*%y))/det
  residual <- matrix(y,length(y),length(y),byrow=TRUE)-value-u*slope
  list(value=value, H=H, derivative=kernel*row*residual)
}

.np_plot_lsq_native_leave <- function(bws, x) {
  reg <- bws[["reg.bws", exact=TRUE]]
  frame <- data.frame(x)
  names(frame) <- reg[["xnames", exact=TRUE]]
  native <- npreghat(bws=reg, txdat=frame, output="matrix", leave.one.out=TRUE)
  ridge <- attr(native,"ridge.used",exact=TRUE)
  n <- length(x)
  if (!identical(dim(native),c(n,n)) || length(ridge)!=n || any(!is.finite(ridge) | ridge != 0))
    stop("the polynomial Gaussian shift requires zero ridge on every fitted leave-one-out row",call.=FALSE)
  attributes(native) <- list(dim=dim(native))
  native
}

# For local constants the normalized fitted row is the frequency derivative
# multiplier, except that leave-one-out removes one copy of the target donor.
.np_plot_lsq_constant_leave <- function(bws, x, responses, h) {
  native <- .np_plot_lsq_native_leave(bws, x)
  value <- native %*% responses
  kernel <- bws[["reg.bws", exact=TRUE]][["ckertype", exact=TRUE]]
  n <- length(x)
  dy <- ds <- matrix(0, n, n)
  for (i in seq_len(n)) {
    u <- (x - x[i]) / h
    # A fixed-bandwidth evaluation-centered normalization is constant
    # across donors. The comparison below certifies its cancellation.
    weights <- switch(kernel, gaussian=exp(-.5*u^2),
                      epanechnikov=pmax(0, 1-u^2/5),
                      uniform=as.numeric(abs(u) < 1))
    weights[i] <- 0
    mass <- sum(weights)
    if (!is.finite(mass) || mass <= 0)
      stop("the local-constant fitted shift has zero leave-one-out kernel mass", call.=FALSE)
    row <- weights / mass
    if (any(!is.finite(native[i,])) || max(abs(native[i,] - row)) > 1e-10 * (1 + max(row)))
      stop("the local-constant fitted shift does not reproduce the fitted leave-one-out row", call.=FALSE)
    row[i] <- 1 / mass
    dy[i,] <- row * (responses[,1L] - value[i,1L])
    ds[i,] <- row * (responses[,2L] - value[i,2L])
  }
  list(response=list(value=value[,1L], derivative=dy),
       scale=list(value=value[,2L], derivative=ds))
}

.np_plot_lsq_polynomial_leave <- function(bws, x, responses, h, degree) {
  native <- .np_plot_lsq_native_leave(bws, x)
  n <- length(x)
  value <- native %*% responses
  dy <- ds <- matrix(0,n,n)
  # A nonsingular unregularized polynomial fit is invariant to the fitted
  # basis. Certify the full row before using this local coordinate system.
  for (i in seq_len(n)) {
    u <- (x-x[i])/h
    design <- outer(u,0:degree,"^")
    kernel <- exp(-.5*u^2)
    weights <- kernel
    weights[i] <- 0
    fac <- qr(design*sqrt(weights))
    R <- qr.R(fac)
    if (fac$rank != degree+1L || rcond(R) < sqrt(.Machine$double.eps))
      stop("the fitted polynomial Gaussian shift has an unidentified leave-one-out row",call.=FALSE)
    intercept <- as.numeric(fac$pivot==1L)
    coeff <- backsolve(R,forwardsolve(t(R),intercept))
    local <- drop(design[,fac$pivot,drop=FALSE]%*%coeff)*kernel
    # The fit removes one copy of donor i. Its frequency derivative uses
    # the original kernel at i, including when the fitted weight is zero.
    compare <- local
    compare[i] <- 0
    if(max(abs(native[i,]-compare))>1e-10*(1+max(abs(compare))))
      stop("the polynomial Gaussian shift does not reproduce the fitted leave-one-out row",call.=FALSE)
    model <- qr.coef(fac,responses*sqrt(weights))
    residual <- responses-design%*%model
    dy[i,] <- local*residual[,1L]
    ds[i,] <- local*residual[,2L]
  }
  list(response=list(value=value[,1L],derivative=dy),
       scale=list(value=value[,2L],H=native,derivative=ds))
}

# Project frequency derivatives onto the requested final rows. This avoids
# composing two n-by-n derivative matrices to form a full pilot Jacobian.
.np_plot_lsq_gaussian_factor <- function(bws, x, y, W, child, child.se) {
  n <- length(y)
  h <- bws$reg.bws$bandwidth$x
  a <- qnorm(bws$delta)
  sigma <- as.numeric(bws[["scale",exact=TRUE]])
  supplied <- identical(bws[["scale.type",exact=TRUE]],"supplied")
  if (!supplied) {
    hs <- .np_plot_lsq_pilot_bandwidths(bws)
    mu <- .np_plot_lsq_linear_derivative(x,y,hs[1L])
    residual <- y-mu$value
    vv <- .np_plot_lsq_linear_derivative(x,residual^2,hs[2L])
    if (any(abs(vv$value)<=128*.Machine$double.eps*max(abs(vv$value))))
      stop("the variance pilot is at its nondifferentiable scale boundary",call.=FALSE)
    sigma <- .nplsqreg_finalize_scale_pilot(vv$value,residual)
    if (max(abs(sigma-bws$scale))>1e-8*max(1,sigma))
      stop("the Gaussian calculation does not reproduce the fitted scale",call.=FALSE)
    project.scale <- function(rows) {
      positive <- vv$value>0
      mult <- sweep(rows[,positive,drop=FALSE],2L,2*sigma[positive],"/")
      ans <- mult%*%vv$derivative[positive,,drop=FALSE] -
        sweep(mult%*%vv$H[positive,,drop=FALSE],2L,2*residual,"*")%*%mu$derivative
      if (any(!positive)) {
        rms <- sqrt(mean(residual^2))
        d.rms <- (residual^2-rms^2-2*drop(crossprod(residual,mu$derivative)))/(2*rms*n)
        ans <- ans + rowSums(rows[,!positive,drop=FALSE]) %o% (sqrt(.Machine$double.eps)*d.rms)
      }
      ans
    }
  }
  if (bws$reg.bws$ckertype %in% c("epanechnikov", "uniform") || bws$reg.bws$ckerbound=="fixed") {
    leave <- .np_plot_lsq_constant_leave(bws, x, cbind(y,sigma), h)
    leave.y <- leave$response
    leave.s <- leave$scale
  } else if (identical(as.integer(bws$degree.engine),2L)) {
    leave <- .np_plot_lsq_polynomial_leave(bws,x,cbind(y,sigma),h,2L)
    leave.y <- leave$response
    leave.s <- leave$scale
  } else {
    local.constant <- identical(as.integer(bws$degree.engine), 0L)
    leave.y <- .np_plot_lsq_linear_derivative(x,y,h,TRUE,local.constant)
    leave.s <- .np_plot_lsq_linear_derivative(x,sigma,h,TRUE,local.constant)
  }
  error <- y-leave.y$value-a*leave.s$value
  loss <- mean(error*(bws$tau-(error<0)))
  if (abs(loss-bws$objective)>1e-8*(1+abs(bws$objective)))
    stop("the Gaussian calculation does not reproduce fitted quantile check loss",call.=FALSE)
  bounds <- .np_plot_lsq_shift_bounds(bws)
  profiled <- .np_plot_lsq_shift_minimum(y-leave.y$value,leave.s$value,rep(1L,n),bws$tau)
  if (pnorm(profiled)<=bounds[1L] || pnorm(profiled)>=bounds[2L])
    stop("the fitted quantile shift reached its search boundary",call.=FALSE)
  smooth <- .9*min(sd(error),stats::IQR(error)/1.349)*n^(-1/5)
  if (!is.finite(smooth) || smooth<=0)
    stop("the fitted-shift residual score has no positive smoothing scale",call.=FALSE)
  score <- bws$tau-pnorm(-error/smooth)
  density <- dnorm(error/smooth)/smooth
  jacobian <- sum(leave.s$value^2*density)
  if (!is.finite(jacobian) || jacobian<=0)
    stop("the fitted shift has no positive score derivative",call.=FALSE)
  k <- leave.s$value*density
  weight <- score-a*k
  d.shift <- leave.s$value*score - drop(crossprod(k,leave.y$derivative)) +
    drop(crossprod(weight,leave.s$derivative))
  if (!supplied)
    d.shift <- d.shift + drop(project.scale(crossprod(weight,leave.s$H)))
  pilot <- drop(W%*%sigma) %o% (d.shift/jacobian)
  if (!supplied) pilot <- pilot + a*project.scale(W)
  pilot <- pilot-rowMeans(pilot)
  norm <- sqrt(rowSums(child^2))
  if (any(!is.finite(norm) | norm<=0))
    stop("the Gaussian fitted-shift calculation requires positive regression variance",call.=FALSE)
  list(factor=child*(child.se/norm)+pilot,score.bandwidth=smooth,jacobian=jacobian)
}

.np_plot_lsq_gaussian_band <- function(bws,x,y,W,factor,child.se,center,original,alpha,band,draws,interval) {
  joint <- .np_plot_lsq_gaussian_factor(bws,x,y,W,factor,child.se)
  se <- sqrt(rowSums(joint$factor^2))
  if(any(!is.finite(se) | se<=0))
    stop("the Gaussian fitted-shift calculation requires positive joint variance",call.=FALSE)
  m <- length(se)
  scopes <- if(band=="all") c("pointwise","simultaneous","bonferroni") else band
  sensitivity <- if (identical(interval,"smoothing-envelope")) abs(center-original) else 0
  radius <- function(scope) {
    cut <- if(scope=="simultaneous"){
      sample <- .np_plot_quantile_score_draws(draws,joint$factor/se,"gaussian",NULL)
      unname(quantile(apply(sample,1L,max),1-alpha,type=1))
    } else qnorm(1-alpha/(2*(if(scope=="bonferroni") m else 1L)))
    half <- cut*se + sensitivity
    cbind(lower=half,upper=half,center=center)
  }
  limits <- lapply(setNames(scopes,scopes),radius)
  list(err=limits[[if (band=="all")"simultaneous"else band]],
       all.err=lapply(limits,function(z)z[,1:2,drop=FALSE]),se=se,
       inference=list(construction="location-scale-Gaussian-profile",calibration.method=if (identical(interval,"smoothing-envelope")) interval else "Gaussian maximum and normal quantiles",
         law="gaussian",se=se,draws=if("simultaneous"%in%scopes)draws else 0L,
         scope="displayed predictors for one quantile and one target",coverage.status="experimental",
         conditioning=if (identical(bws[["scale.type",exact=TRUE]],"supplied"))
           "selected bandwidths and degree; supplied scale fixed and shift profiled"
         else "selected bandwidths and degree; both scale pilots and the profiled shift contribute",
         settings=list(critical.components=list(score.bandwidth=joint$score.bandwidth,
             shift.jacobian=joint$jacobian,smoothing.sensitivity=abs(center-original)))))
}
