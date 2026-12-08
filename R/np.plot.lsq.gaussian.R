.np_plot_lsq_gaussian_eligible <- function(bws, gradients) {
  reg <- bws[["reg.bws", exact=TRUE]]
  degree <- as.integer(bws[["degree.engine", exact=TRUE]])
  kernel <- reg[["ckertype", exact=TRUE]]
  tau <- bws[["tau", exact=TRUE]]
  supplied <- identical(bws[["scale.type", exact=TRUE]], "supplied")
  if (reg$type != "fixed" || reg$ckerorder != 2L || tau < .25 || tau > .75 ||
      length(degree) != 1L || is.na(degree) || degree < 0L) return(FALSE)
  if (degree >= 2L && !(identical(reg$basis,"glp") && isTRUE(reg$bernstein.basis)))
    return(FALSE)
  if (identical(reg$ckerbound, "none")) {
    if (kernel == "gaussian") return(degree < 2L || tau == .5)
    return(degree == 0L && supplied &&
           (kernel == "epanechnikov" ||
            (kernel == "uniform" && !gradients && tau %in% c(.25,.5,.75))))
  }
  if (degree > 2L || !identical(reg$ckerbound, "fixed") || length(reg$ckerlb) != 1L ||
      length(reg$ckerub) != 1L || !is.finite(reg$ckerlb) || !is.finite(reg$ckerub))
    return(FALSE)
  switch(kernel,
    gaussian = supplied || tau == .5,
    epanechnikov = supplied && (degree == 0L || (degree == 1L && tau %in% c(.25,.5,.75))),
    uniform = degree == 0L && !gradients && (supplied || tau == .5),
    FALSE)
}

.np_plot_lsq_kernel_weights <- function(u, kernel) {
  switch(kernel, gaussian=exp(-0.5*u^2), epanechnikov=pmax(0*u,1-u^2/5),
         uniform=1*(abs(u)<1), stop("unsupported fitted-shift kernel",call.=FALSE))
}

# The intercept and its derivative with respect to donor frequencies. Removing
# one occurrence from the training fit reproduces the fitted check-loss owner.
.np_plot_lsq_linear_derivative <- function(x, y, h, leave.one.out=FALSE, local.constant=FALSE, ckertype="gaussian",
                                            rows=seq_along(x), flat=FALSE, delete.case=FALSE) {
  u <- outer(x[rows],x,function(at,donor) (donor-at)/h)
  kernel <- if (flat) matrix(1, nrow(u), ncol(u)) else .np_plot_lsq_kernel_weights(u, ckertype)
  weights <- kernel
  if (leave.one.out) weights[cbind(seq_along(rows), rows)] <- 0
  mass <- rowSums(weights)
  if (local.constant) {
    if (any(!is.finite(mass) | mass <= 0))
      .np_bias_unavailable("the fitted Gaussian shift requires positive local-constant mass", "identification")
    H <- weights / mass
    value <- drop(H %*% y)
    residual <- matrix(y,length(rows),length(y),byrow=TRUE) - value
    # A sampling deletion cannot put a validation case into its own fit.
    # Varying its multiplicity in a pairs draw can add a second copy.
    influence <- if (delete.case) H else kernel / mass
    return(list(value=value, H=H, derivative=influence * residual))
  }
  first <- rowSums(weights*u)
  second <- rowSums(weights*u^2)
  det <- mass*second-first^2
  if (any(!is.finite(det) | mass<=0 | det<=128*.Machine$double.eps*abs(mass*second)))
    .np_bias_unavailable("the fitted Gaussian shift requires identified local-linear rows", "identification")
  row <- (second-first*u)/det
  H <- weights*row
  value <- drop(H%*%y)
  slope <- (mass*drop((weights*u)%*%y)-first*drop(weights%*%y))/det
  residual <- matrix(y,length(rows),length(y),byrow=TRUE)-value-u*slope
  list(value=value, H=H, derivative=kernel*row*residual)
}

.np_plot_lsq_native_training <- function(reg, x, leave.one.out) {
  frame <- data.frame(x)
  names(frame) <- reg[["xnames", exact=TRUE]]
  native <- npreghat(bws=reg, txdat=frame, output="matrix", leave.one.out=leave.one.out)
  ridge <- attr(native,"ridge.used",exact=TRUE)
  n <- length(x)
  if (!identical(dim(native),c(n,n)) || length(ridge)!=n || any(!is.finite(ridge) | ridge != 0))
    .np_bias_unavailable("the fitted shift requires zero ridge on every requested training row","deleted shift")
  attributes(native) <- list(dim=dim(native))
  native
}

# For local constants the normalized fitted row is the frequency derivative
# multiplier, except that leave-one-out removes one copy of the target donor.
.np_plot_lsq_constant_leave <- function(bws, x, responses, h) {
  native <- .np_plot_lsq_native_training(bws[["reg.bws", exact=TRUE]], x, TRUE)
  value <- native %*% responses
  kernel <- bws[["reg.bws", exact=TRUE]][["ckertype", exact=TRUE]]
  n <- length(x)
  dy <- ds <- matrix(0, n, n)
  for (i in seq_len(n)) {
    u <- (x - x[i]) / h
    # A fixed-bandwidth evaluation-centered normalization is constant
    # across donors. The comparison below certifies its cancellation.
    weights <- .np_plot_lsq_kernel_weights(u, kernel)
    weights[i] <- 0
    mass <- sum(weights)
    if (!is.finite(mass) || mass <= 0)
      .np_bias_unavailable("the local-constant fitted shift has zero leave-one-out kernel mass", "identification")
    row <- weights / mass
    if (any(!is.finite(native[i,])) || max(abs(native[i,] - row)) > 1e-10 * (1 + max(row)))
      .np_bias_unavailable("the local-constant fitted shift does not reproduce the fitted leave-one-out row", "reproduction")
    row[i] <- 1 / mass
    dy[i,] <- row * (responses[,1L] - value[i,1L])
    ds[i,] <- row * (responses[,2L] - value[i,2L])
  }
  list(response=list(value=value[,1L], derivative=dy),
       scale=list(value=value[,2L], H=native, derivative=ds))
}

.np_plot_lsq_polynomial_leave <- function(bws, x, responses, h, degree) {
  native <- .np_plot_lsq_native_training(bws[["reg.bws", exact=TRUE]], x, TRUE)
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
      .np_bias_unavailable("the fitted polynomial Gaussian shift has an unidentified leave-one-out row", "identification")
    intercept <- as.numeric(fac$pivot==1L)
    coeff <- backsolve(R,forwardsolve(t(R),intercept))
    local <- drop(design[,fac$pivot,drop=FALSE]%*%coeff)*kernel
    # The fit removes one copy of donor i. Its frequency derivative uses
    # the original kernel at i, including when the fitted weight is zero.
    compare <- local
    compare[i] <- 0
    if(max(abs(native[i,]-compare))>1e-10*(1+max(abs(compare))))
      .np_bias_unavailable("the polynomial Gaussian shift does not reproduce the fitted leave-one-out row", "reproduction")
    model <- qr.coef(fac,responses*sqrt(weights))
    residual <- responses-design%*%model
    dy[i,] <- local*residual[,1L]
    ds[i,] <- local*residual[,2L]
  }
  list(response=list(value=value[,1L],derivative=dy),
       scale=list(value=value[,2L],H=native,derivative=ds))
}

.np_plot_lsq_verify_linear <- function(reg, x, rows, leave.one.out) {
  native <- .np_plot_lsq_native_training(reg, x, leave.one.out)
  for (i in seq_along(x)) {
    row <- rows[i,]
    if (any(!is.finite(row)) || any(!is.finite(native[i,])) ||
        max(abs(native[i,]-row)) > 1e-10*(1+max(abs(row))))
      .np_bias_unavailable("local-linear shift does not reproduce the fitted training row", "reproduction")
  }
}

# Project frequency derivatives onto the requested final rows. This avoids
# composing two n-by-n derivative matrices to form a full pilot Jacobian.
.np_plot_lsq_block_polynomial <- function(bws, reserved=0, limit=128*1024^2) {
  reg <- bws[["reg.bws", exact=TRUE]]
  length(bws$degree.engine) == 1L &&
    (bws$degree.engine >= 2L || 24*8*as.double(length(bws$scale))^2 + reserved > limit) &&
    identical(reg$ckertype, "gaussian") && identical(reg$ckerbound, "none") &&
    identical(reg$type, "fixed")
}

# Accumulate the two contractions of the deleted-fit derivative and the
# scale hat row. Only a block of native hat rows is materialized at a time.
.np_plot_lsq_deleted_projection <- function(reg, frame, response, k, weight, delete.case=FALSE) {
  x <- frame[[1L]]
  n <- length(x)
  degree <- as.integer(reg$degree.engine)
  h <- reg$bandwidth$x
  design <- if (degree == 0L) matrix(1,n,1L) else cbind(1, sqrt(n)*stats::poly(x, degree))
  derivative <- scale.row <- numeric(n)
  for (first in seq.int(1L, n, by=32L)) {
    ii <- seq.int(first, min(n, first+31L))
    H <- .npreghat_exact_lp_apply_from_regression_core(
      reg, frame, matrix(numeric(), n, 0L), degree=degree, basis=reg$basis.engine,
      bernstein.basis=reg$bernstein.basis.engine, return.hat=TRUE, leave.one.out=TRUE, fold.rows=ii)
    ridge <- attr(H, "ridge.used", exact=TRUE)
    if (length(ridge) != length(ii) || any(!is.finite(ridge) | ridge != 0))
      .np_bias_unavailable("the fitted shift requires zero ridge on every deleted training row","deleted shift")
    scale.row <- scale.row + drop(crossprod(weight[ii], H))
    for (j in seq_along(ii)) {
      i <- ii[j]
      kernel <- exp(-0.5*((x-x[i])/h)^2)
      sw <- sqrt(kernel)
      sw[i] <- 0
      fac <- qr(design*sw)
      R <- qr.R(fac)
      if (fac$rank != ncol(design) || rcond(R) < sqrt(.Machine$double.eps))
        .np_bias_unavailable("the fitted polynomial shift has an unidentified deleted row", "identification")
      inverse <- backsolve(R, forwardsolve(t(R), design[i,fac$pivot]))
      local <- kernel*drop(design[,fac$pivot,drop=FALSE] %*% inverse)
      self <- local[i]
      local[i] <- 0
      if (max(abs(local-H[j,])) > 1e-10*(1+max(abs(local))))
        .np_bias_unavailable("the polynomial shift does not reproduce the fitted deleted row", "reproduction")
      if (!delete.case) local[i] <- self
      res <- response - design %*% qr.coef(fac, response*sw)
      derivative <- derivative + local*(weight[i]*res[,2L] - k[i]*res[,1L])
    }
  }
  list(derivative=derivative, scale.row=rbind(scale.row))
}

# Use the package's univariate global-kernel decision, including its
# enable switch, tolerance and support arithmetic. A saved score and
# the actual pilot rows are verified separately.
.np_plot_lsq_global_kernel <- function(x,h) {
  groups <- .Call("C_np_regression_global_groups",as.double(x),as.double(x),
                  as.double(h),0L,PACKAGE="npRmpi")
  length(groups)==length(x) && all(groups>0L)
}

# A sufficiently broad unbounded Gaussian pilot can use the native
# global linear fit. Certify its actual rows before using constant weights.
.np_plot_lsq_pilot_derivative <- function(fit,x,y,h,rows=seq_along(x),kernel="gaussian",bounded=FALSE) {
  ordinary <- function() .np_plot_lsq_linear_derivative(x,y,h,ckertype=kernel,rows=rows)
  if (bounded || kernel!="gaussian" || !.np_plot_lsq_global_kernel(x,h))
    return(ordinary())
  reg <- fit[["bws"]]
  frame <- data.frame(x)
  names(frame) <- reg[["xnames"]]
  flat <- .np_plot_lsq_linear_derivative(x,y,h,rows=rows,flat=TRUE)
  matches <- c(TRUE,TRUE)
  exact <- ordinary()
  for (first in seq.int(1L,length(rows),by=32L)) {
    ii <- seq.int(first,min(length(rows),first+31L))
    native <- .npreghat_complete(reg,txdat=frame,exdat=frame[rows[ii],,drop=FALSE],
                                deriv=0L,output="matrix")
    ridge <- attr(native,"ridge.used",exact=TRUE)
    if (length(ridge)!=length(ii) || any(!is.finite(ridge) | ridge!=0))
      .np_bias_unavailable("the fitted scale pilots require unregularized local-linear rows", "identification")
    agrees <- function(a) max(abs(native-a$H[ii,,drop=FALSE])) <= 1e-10*max(abs(native))
    matches[1L] <- matches[1L] && agrees(flat)
    matches[2L] <- matches[2L] && agrees(exact)
  }
  if (matches[1L]) return(flat)
  if (matches[2L]) return(exact)
  .np_bias_unavailable("the fitted local-linear pilot rows cannot be reproduced", "reproduction")
}

# Apply the chain rule to selected linear combinations of the two pilot
# Jacobians. The only retained arrays have one row per requested target.
.np_plot_lsq_scale_projection <- function(bws, x, y, sigma) {
  n <- length(x)
  hs <- .np_plot_lsq_pilot_bandwidths(bws, bounded=FALSE)
  mu <- as.numeric(fitted(bws$mean.fit))
  residual <- y-mu
  variance <- as.numeric(fitted(bws$scale.fit))
  if (length(mu) != n || length(variance) != n ||
      any(abs(variance) <= 128*.Machine$double.eps*max(abs(variance))))
    .np_bias_unavailable("the variance pilot is at its nondifferentiable scale boundary", "boundary")
  if (max(abs(sigma-.nplsqreg_finalize_scale_pilot(variance,residual))) > 1e-8*max(1,sigma))
    .np_bias_unavailable("the Gaussian calculation does not reproduce the fitted scale", "reproduction")
  function(rows) {
    positive <- variance > 0
    mult <- rows
    mult[,!positive] <- 0
    mult[,positive] <- sweep(rows[,positive,drop=FALSE],2L,2*sigma[positive],"/")
    out <- through.mean <- matrix(0,nrow(rows),n)
    blocks <- split(seq_len(n), (seq_len(n)-1L) %/% 32L)
    for (ii in blocks) {
      v <- .np_plot_lsq_pilot_derivative(bws$scale.fit,x,residual^2,hs[2L],rows=ii)
      if (max(abs(v$value-variance[ii])) > 1e-8*(1+max(abs(variance[ii]))))
        .np_bias_unavailable("the Gaussian calculation does not reproduce the fitted variance pilot", "reproduction")
      out <- out + mult[,ii,drop=FALSE] %*% v$derivative
      through.mean <- through.mean + mult[,ii,drop=FALSE] %*% v$H
    }
    through.mean <- sweep(through.mean, 2L, 2*residual, "*")
    if (any(!positive)) {
      rms <- sqrt(mean(residual^2))
      fallback <- rowSums(rows[,!positive,drop=FALSE])*sqrt(.Machine$double.eps)/(2*rms*n)
      through.mean <- through.mean + fallback %o% (2*residual)
      out <- out + fallback %o% (residual^2-rms^2)
    }
    for (ii in blocks) {
      v <- .np_plot_lsq_pilot_derivative(bws$mean.fit,x,y,hs[1L],rows=ii)
      if (max(abs(v$value-mu[ii])) > 1e-8*(1+max(abs(mu[ii]))))
        .np_bias_unavailable("the Gaussian calculation does not reproduce the fitted mean pilot", "reproduction")
      out <- out - through.mean[,ii,drop=FALSE] %*% v$derivative
    }
    out
  }
}

# Global univariate polynomial limit of the fitted check-loss objective.
# Leave one occurrence out. Its frequency can still vary in a pairs draw.
.np_lsq_global_deleted <- function(x, response, degree) {
  n <- length(x)
  Q <- matrix(1/sqrt(n),n,1L)
  if (degree>0L) Q <- cbind(Q,stats::poly(x,degree))
  leverage <- rowSums(Q^2)
  keep <- 1-leverage
  if (any(!is.finite(keep) | keep<=sqrt(.Machine$double.eps)))
    .np_bias_unavailable("the global polynomial shift requires identified deleted rows", "identification")
  project <- function(v) drop(Q%*%crossprod(Q,v))
  residual <- response-Q%*%crossprod(Q,response)
  contract <- function(k,weight,delete.case=FALSE) {
    derivative <- function(v,e) {
      # The rank-one deletion updates each donor residual in the fold.
      A <- crossprod(Q,Q*(v*e/keep^2))
      ans <- e*project(v/keep)+rowSums((Q%*%A)*Q)
      # Both terms include the fold's own frequency derivative.
      if (delete.case) ans <- ans - v*e*leverage/keep^2
      ans
    }
    list(derivative=derivative(weight,residual[,2L])-derivative(k,residual[,1L]),
         scale.row=rbind(project(weight/keep)-weight*leverage/keep))
  }
  list(value=response-residual/keep,contract=contract)
}

.np_plot_lsq_gaussian_factor <- function(bws, x, y, W, child, child.se,
                                         blocked=.np_plot_lsq_block_polynomial(bws), sharp=FALSE) {
  n <- length(y)
  h <- bws$reg.bws$bandwidth$x
  reg <- bws[["reg.bws",exact=TRUE]]
  bounded <- identical(reg$ckerbound,"fixed")
  kernel <- reg$ckertype
  degree <- as.integer(bws$degree.engine)
  a <- qnorm(bws$delta)
  sigma <- as.numeric(bws[["scale",exact=TRUE]])
  supplied <- identical(bws[["scale.type",exact=TRUE]],"supplied")
  if (!supplied && blocked) {
    project.scale <- .np_plot_lsq_scale_projection(bws, x, y, sigma)
  } else if (!supplied) {
    hs <- .np_plot_lsq_pilot_bandwidths(bws, bounded=bounded)
    mu <- .np_plot_lsq_pilot_derivative(bws$mean.fit,x,y,hs[1L],kernel=kernel,bounded=bounded)
    if (bounded) .np_plot_lsq_verify_linear(bws$mean.fit$bws,x,mu$H,FALSE)
    residual <- y-mu$value
    vv <- .np_plot_lsq_pilot_derivative(bws$scale.fit,x,residual^2,hs[2L],kernel=kernel,bounded=bounded)
    if (bounded) .np_plot_lsq_verify_linear(bws$scale.fit$bws,x,vv$H,FALSE)
    if (any(abs(vv$value)<=128*.Machine$double.eps*max(abs(vv$value))))
      .np_bias_unavailable("the variance pilot is at its nondifferentiable scale boundary", "boundary")
    sigma <- .nplsqreg_finalize_scale_pilot(vv$value,residual)
    if (max(abs(sigma-bws$scale))>1e-8*max(1,sigma))
      .np_bias_unavailable("the Gaussian calculation does not reproduce the fitted scale", "reproduction")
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
  delete.case <- !sharp && degree == 0L && !bounded && kernel == "gaussian" &&
    identical(reg$type, "fixed")
  # The loss search uses the global kernel gate. The ordinary deleted
  # hat can retain finite Gaussian weights at exactly the same bandwidth.
  global <- !bounded && kernel=="gaussian" && reg$ckerorder==2L &&
    reg$type=="fixed" && .np_plot_lsq_global_kernel(x,h)
  if (global) {
    frame <- setNames(data.frame(x),reg$xnames)
    responses <- cbind(y,sigma)
    witness <- npreghat(bws=reg,txdat=frame,y=responses,output="apply",leave.one.out=TRUE)
    ridge <- attr(witness,"ridge.used",exact=TRUE)
    if (length(ridge)!=n || any(!is.finite(ridge) | ridge!=0))
      .np_bias_unavailable("the fitted shift requires zero ridge on every deleted training row","deleted shift")
    deleted <- .np_lsq_global_deleted(x,responses,degree)
    leave.y <- list(value=deleted$value[,1L])
    leave.s <- list(value=deleted$value[,2L])
  } else if (blocked) {
    frame <- setNames(data.frame(x), reg$xnames)
    responses <- cbind(y, sigma)
    values <- npreghat(bws=reg, txdat=frame, y=responses, output="apply", leave.one.out=TRUE)
    ridge <- attr(values, "ridge.used", exact=TRUE)
    if (length(ridge) != n || any(!is.finite(ridge) | ridge != 0))
      .np_bias_unavailable("the fitted shift requires zero ridge on every deleted training row","deleted shift")
    leave.y <- list(value=values[,1L])
    leave.s <- list(value=values[,2L])
  } else if (degree == 0L && (kernel != "gaussian" || bounded)) {
    leave <- .np_plot_lsq_constant_leave(bws, x, cbind(y,sigma), h)
    leave.y <- leave$response
    leave.s <- leave$scale
  } else if (degree == 2L) {
    leave <- .np_plot_lsq_polynomial_leave(bws,x,cbind(y,sigma),h,2L)
    leave.y <- leave$response
    leave.s <- leave$scale
  } else {
    local.constant <- degree == 0L
    leave.y <- .np_plot_lsq_linear_derivative(x,y,h,TRUE,local.constant,kernel,delete.case=delete.case)
    leave.s <- .np_plot_lsq_linear_derivative(x,sigma,h,TRUE,local.constant,kernel,delete.case=delete.case)
    if (bounded) .np_plot_lsq_verify_linear(reg,x,leave.y$H,TRUE)
  }
  error <- y-leave.y$value-a*leave.s$value
  loss <- mean(error*(bws$tau-(error<0)))
  if (abs(loss-bws$objective)>1e-8*(1+abs(bws$objective)))
    .np_bias_unavailable("the Gaussian calculation does not reproduce fitted quantile check loss",
                         "loss reproduction")
  bounds <- .np_plot_lsq_shift_bounds(bws)
  profiled <- .np_plot_lsq_shift_minimum(y-leave.y$value,leave.s$value,rep(1L,n),bws$tau)
  if (pnorm(profiled)<=bounds[1L] || pnorm(profiled)>=bounds[2L])
    .np_bias_unavailable("the fitted quantile shift reached its search boundary", "boundary")
  smooth <- .9*min(sd(error),stats::IQR(error)/1.349)*n^(-1/5)
  if (!is.finite(smooth) || smooth<=0)
    .np_bias_unavailable("the fitted-shift residual score has no positive smoothing scale", "scale")
  score <- bws$tau-pnorm(-error/smooth)
  density <- dnorm(error/smooth)/smooth
  jacobian <- sum(leave.s$value^2*density)
  if (!is.finite(jacobian) || jacobian<=0)
    .np_bias_unavailable("the fitted shift has no positive score derivative", "scale")
  k <- leave.s$value*density
  weight <- score-a*k
  if (blocked || global) {
    projected <- if (global) deleted$contract(k,weight,delete.case) else
      .np_plot_lsq_deleted_projection(reg, frame, responses, k, weight, delete.case)
    d.shift <- leave.s$value*score + projected$derivative
    scale.row <- projected$scale.row
  } else {
    d.shift <- leave.s$value*score - drop(crossprod(k,leave.y$derivative)) +
      drop(crossprod(weight,leave.s$derivative))
    if (!supplied) scale.row <- crossprod(weight,leave.s$H)
  }
  # Perturb the actual check score in the direct empirical term.
  # Keep the smooth derivative for motion of the fitted nuisance rows.
  if (sharp) d.shift <- d.shift+leave.s$value*(bws$tau-(error<0)-score)
  if (!supplied)
    d.shift <- d.shift + drop(project.scale(scale.row))
  pilot <- drop(W%*%sigma) %o% (d.shift/jacobian)
  if (!supplied) pilot <- pilot + a*project.scale(W)
  pilot <- pilot-rowMeans(pilot)
  norm <- sqrt(rowSums(child^2))
  if (any(!is.finite(norm) | norm<=0))
    .np_bias_unavailable("the Gaussian fitted-shift calculation requires positive regression variance", "scale")
  list(factor=child*(child.se/norm)+pilot,score.bandwidth=smooth,jacobian=jacobian,delete.case=delete.case)
}

.np_plot_lsq_gaussian_band <- function(bws,x,y,W,factor,child.se,center,original,alpha,band,draws,interval,blocked) {
  joint <- .np_plot_lsq_gaussian_factor(bws,x,y,W,factor,child.se,blocked=blocked)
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
         conditioning=paste0(
           if (identical(bws[["scale.type",exact=TRUE]],"supplied"))
             "selected bandwidths and degree; supplied scale fixed and shift profiled"
           else "selected bandwidths and degree; both scale pilots and the profiled shift contribute",
           if (joint$delete.case) ". Each validation case stays out of its own smoother under deletion" else ""),
         settings=list(critical.components=list(score.bandwidth=joint$score.bandwidth,
             shift.jacobian=joint$jacobian,smoothing.sensitivity=abs(center-original)))))
}

# Empirical frequencies perturb the same joint, centered influence rows as
# the Gaussian calculation. This is a linearized pairs process at fixed tuning.
.np_plot_lsq_profile_default <- function(bws, args, selection, gradients) {
  if (!identical(args[["plot.errors.method"]], "bootstrap") ||
      !identical(args[["plot.errors.center"]], "bias-corrected") ||
      !is.null(args[["bias.control"]]) ||
      (!is.null(selection$interval) && !isTRUE(selection$interval %in% c("normal-sd","percentile","sd"))) ||
      (!is.null(args[["plot.errors.boot.method"]]) &&
       !isTRUE(args[["plot.errors.boot.method"]] %in% c("wild","inid","fixed","geom"))) ||
      (!is.null(args[["plot.errors.boot.nonfixed"]]) &&
       !identical(args[["plot.errors.boot.nonfixed"]],"exact"))) return(FALSE)
  .np_plot_lsq_profile_target(bws, args[["tau"]], gradients)
}

.np_plot_lsq_profile_target <- function(bws, tau, gradients) {
  if (!isTRUE(length(tau) == 1L && tau == .5) ||
      !isTRUE(length(bws[["tau"]]) == 1L && bws[["tau"]] == .5) ||
      .np_plot_lsq_fixed_target(bws)) return(FALSE)
  reg <- bws[["reg.bws"]]
  isTRUE(reg$ncon==1L && reg$nuno==0L && reg$nord==0L) &&
    identical(reg$ckertype,"gaussian") && identical(reg$ckerbound,"none") &&
    .np_plot_lsq_gaussian_eligible(bws,gradients)
}

# A nearest donor whose mass survives addition to the self weight rules out
# isolation. Sum the other weights only for the remaining candidate rows.
.np_plot_lsq_isolated_donors <- function(x, h) {
  n <- length(x)
  if (n < 2L) return(integer())
  index <- order(x)
  gap <- diff(x[index])
  nearest <- pmin(c(Inf, gap), c(gap, Inf))
  largest <- exp(-0.5 * (nearest / h)^2)
  # Even n-1 copies of the largest other weight cannot affect the rounded
  # sum in this case. Leave a factor of two for floating-point rounding.
  tiny <- (n - 1) * largest < .Machine$double.eps / 4
  candidates <- index[!tiny & (1 + largest == 1)]
  ambiguous <- vapply(candidates, function(i) {
    other <- exp(-0.5 * ((x[-i] - x[i]) / h)^2)
    1 + sum(other) == 1
  }, logical(1L))
  sort(c(index[tiny], candidates[ambiguous]))
}

.np_plot_lsq_profile_bootstrap <- function(bws,x,y,W,factor,child.se,center,alpha,band,B,target,
    law="inid",blocklen=NULL,interval="symmetric-sd",residual=NULL) {
  joint <- .np_plot_lsq_gaussian_factor(bws,x,y,W,factor,child.se,blocked=TRUE,sharp=TRUE)
  if (law %in% c("mammen","rademacher"))
    joint$factor <- joint$factor-rowMeans(joint$factor)
  rows <- function(ii) list(center=center[ii],factor=joint$factor[ii,,drop=FALSE])
  block <- if (law %in% c("fixed","geom")) .np_bias_block_selection(residual,law,blocklen)
  if (law=="inid" && interval=="symmetric-sd")
    out <- .np_plot_joint_scale(ncol(joint$factor),length(center),rows,"inid",B,alpha,band)
  else
    out <- .np_plot_joint_resample(ncol(joint$factor),length(center),rows,law,block$length,B,alpha,band,interval)
  pairs <- law %in% c("inid","fixed","geom")
  out$inference <- list(construction=if (pairs) "location-scale-linearized-pairs" else "location-scale-linearized-wild",
         calibration.method=if (band=="pmzsd") "normal-sd" else interval,
         law=law,se=out$se,draws=B,resolution=out$resolution,
         target=target,grid_size=length(center),
         scope="displayed predictors for one quantile and one target",
         coverage.status="experimental",
         studentization=if (law=="inid") "multinomial frequencies on the linearized joint correction at fixed tuning, with the observed check score and a smoothed Jacobian"
         else "shared observation perturbations on the linearized joint correction at fixed tuning",
         conditioning=if (identical(bws[["scale.type"]],"supplied"))
           "selected bandwidths and degree; supplied scale fixed, profiled shift and corrected regression perturbed together"
         else "selected bandwidths and degree; both scale pilots, profiled shift and corrected regression perturbed together",
         settings=list(critical.components=list(score.bandwidth=joint$score.bandwidth,
                                                shift.jacobian=joint$jacobian)))
  reg <- bws[["reg.bws", exact=TRUE]]
  if (law == "inid" && bws$tau == 0.5 && bws$degree.engine == 0L &&
      identical(bws$scale.type, "pilot-ll") && reg$type == "fixed" &&
      reg$ckertype == "gaussian" && reg$ckerorder == 2L && reg$ckerbound == "none") {
    isolated <- .np_plot_lsq_isolated_donors(x, reg$bandwidth$x)
    if (length(isolated)) {
      out$inference$settings$isolated.donor.rows <- isolated
      diagnostic <- paste("At one or more training observations the Gaussian self weight rounds to one.",
                          "The fitted-shift pairs linearization can give unstable interval widths.")
      out$inference$studentization <- paste(out$inference$studentization, diagnostic, sep=". ")
      warning(diagnostic, call.=FALSE)
    }
  }
  if (!is.null(block)) out$inference$settings$block.selection <- block
  out
}
