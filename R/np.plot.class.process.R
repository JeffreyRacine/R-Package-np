# A local affine pilot predicts at the displayed coordinate and at every
# donor. Correct it with the fitted class smoother on the indicator residuals.
# If A is the normalized predictor row, Z the centered affine design and
# L its weighted least squares map, the full row is
# rho A + (e1 - rho A Z) L. Only one adjoint solve is needed per coordinate.
.np_class_process_ok <- function(b, supplied, interval, gradients) {
  identical(gradients, FALSE) &&
    (is.null(interval) || isTRUE(interval %in% c("normal-sd","percentile","sd"))) &&
    identical(b[["type"]],"fixed") && identical(b[["regtype"]],"lc") &&
    identical(b[["cxkertype"]],"gaussian") && isTRUE(b[["cxkerorder"]]==2) &&
    identical(b[["cxkerbound"]],"none") &&
    identical(b[["uykertype"]],"aitchisonaitken") &&
    length(b[["iyuno"]])==1L && length(b[["ixcon"]])>0L && isTRUE(all(b[["ixcon"]])) && isTRUE(all(b[["iyuno"]]))
}

.np_class_process <- function(frames, object, view, errors, band, alpha, B, law="rademacher", interval=NULL, blocklen=NULL) {
  unavailable <- function(message) {
    e <- simpleError(message, call = NULL)
    class(e) <- c("np_class_unavailable", class(e))
    stop(e)
  }
  tr <- .np_plot_conmode_training_data(object)
  x <- tr$xtrain
  y <- as.numeric(as.character(tr$ytrain[[1L]])==as.character(frames[[1L]]$level[1L]))
  n <- nrow(x)
  d <- ncol(x)
  h <- vapply(x,stats::sd,numeric(1L))*(4/(n*(d+2)))^(1/(4+d))
  if (any(!is.finite(h) | h<=0) || !any(y==1) || !any(y==0))
    unavailable("class probability correction requires varying predictors and both indicator values")
  selected <- as.numeric(.npcdhat_physical_bandwidth(object$bws,"x"))
  if (length(selected)!=d || any(!is.finite(selected) | selected<=0))
    unavailable("class probability correction requires positive predictor widths")
  # Gaussian convolution adds the selected and reference variances.
  h <- sqrt(h^2 + selected^2)
  kbw <- .npcdhat_make_xkbw(object$bws,x)
  lambda <- .npcdhat_physical_bandwidth(object$bws,"y")
  K <- nlevels(tr$ytrain[[1L]])
  rho <- 1 - lambda*K/(K-1L)
  X <- as.matrix(x)
  intercept <- c(1, numeric(d))
  direct <- identical(errors, "bootstrap") && identical(interval, "percentile") &&
    law %in% c("inid", "fixed", "geom")
  pairs <- !direct && identical(errors,"bootstrap") && identical(law,"inid")
  affine <- function(g,A) {
    G <- as.matrix(g)
    W <- rho*A
    if (pairs) F <- W
    for (i in seq_len(nrow(G))) {
      Z <- cbind(1,sweep(sweep(X,2L,G[i,]),2L,h,"/"))
      ell <- -rowSums(Z[,-1L,drop=FALSE]^2)/4
      w <- exp(ell-max(ell))
      fit <- qr(w*Z)
      if (fit$rank!=ncol(Z)) unavailable("unidentified affine pilot")
      v <- intercept-drop(crossprod(Z,W[i,]))
      W[i,] <- W[i,]+w*drop(qr.Q(fit)%*%forwardsolve(t(qr.R(fit)),v[fit$pivot]))
      if (pairs) {
        # Differentiate the normalized main row and affine pilot together.
        r <- y-drop(Z %*% qr.coef(fit,w*y))
        F[i,] <- W[i,]*r-rho*A[i,]*sum(A[i,]*r)
      }
      residual <- drop(crossprod(Z,W[i,])) - intercept
      if (any(!is.finite(residual)) || max(abs(residual)) > 1e-8)
        unavailable("class probability row fails affine reproduction")
    }
    if (!pairs) return(W)
    # Centre for multinomial counts. Preserve their standardized joint
    # perturbations while estimating marginal scale from the corrected
    # conditional Bernoulli row, including the fitted pilot contribution.
    F <- F-rowMeans(F)
    den <- rowSums(F*F)
    if (any(!is.finite(den) | den<=0))
      unavailable("zero or undefined empirical class influence")
    S <- sweep(W,2L,sigma,"*")
    list(center=drop(W%*%y),factor=F*sqrt(rowSums(S*S)/den))
  }
  # Positive leave-one-out probabilities avoid using the same rare
  # observation to fit both the local center and its own variance.
  sigma <- numeric(n)
  if (!direct) for (first in seq.int(1L,n,by=32L)) {
    j <- seq.int(first,min(n,first+31L))
    logw <- matrix(0,length(j),n)
    for (k in seq_len(d))
      logw <- logw-.5*(outer(x[[k]][j],x[[k]],"-")/h[k])^2
    logw[cbind(seq_along(j),j)] <- -Inf
    w <- exp(logw-apply(logw,1L,max))
    if (any(!is.finite(w))) unavailable("undefined deleted class probabilities")
    w <- w/rowSums(w)
    # Half a count per category at the local effective sample size.
    m <- 1/rowSums(w^2)
    q <- (m*drop(w%*%y) + .5)/(m + K/2)
    sigma[j] <- sqrt(q*(1-q))
  }
  gaussian <- identical(errors,"asymptotic")
  if (gaussian) law <- "gaussian"
  percentile <- !gaussian && identical(interval,"percentile")
  for (j in seq_along(frames)) {
    dat <- frames[[j]]
    grid <- attr(dat,"plot.grid",exact=TRUE)
    if (j==1L || view!="sample" || !identical(grid,previous)) {
      previous <- grid
      rows <- function(ii) {
        g <- grid[ii,,drop=FALSE]
        A <- .np_conditional_literal_kernel_matrix(
          kbw=kbw,txdat=x,exdat=g,operator=rep.int("normal",d),train.is.eval=FALSE)
        mass <- rowSums(A)
        if (any(!is.finite(mass) | mass<=0))
          stop("undefined conditional predictor mass",call.=FALSE)
        A <- A/mass
        estimate <- lambda/(K-1L) + rho*drop(A%*%y)
        if (!isTRUE(all.equal(estimate,as.numeric(dat$probability[ii]),tolerance=1e-8,check.attributes=FALSE)))
          unavailable("class probability rows disagree with displayed estimates")
        W <- affine(g,A)
        if (pairs) return(W)
        list(center=drop(W%*%y),factor=sweep(W,2L,sigma,"*"))
      }
      v <- if (direct)
        .np_class_refit_percentile(grid, dat$probability, X, y, h, kbw, lambda, K, rho,
                                   law, blocklen, B, alpha, band)
      else if (percentile)
        .np_plot_joint_resample(n,nrow(grid),rows,law,NULL,B,alpha,band,"percentile")
      else .np_plot_joint_scale(n,nrow(grid),rows,law,B,alpha,band)
    }
    dat$stderr <- v$se
    dat$center <- v$err[,3L]
    dat$lower <- dat$center-v$err[,1L]
    dat$upper <- dat$center+v$err[,2L]
    if (band=="all") for (scope in names(v$all.err)) {
      dat[[paste0(scope,".lower")]] <- dat$center-v$all.err[[scope]][,1L]
      dat[[paste0(scope,".upper")]] <- dat$center+v$all.err[[scope]][,2L]
    }
    attr(dat,"probability.inference") <- list(
      construction="class-indicator-affine",
      correction="Local affine pilot with class-smoothed indicator residuals",
      calibration.method=if (gaussian) "Gaussian maximum and normal quantiles" else if (band=="pmzsd") "normal-sd" else if (percentile) "percentile" else "symmetric-sd",
      law=law,draws=v$draws,resolution=v$resolution,
      scope="finite grid within panel and response level",
      settings=list(critical.components=list(pilot.bandwidth=h,response.attenuation=rho),
                    coverage.status="experimental",studentization="leave-one-out Bernoulli with a half count per class at the effective sample size",
                    conditioning="fixed predictors and tuning, local affine pilot at convolved widths, deleted Bernoulli variance with a half count per class"))
    if (direct) {
      info <- attr(dat, "probability.inference", exact=TRUE)
      info$construction <- "class-refitted-pairs"
      info$settings$studentization <- NULL
      info$settings$conditioning <- "Fixed bandwidths and displayed grid. Both the affine pilot and class-smoothed residual mean are refitted to each sampled set of cases."
      info$block.length <- if (law %in% c("fixed", "geom")) as.integer(blocklen)
      attr(dat, "probability.inference") <- info
    }
    if (pairs) {
      info <- attr(dat,"probability.inference",exact=TRUE)
      info$construction <- "class-calibrated-pairs"
      info$settings$studentization <-
        "Leave-one-out Bernoulli plug-in SD for the corrected class probability"
      info$settings$conditioning <- paste("Fixed tuning, case frequencies perturb the affine pilot and normalized predictor row.",
        "Marginal scales use deleted Bernoulli probabilities with a half count per class at the effective sample size.")
      attr(dat,"probability.inference") <- info
    }
    frames[[j]] <- dat
  }
  frames
}
